"""Install the frozen public reference data and build the two Sylph genome indexes on Linux."""
import argparse
import gzip
import json
import os
import shutil
import subprocess
import tempfile
import urllib.request
import zipfile
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urljoin, urlsplit

import profile_cli as cli
from reference_io import materialize, seal_archive, verify_archive_receipt

HERE = Path(__file__).resolve().parent
LOCK = json.loads((HERE / "reference_lock.json").read_bytes())
ARCHIVE = "gtdb_genomes_reps_r226.tar.gz"
SUMS = {**LOCK["sha256"], ARCHIVE: LOCK["r226_archive"]}
SUPPLEMENT = "GRCh38.p14_genbank_only.fna"
SUPPLEMENT_SHA = "f96b063b01f3401447e6287ffefbe5f8866bc2b4be90e99c0b05a7af246a534a"
BUNDLE_SHA = "48b49baa8add39da9b337a0073cbfc5ecfc78f57eb1ec3306bfc4c77c1731ead"
FUNGAL_TRIGGERS = "trigger_lookup/fungal_triggers.tsv"
PACKED = {cli.MAP, cli.BRIDGE, cli.LINES, FUNGAL_TRIGGERS, cli.short_inputs.FUNGI,
          "short_ncbi_july/candidate_lengths.tsv", "short_ncbi_july/species_genome_size.txt.gz",
          "short_ncbi_july/viral_assembly_summary.txt"}
SIZES = {"human_c200.syldb": 93366003, "viral.syldb": 89514484, ARCHIVE: 136692339030}
PUBLIC = "https://cami-challenge.org/reference-databases/"
GTDB = "https://data.gtdb.aau.ecogenomic.org/releases/release226/226.0/genomic_files_reps/"
S16 = "https://genome-idx.s3.amazonaws.com/kraken/standard_16_GB_20260626/"
SYLPH = "https://storage.googleapis.com/sylph-stuff/"
GENERATIONS = {cli.DB: "1746089526998149", cli.SPARSE: "1746080831642343", cli.FUNGI: "1760236339711501"}
HUMAN = "GCF_000001405.40"
GRCH = HUMAN + "_GRCh38.p14"
HUMAN_URL = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/{GRCH}/{GRCH}_genomic.fna.gz"
HUMAN_SHA = "11912a45a545bf01a10b2a7f10eb7a42924436b4d19b476b1899834fb7ba74a3"


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            self.links.append(dict(attrs).get("href") or "")


USER_AGENT = {"User-Agent": "Yypearl/2026-12-03"}


def cami_source(filename):
    parser = Links()
    with urllib.request.urlopen(urllib.request.Request(PUBLIC, headers=USER_AGENT), timeout=60) as reply:
        parser.feed(reply.read().decode())
    for href in parser.links:
        url = urljoin(PUBLIC, href)
        parts = urlsplit(url)
        if (parts.scheme == "https" and parts.hostname == "s3.bi.denbi.de"
                and parts.path.endswith("/databases/" + filename)):
            return url
    raise ValueError("CAMI reference link unavailable: " + filename)


def download(url, target, bulk=False):
    target = Path(target)
    cli.require(all(32 < ord(ch) < 127 for ch in url + target.name)
                and target.name == Path(target.name).name and target.name not in ("", ".", ".."),
                "Unsafe download location")
    aria = shutil.which("aria2c")
    if bulk and aria:
        # Keep signed query strings out of logs. Partial output stays in the staging directory.
        subprocess.run([aria, "--no-conf", "--no-netrc", "--allow-overwrite=false", "--console-log-level=error",
                        "-x", "12", "-s", "12", "--max-tries=3", "--retry-wait=15",
                        "--lowest-speed-limit=32K", "--summary-interval=0", "--file-allocation=none",
                        "--auto-file-renaming=false", "-d", str(target.parent), "-i", "-"],
                       input=f"{url}\n  out={target.name}\n".encode("ascii"), stdout=subprocess.DEVNULL, check=True)
    else:
        with urllib.request.urlopen(urllib.request.Request(url, headers=USER_AGENT), timeout=180) as src, target.open("xb") as out:
            shutil.copyfileobj(src, out, 2**20)


def verify(path, name):
    if name in SIZES and path.stat().st_size != SIZES[name]:
        raise ValueError("Wrong byte count: " + name)
    if cli.digest(path) != SUMS[name]:
        raise ValueError("Wrong SHA-256: " + name)


def from_bundle(bundle, name, output):
    with zipfile.ZipFile(bundle) as z, z.open(name) as src, output.open("xb") as dst:
        shutil.copyfileobj(src, dst)


def make_index(name, refs, stage, bundle):
    tool = Path(cli.tool("sylph")).resolve()
    if cli.digest(tool) != "a8bfdf5f296c2437ac7e01d74533084226e380a74ff00f8c35767363f2f42394":
        raise ValueError("Unexpected Sylph build")
    if name == "human_c200.syldb":
        host = stage / "refseq.gz"
        download(HUMAN_URL, host, bulk=True)
        if cli.digest(host) != HUMAN_SHA:
            raise ValueError("Unexpected GRCh38.p14 sequence")
        supplement = stage / SUPPLEMENT
        from_bundle(bundle, SUPPLEMENT, supplement)
        if cli.digest(supplement) != SUPPLEMENT_SHA:
            raise ValueError("Unexpected GRCh38.p14 supplement")
        genome = stage / (HUMAN + "_genomic.fna.gz")
        with genome.open("xb") as f, gzip.GzipFile(filename="", fileobj=f, mode="wb", compresslevel=1, mtime=0) as dst:
            with gzip.open(host, "rb") as src:
                shutil.copyfileobj(src, dst)
            dst.write(supplement.read_bytes())
        inputs, sampling = [genome.name], 200
    else:
        verify(refs.file(cli.SNAP), cli.SNAP)
        selected = sorted(acc for acc, (_, _, division) in refs.july.items() if division == "viral")
        if len(selected) != 14990:
            raise ValueError("Unexpected July viral assembly set")
        inputs, sampling = [], 50
        for acc in selected:
            if not materialize(acc, refs, True):
                raise FileNotFoundError("Missing versioned July assembly: " + acc)
            file = refs.file("cache/july") / (acc + "_genomic.fna.gz")
            (stage / file.name).symlink_to(os.path.relpath(file, stage))
            inputs.append(file.name)
    subprocess.run([tool, "sketch", "-t", "1", "-k", "31", "-c", str(sampling), "-o", "db",
                    "-g", *inputs], cwd=stage, check=True)
    return stage / "db.syldb"


def install(refs, name, bundle, taxonomy, mirror):
    target = refs.file(name)
    if target.exists():
        if name == ARCHIVE:
            if target.stat().st_size != SIZES[name]:
                raise ValueError("Wrong R226 archive size")
            seal_archive(target, HERE / "reference_lock.json")
        else:
            verify(target, name)
        return
    target.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as td:
        stage = Path(td)
        output = stage / "asset"
        if mirror:
            download(mirror.rstrip("/") + "/" + name, output, bulk=True)
        elif name in PACKED:
            from_bundle(bundle, name, output)
        elif name == "ssr1_choices.tsv":
            shutil.copyfile(HERE / name, output)
        elif name == cli.SNAP:
            download(cami_source("assembly_summary.txt"), output)
        elif name.startswith("july/"):
            if not taxonomy.is_file():
                download(cami_source("taxdmp_2026-07-01.zip"), taxonomy, bulk=True)
            with zipfile.ZipFile(taxonomy) as z, z.open(target.name) as src, output.open("xb") as dst:
                shutil.copyfileobj(src, dst)
        elif name.startswith("s16/"):
            download(S16 + target.name, output, bulk=True)
        elif name in GENERATIONS:
            download(SYLPH + name + "?generation=" + GENERATIONS[name], output, bulk=True)
        elif name == ARCHIVE:
            download(GTDB + name, output, bulk=True)
        else:
            output = make_index(name, refs, stage, bundle)
        if name == ARCHIVE:
            if output.stat().st_size != SIZES[name]:
                raise ValueError("Wrong R226 archive size")
            seal_archive(output, HERE / "reference_lock.json")
        else:
            verify(output, name)
        try:
            os.link(output, target)
        except FileExistsError:
            if name == ARCHIVE:
                seal_archive(target, HERE / "reference_lock.json")
            else:
                verify(target, name)
        else:
            if name == ARCHIVE:
                os.replace(str(output) + ".k09.json", str(target) + ".k09.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", type=Path, required=True)
    parser.add_argument("--bundle", type=Path, help="Companion release_public_references.zip")
    parser.add_argument("--only", choices=sorted(SUMS), nargs="+", help="Install or check a subset")
    parser.add_argument("--mirror", help="Optional HTTPS mirror of the exact locked files")
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.mirror and urlsplit(args.mirror).scheme != "https":
        parser.error("Use an HTTPS mirror")
    names = args.only or list(SUMS)
    if not args.verify_only and (FUNGAL_TRIGGERS in names or ("viral.syldb" in names and not args.mirror)):
        names = list(dict.fromkeys([cli.SNAP, *names]))
    refs = cli.References(args.refs.resolve())
    if args.verify_only:
        for name in names:
            if name == ARCHIVE:
                verify_archive_receipt(refs.file(name), SUMS[name])
            verify(refs.file(name), name)
            print("verified", name, flush=True)
        return
    if not args.mirror and any(n in PACKED | {"human_c200.syldb"} and not refs.file(n).exists() for n in names):
        if args.bundle is None or cli.digest(args.bundle) != BUNDLE_SHA:
            parser.error("Supply the matching --bundle")
    refs.folder.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=refs.folder) as td:
        taxonomy = Path(td) / "taxonomy.zip"
        for name in names:
            install(refs, name, args.bundle, taxonomy, args.mirror)
            print("verified", name, flush=True)
    if FUNGAL_TRIGGERS in names:
        for acc in sorted(refs.fungal.keys() & refs.july.keys()):
            # A publisher 404 is recorded and replayed by the same resolver during profiling.
            materialize(acc, refs, online=True)


if __name__ == "__main__":
    main()
