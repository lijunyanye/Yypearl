import csv,gzip,json,math,re,shutil,subprocess
from pathlib import Path
CROSSWALK="gtdb_r226_to_ncbi_20260701.tsv"
FUNGI="short_ncbi_july/fungal_triggers.tsv"
LINEAGES="gtdb_r226_lineages.tsv.gz"
LIBS=("prokaryote","fungus")
ACC=re.compile(r"GC[AF]_\d+\.\d+")
def write_json(path, value):
    path.write_text(json.dumps(value),encoding="utf8")

def checked(cmd, *, stdout=subprocess.PIPE, merge_error=False):
    result = subprocess.run(cmd, stdout=stdout, stderr=subprocess.STDOUT if merge_error else subprocess.DEVNULL)
    if result.returncode:
        raise RuntimeError(f"{Path(cmd[0]).name} failed (exit {result.returncode})")
    return result.stdout

def run_kraken(db, prefix, reads, threads, report, stage):
    wrapper = shutil.which("kraken2")
    candidates = [prefix / "share/kraken2-2.1.3-4/libexec/classify"]
    if wrapper:
        parent = Path(wrapper).resolve().parent
        candidates.extend([parent / "classify", parent / "libexec/classify"])
    candidates.extend([prefix / "lib/kraken2/classify", Path("/usr/lib/kraken2/classify"),
                       Path("/usr/libexec/kraken2/classify")])
    classifier = next((exe for exe in candidates if exe.is_file()), None)
    if classifier:
        cmd = [classifier, "-H", db / "hash.k2d", "-t", db / "taxo.k2d", "-o", db / "opts.k2d",
               "-S", "-M", "-p", str(threads), "-g", "2", "-T", "0", "-Q", "0", "-K", "-R", report, "/dev/stdin"]
        with subprocess.Popen([prefix / "bin/pigz", "-dc", "-p", "2", reads],
                              stdout=subprocess.PIPE, stderr=subprocess.DEVNULL) as unzip:
            try:
                result = subprocess.run(cmd, stdin=unzip.stdout, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
            finally:
                unzip.stdout.close()
            if unzip.wait():
                raise RuntimeError("Kraken input decompression failed")
    else:
        if not wrapper:
            raise FileNotFoundError("Install Kraken 2.1.3 or add kraken2 to PATH")
        # The driver accepts two files. Preserve complete FASTQ records, including all quality scores.
        from tempfile import TemporaryDirectory
        with TemporaryDirectory(dir=stage) as directory:
            r1, r2 = [Path(directory) / f"r{i}.fq.gz" for i in (1, 2)]
            with gzip.open(reads, "rb") as src, gzip.open(r1, "wb", compresslevel=1) as left, gzip.open(r2, "wb", compresslevel=1) as right:
                while header := src.readline():
                    left.writelines([header, src.readline(), src.readline(), src.readline()])
                    right.writelines([src.readline() for _ in range(4)])
            cmd = [wrapper, "--db", db, "--paired", "--gzip-compressed", "--threads", str(threads),
                   "--memory-mapping", "--minimum-hit-groups", "2", "--confidence", "0",
                   "--minimum-base-quality", "0", "--report-minimizer-data", "--report", report, r1, r2]
            result = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    if result.returncode:
        raise RuntimeError(f"Kraken classification failed (exit {result.returncode})")
    return result


def classify(stage, db, prefix, reads, pairs, report_script, threads):
    stage.mkdir()
    ext, report, counts, bracken_report = [stage / name for name in (
        "kraken.extended.report", "kraken.report", "bracken_species.tsv", "bracken.report")]
    model = db / "database150mers.kmer_distrib"
    result = run_kraken(db, prefix, reads, threads, ext, stage)
    seq, hits, missed = (re.findall(p, result.stderr, re.MULTILINE) for p in
                         (rb"^\s*(\d+) sequences?\s+\([^\n]*?\) processed",
                          rb"^\s*(\d+) sequences? classified\b", rb"^\s*(\d+) sequences? unclassified\b"))
    if len(seq) != 1 or len(hits) != 1 or len(missed) != 1 or int(seq[0]) != pairs:
        raise ValueError("Kraken statistics do not match the staged input pair count")
    krlog = stage / "kraken.log"
    krlog.write_text(f"{pairs} sequences (paired) processed\n{int(hits[0])} sequences classified\n"
                     f"{int(missed[0])} sequences unclassified\n")
    python = prefix / "bin/python3"
    checked([python, "-B", report_script, "prepare", "--report", ext, "--nodes", db / "nodes.dmp",
             "--kraken-log", krlog, "--output", report])
    brlog = stage / "bracken.log"
    # Bracken reads the taxonomy report and model. Its log contains no FASTQ data.
    with brlog.open("xb") as log:
        checked([python, "-B", prefix / "bin/est_abundance.py", "-i", report, "-k", model, "-l", "S",
                 "-t", "10", "-o", counts, "--out-report", bracken_report], stdout=log, merge_error=True)
    qc = json.loads(checked([python, "-B", report_script, "check", "--input", report, "--species", counts,
                             "--report", bracken_report, "--log", brlog, "--model", model, "--threshold", "10"]))
    if qc["input_pairs"] != pairs or qc["unclassified"] != int(missed[0]):
        raise ValueError("Bracken input or unclassified count differs from Kraken")
    write_json(stage / "bracken_qc.json", qc)
    return dict(input_pairs=pairs, classified=int(hits[0]), unclassified=int(missed[0]),
                species_retained=qc["retained_species"])

def mapped_hits(folder, refs, sample, expected_name):
    records = {}
    for domain in LIBS:
        with (folder / f"{domain}.profile.tsv").open(encoding="utf-8", newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            needed = {"Sample_file", "Genome_file", "Taxonomic_abundance", "Sequence_abundance", "Eff_cov"}
            if not needed.issubset(reader.fieldnames or ()):
                raise ValueError(f"Missing native Sylph {domain} columns")
            for row in reader:
                names = set(ACC.findall(row["Genome_file"]))
                if len(names) != 1 or row["Sample_file"] != expected_name:
                    raise ValueError(f"Invalid native accession or sample identity in {domain}")
                acc, = names
                key = domain, acc
                cov = float(row["Eff_cov"])
                ta, sa = (float(row[k]) for k in ("Taxonomic_abundance", "Sequence_abundance"))
                if (key in records or not math.isfinite(cov) or cov < 0
                        or not (0 <= ta <= 100 and 0 <= sa <= 100)):
                    raise ValueError(f"Invalid native profile evidence: {domain}, {acc}")
                records[key] = dict(sample_id=str(sample), domain=domain, accession_version=acc,
                                    source_key=row["Genome_file"], profile_hit=1, profile_coverage=row["Eff_cov"],
                                    native_abundance=row["Taxonomic_abundance"])
    maps = {}
    for domain, path, accession in (("prokaryote", CROSSWALK, "accession_version"),
                                   ("fungus", FUNGI, "sketched_accession")):
        with (refs / path).open(encoding="utf-8") as inp:
            for row in csv.DictReader(inp, delimiter="\t"):
                key = domain, row[accession]
                if key in records:
                    if key in maps:
                        raise ValueError("Ambiguous frozen accession mapping")
                    if domain == "prokaryote":
                        maps[key] = (row["ncbi_target_taxid"], row["ncbi_target_rank"], row["species_ancestor_taxid"])
                    else:
                        sp = row["july_species_key"]
                        maps[key] = (sp, "species" if sp else "", sp)
    pro = {acc for domain, acc in records if domain == "prokaryote"}
    with gzip.open(refs / LINEAGES, "rt", encoding="utf-8") as fh:
        lineages = {r["accession_version"]: r["gtdb_lineage"] for r in csv.DictReader(fh, delimiter="\t")
                    if r["accession_version"] in pro}
    if pro != lineages.keys() or any(("prokaryote", acc) not in maps for acc in pro):
        raise ValueError("Prokaryote hit is absent from the frozen R226 crosswalk or native lineage table")
    fields = "sample_id domain accession_version source_key july_taxid july_rank july_species_taxid profile_hit profile_coverage".split()
    with (folder / "sylph_hits.tsv").open("x", encoding="utf-8", newline="") as out, (
            folder / "gtdb_lineage.tsv").open("x", encoding="utf-8", newline="") as native:
        w = csv.DictWriter(out, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        other = csv.writer(native, delimiter="\t", lineterminator="\n")
        other.writerow(["sample_id", "accession_version", "gtdb_lineage", "Taxonomic_abundance", "Eff_cov"])
        for key, row in sorted(records.items()):
            pct = row.pop("native_abundance")
            taxid, rank, species = maps.get(key, ("", "", ""))
            w.writerow(dict(row, july_taxid=taxid, july_rank=rank, july_species_taxid=species))
            if key[0] == "prokaryote":
                other.writerow([sample, key[1], lineages[key[1]], pct, row["profile_coverage"]])
    return {d: sum(k[0] == d for k in records) for d in LIBS}
