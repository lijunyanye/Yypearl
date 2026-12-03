"""Run with python -B -m unittest discover -s tests from the public release."""
import gzip
import hashlib
import json
import logging
import os
import shutil
import sys
import threading
import tempfile
import unittest
import warnings
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import assemble_submission as assembler
import prepare_references as setup
import profile_cli as cli
import reference_io


def paired_fastq(path, left, right, length):
    with path.open("wb") as f:
        for name in (left, right):
            f.write(b"@" + name + b"\n" + b"A"*length + b"\n+\n" + b"I"*length + b"\n")


class Standalone(unittest.TestCase):
    def setUp(self):
        self.space = tempfile.TemporaryDirectory()
        self.addCleanup(self.space.cleanup)
        self.root = Path(self.space.name)

    def test_bulk_download_names_target(self):
        base = "http://127.0.0.1"
        for url, name in [(base + "/a b", "asset"), (base + "/a\nb", "asset"),
                          (base, "bad name"), (base, "bad\nname")]:
            with self.subTest(url=url, name=name), self.assertRaisesRegex(ValueError, "Unsafe download"):
                setup.download(url, self.root / name, bulk=True)
        if not shutil.which("aria2c"):
            self.skipTest("aria2c unavailable")

        data = b"public reference fixture"
        endpoint = "/bucket/remote-name.syldb?generation=1"

        class Handler(BaseHTTPRequestHandler):
            def log_message(self, format, *args):
                pass

            def do_GET(self):
                if self.path != endpoint:
                    self.send_error(404)
                    return
                self.send_response(200)
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)

        server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        self.addCleanup(server.server_close)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        self.addCleanup(thread.join)
        self.addCleanup(server.shutdown)
        proxies = {key: "" for key in ("http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY",
                                        "all_proxy", "ALL_PROXY")}
        with patch.dict(os.environ, proxies):
            setup.download(f"{base}:{server.server_port}{endpoint}", self.root / "asset", bulk=True)
        self.assertEqual((self.root / "asset").read_bytes(), data)
        self.assertEqual(sorted(p.name for p in self.root.iterdir()), ["asset"])

    def test_release_members(self):
        with zipfile.ZipFile(ROOT / "kernels.zip") as archive:
            source = ROOT / "kernels"
            self.assertEqual(set(archive.namelist()), {p.name for p in source.iterdir() if p.is_file()})
            for name in archive.namelist():
                self.assertEqual(archive.read(name), (source / name).read_bytes(), name)
            self.assertEqual(archive.read("linux-64.explicit"), (ROOT / "linux-64.explicit").read_bytes())
            for name, origin in json.loads(archive.read("origins.json")).items():
                self.assertEqual(cli.digest(ROOT / origin["source"]), origin["sha256"])
        for row in (ROOT / "tools/binaries.sha256").read_text().splitlines():
            digest, name = row.split()
            self.assertEqual(cli.digest(cli.tool(name)), digest)
        self.assertEqual(cli.digest(ROOT / "decision.json"), cli.H1_DECISION_SHA)
        self.assertEqual(cli.locked_n(ROOT / "decision.json"), 4)
        self.assertEqual(len(setup.LOCK["sha256"]), 25)
        self.assertEqual(setup.LOCK["sha256"]["trigger_lookup/fungal_triggers.tsv"],
                         "8f09e7dfc9366c728da39022cac6d87fa8e1ec179f9007c6c4acc99a89f6f6d3")

    def test_mates_and_lengths(self):
        path = self.root / "reads.fq"
        args = SimpleNamespace(track="short.ncbi", mode="s16-hybrid", interleaved=path)
        for suffix in (b".", b"/"):
            with self.subTest(suffix=suffix):
                paired_fastq(path, b"read"+suffix+b"1", b"read"+suffix+b"2", 35)
                with self.assertWarnsRegex(UserWarning, "150 bp"):
                    files, count = cli.paired_files(args, self.root)
                self.assertEqual(count, 1)
                self.assertEqual(gzip.open(files[0], "rb").read().splitlines()[0], b">read/1")
        paired_fastq(path, b"same 1:N:0", b"same 2:N:0", 150)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            self.assertEqual(cli.paired_files(args, self.root)[1], 1)
        for left, right, size in [(b"x.2", b"x.1", 150), (b"x.1", b"y.2", 150), (b"x/1", b"x/2", 34)]:
            paired_fastq(path, left, right, size)
            with self.assertRaises(ValueError):
                cli.paired_files(args, self.root)

    def test_sketch_threads(self):
        def command(argv, **kwargs):
            self.assertEqual(Path(argv[0]), ROOT / "tools/sylph")
            threads.append(argv[argv.index("-t")+1])
            (Path(argv[argv.index("-d")+1]) / "one.sylsp").touch()
        threads = []
        with patch.object(cli.subprocess, "run", side_effect=command):
            cli.make_sketch("toy", ["a", "b"], 200, 8, self.root)
            cli.make_sketch("toy", ["a"], 50, 8, self.root)
        self.assertEqual(threads, ["1", "8"])

    def test_standard_kraken_wrapper(self):
        reads = self.root / "reads.gz"
        records = [bytes([10]).join([h, seq, b"+", qual, b""]) for h, seq, qual in
                   [(b"@r/1", b"ACGT", b"HGFE"), (b"@r/2", b"TGCA", b"1234")]]
        reads.write_bytes(gzip.compress(b"".join(records)))

        def check(cmd, **kwargs):
            self.assertIn("--paired", cmd)
            self.assertIn("--report-minimizer-data", cmd)
            self.assertEqual([gzip.decompress(p.read_bytes()) for p in cmd[-2:]], records)
            return SimpleNamespace(returncode=0)

        with (patch.object(cli.short_inputs.shutil, "which", return_value="kraken2"),
              patch.object(Path, "is_file", return_value=False),
              patch.object(cli.short_inputs.subprocess, "run", side_effect=check)):
            cli.short_inputs.run_kraken(self.root, self.root, reads, 8, self.root/"report", self.root)

    def test_cgroup_available_memory(self):
        mem = self.root / "meminfo"
        mem.write_text("MemAvailable: 1000 kB\n")
        limit = self.root / "memory.max"
        limit.write_text("100")
        (self.root / "memory.current").write_text("60")
        self.assertEqual(cli.available_memory(mem, self.root), 40)
        stats = self.root / "memory.stat"
        stats.write_text("active_file 40\n")
        self.assertEqual(cli.available_memory(mem, self.root), 40)
        stats.write_text("active_file 40\ninactive_file 25\n")
        self.assertEqual(cli.available_memory(mem, self.root), 65)
        stats.write_text("inactive_file 61\n")
        self.assertEqual(cli.available_memory(mem, self.root), 100)
        limit.write_text("max")
        self.assertEqual(cli.available_memory(mem, self.root), 1024000)

    def test_unusable_hash_cache_still_verifies(self):
        cache = self.root / "cache"
        cache.write_text("regular file")
        name = "ssr1_choices.tsv"
        target = self.root / name
        target.write_bytes((ROOT / name).read_bytes())
        with patch.dict(os.environ, {"CAMI_VERIFY_CACHE": str(cache)}):
            cli.verify_refs(cli.References(self.root), [name])
            target.write_text("different")
            with self.assertRaisesRegex(ValueError, "digest mismatch"):
                cli.verify_refs(cli.References(self.root), [name])

    def test_prepare_fungal_candidates(self):
        refs = cli.References(self.root)
        common = "GCF_000000001.1"
        refs.fungal = {common: 10, "fungus_outside_july": 20}
        refs.july = {common: (), "unmapped_july_assembly": ()}
        argv = ["prepare", "--refs", str(self.root), "--only", setup.FUNGAL_TRIGGERS,
                "--mirror", "https://mirror.example"]
        with (patch.object(sys, "argv", argv), patch.object(cli, "References", return_value=refs),
              patch.object(setup, "install") as install, patch.object(setup, "materialize") as resolve):
            setup.main()
            self.assertEqual([c.args[1] for c in install.call_args_list], [cli.SNAP, setup.FUNGAL_TRIGGERS])
            resolve.assert_called_once_with(common, refs, online=True)

    def test_verify_only_r226_receipt(self):
        archive = self.root / setup.ARCHIVE
        archive.write_bytes(b"archive fixture")
        receipt = self.root / (setup.ARCHIVE + ".k09.json")
        expected = dict(bytes=archive.stat().st_size, mtime_ns=archive.stat().st_mtime_ns,
                        sha256=cli.digest(archive))
        with (patch.dict(setup.SIZES, {setup.ARCHIVE: expected["bytes"]}),
              patch.dict(setup.SUMS, {setup.ARCHIVE: expected["sha256"]}),
              patch.object(sys, "argv", ["prepare", "--refs", str(self.root), "--verify-only",
                                         "--only", setup.ARCHIVE])):
            with self.assertRaises(FileNotFoundError):
                setup.main()
            for field in expected:
                with self.subTest(field=field), self.assertRaisesRegex(ValueError, "Unverified R226"):
                    receipt.write_text(json.dumps({**expected, field: 0}))
                    setup.main()
            receipt.write_text(json.dumps(expected))
            setup.main()

    def test_public_july_checksum_precedes_negative_cache(self):
        acc = "GCF_000000001.1"
        refs = cli.References(self.root)
        refs.july = {acc: ("https://ftp.ncbi.nlm.nih.gov/genomes/all/" + acc + "_fixture", 1, "test")}
        cache = self.root / "cache/july"
        cache.mkdir(parents=True)
        (cache / (acc + ".july404.json")).write_text(json.dumps(
            dict(assembly=acc, snapshot=setup.SUMS[cli.SNAP], status=404)))
        self.assertFalse(reference_io.materialize(acc, refs, False))
        public = self.root / "public"
        public.mkdir()
        (public / (acc + "_genomic.fna.gz")).write_bytes(b"fixture")
        (public / (acc + ".md5")).write_text("0" * 32 + "  ./" + acc + "_fixture_genomic.fna.gz\n")
        with self.assertRaisesRegex(ValueError, "cached FASTA checksum mismatch"):
            reference_io.materialize(acc, refs, False)

    def test_relative_july_links(self):
        acc = "GCF_000000001.1"
        basename = acc + "_fixture"
        refs = cli.References(self.root)
        refs.july = {acc: ("https://ftp.ncbi.nlm.nih.gov/genomes/all/"+basename, 1, "test")}
        data = b"sequence fixture"
        public = self.root / "public"
        public.mkdir()
        cache = self.root / "cache" / "july"
        cache.mkdir(parents=True)
        genome = acc + "_genomic.fna.gz"
        (cache / (acc + ".july404.json")).write_text(json.dumps(
            dict(assembly=acc, snapshot=setup.SUMS[cli.SNAP], status=404)))
        (public / genome).write_bytes(data)
        (public / (acc+".md5")).write_text(hashlib.md5(data).hexdigest()+"  ./"+basename+"_genomic.fna.gz\n")
        link = cache / genome
        try:
            link.symlink_to("stale")
        except OSError as exc:
            if getattr(exc, "winerror", None) == 1314:
                self.skipTest("Windows account cannot create symlinks")
            raise
        (cache / (acc+".md5")).symlink_to("also-stale")
        self.assertTrue(reference_io.materialize(acc, refs, False))
        self.assertFalse(link.readlink().is_absolute())
        self.assertTrue(reference_io.materialize(acc, refs, False))

    def test_tree_rejects_nonpositive_rows_and_mismatched_names(self):
        root = b"131567\tcellular root\t131567\tcellular organisms\t100\n"
        child = b"2\tdomain\t131567|2\tcellular organisms|Bacteria\t"
        assembler.check_tree(root + child + b"1", "short.ncbi")
        for mass in (b"0", b"-1"):
            with self.subTest(mass=mass), self.assertRaisesRegex(ValueError, "Invalid or duplicate taxon"):
                assembler.check_tree(root + child + mass, "short.ncbi")
        with self.assertRaisesRegex(ValueError, "TAXPATHSN depth"):
            assembler.check_tree(root + child.replace(b"cellular organisms|", b"") + b"1", "short.ncbi")

    def test_assembly(self):
        ids = [f"cami3_human_gut_short_read_sample_{i}" for i in range(36)]
        for sid in ids:
            folder = self.root / sid / "short.gtdb"
            folder.mkdir(parents=True)
            (folder / "result.profile").write_bytes(
                (f"@SampleID:{sid}\n@Version:0.9.2\n@Ranks:" + "|".join(cli.native.RANKS) +
                 "\n@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE\n" +
                 "d__Bacteria\tdomain\td__Bacteria\td__Bacteria\t100.00000\n").encode())
        out = self.root / "short.gtdb.profile.gz"
        assembler.assemble("short.gtdb", self.root, out)
        self.assertEqual(gzip.decompress(out.read_bytes()).count(b"@SampleID:"), 36)
        member = self.root / ids[7] / "short.gtdb/result.profile"
        member.write_bytes(member.read_bytes().replace(ids[7].encode(), ids[8].encode()))
        invalid = self.root / "invalid.gz"
        with self.assertRaisesRegex(ValueError, "header"):
            assembler.assemble("short.gtdb", self.root, invalid)
        self.assertFalse(invalid.exists())
        with self.assertRaisesRegex(ValueError, "OPAL"):
            assembler.OpalWarning().emit(logging.makeLogRecord({"msg": "unexpected taxon"}))


if __name__ == "__main__":
    unittest.main()
