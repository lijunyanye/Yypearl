"""Validate and concatenate 36 independent CAMI III profiling outputs."""
import argparse
import gzip
import logging
import os
import tempfile
import warnings
from collections import Counter
from decimal import Decimal
from importlib.metadata import version
from pathlib import Path

from profile_cli import MODE, native, profile_rows, require, tx


def check_tree(raw, track):
    paths = {}
    children = Counter()
    roots = Decimal(0)
    for node, rank, lineage, names, percentage in profile_rows(raw):
        path = tuple(lineage.split("|"))
        mass = Decimal(percentage)
        require(path[-1] == node and node not in paths and mass.is_finite() and mass > 0,
                f"Invalid or duplicate taxon {node}")
        require(len(names.split("|")) == len(path), f"TAXPATHSN depth differs for {node}")
        if track.endswith(".gtdb"):
            require(lineage == names and rank == native.RANKS[len(path) - 1], "Invalid GTDB path")
        else:
            require(rank in tx.LEVEL_OF and len(path) == tx.LEVEL_OF[rank] + 1, "Invalid NCBI rank")
        parent = next((p for p in reversed(path[:-1]) if p), None)
        if parent:
            children[parent] += mass
        else:
            roots += mass
        paths[node] = (path, mass)
    require(roots == 100, "Root abundance differs from 100%")
    for path, mass in paths.values():
        for i, parent in enumerate(path[:-1]):
            if parent:
                require(parent in paths and paths[parent][0] == path[:i+1], "Broken ancestry")
    require(all(paths[p][1] >= total for p, total in children.items()), "Children exceed parent mass")


class OpalWarning(logging.Handler):
    def emit(self, record):
        raise ValueError("OPAL: " + record.getMessage())


def validate_opal(path, ids):
    from cami_opal.utils.load_data import open_profile_from_tsv
    require(version("cami-opal") == "1.0.14", "OPAL 1.0.14 required")
    logger = logging.getLogger("opal")
    handler = OpalWarning(level=logging.WARNING)
    original = logger.level
    logger.setLevel(logging.WARNING)
    logger.addHandler(handler)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            for collapse in (False, True):
                blocks = open_profile_from_tsv(str(path), normalize=False, collapse=collapse)
                require([block[0] for block in blocks] == ids, "Invalid OPAL sample order")
    finally:
        logger.removeHandler(handler)
        logger.setLevel(original)


def assemble(track, inputs, output):
    platform = track.split(".")[0]
    ids = [f"cami3_human_gut_{platform}_read_sample_{i}" for i in range(36)]
    member = "generic.profile" if track == "long.ncbi" else "result.profile"
    require(output.suffix == ".gz" and not output.exists(), "Choose a new .gz output")
    ranks = "|".join(native.RANKS) if track.endswith(".gtdb") else tx.RANK_HEADER.split(":", 1)[1]
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as directory:
        profile = Path(directory) / "submission.profile"
        with profile.open("wb") as stream:
            for i, sid in enumerate(ids):
                raw = (inputs / sid / track / member).read_bytes()
                headers = [line for line in raw.splitlines() if line.startswith(b"@")]
                require(headers == [f"@SampleID:{sid}".encode(), b"@Version:0.9.2",
                                    f"@Ranks:{ranks}".encode(),
                                    b"@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE"], f"Invalid header for {sid}")
                check_tree(raw, track)
                stream.write(raw.rstrip(b"\r\n") + b"\n")
                if i < 35 or platform == "long":
                    stream.write(b"\n")
        validate_opal(profile, ids)
        staged = Path(directory) / "submission.gz"
        with staged.open("wb") as f, gzip.GzipFile(filename="", fileobj=f, mode="wb",
                                                    compresslevel=9, mtime=0) as gz:
            gz.write(profile.read_bytes())
        os.link(staged, output)  # Atomically publish only if the destination is still absent.


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--track", required=True, choices=MODE)
    parser.add_argument("--input", type=Path, required=True, help="Root of SAMPLE_ID/TRACK/ outputs")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    assemble(args.track, args.input, args.output)
