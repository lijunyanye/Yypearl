"""Normalise Kraken reports for Bracken 2.9 and reconcile species fragment counts."""

import argparse
import csv
import json
import re
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


RANKS = {"domain": "D", "superkingdom": "D", "realm": "D", "kingdom": "K",
         "phylum": "P", "class": "C", "order": "O", "family": "F", "genus": "G",
         "species": "S"}


@dataclass
class Row:
    pct: str
    clade: int
    direct: int
    rank: str
    taxid: int
    name: str
    parent: int | None


def read_report(path):
    rows = {}
    stack = []
    with path.open(encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) not in (6, 8):
                raise ValueError(f"{path}:{number}: expected six or eight Kraken columns")
            pct, clade, direct = fields[:3]
            rank, taxid, name = fields[-3:]
            taxid, clade, direct = int(taxid), int(clade), int(direct)
            spaces = len(name) - len(name.lstrip(" "))
            depth = spaces // 2
            if (spaces % 2 or depth > len(stack) or taxid in rows or
                    not (0 <= direct <= clade) or not name.strip()):
                raise ValueError(f"{path}:{number}: invalid hierarchy or counts for {taxid}")
            del stack[depth:]
            if (not stack and taxid not in (0, 1)) or (stack and taxid in (0, 1)):
                raise ValueError(f"{path}:{number}: expected NCBI root 1 or unclassified 0")
            if (taxid == 0 and rank != "U") or (taxid == 1 and rank != "R"):
                raise ValueError(f"{path}:{number}: invalid root or unclassified rank {rank!r}")
            rows[taxid] = Row(pct, clade, direct, rank, taxid, name, stack[-1] if stack else None)
            if taxid:
                stack.append(taxid)
    if 1 not in rows:
        raise ValueError(f"{path}: missing NCBI root TaxID 1")
    return rows


def logged(text, pattern):
    matches = re.findall(pattern, text, re.MULTILINE)
    if len(matches) != 1:
        raise ValueError(f"Expected exactly one log entry matching {pattern!r}, found {len(matches)}")
    return int(matches[0])


def prepare(args):
    rows = read_report(args.report)
    taxonomy = {}
    with args.nodes.open("rb") as handle:
        for line in handle:
            fields = line.split(b"\t|", 3)
            node = int(fields[0])
            if node in rows:
                taxonomy[node] = int(fields[1]), fields[2].strip().decode()

    child_sums = Counter()
    for row in rows.values():
        if row.taxid in (0, 1):
            continue
        if row.taxid not in taxonomy or taxonomy[row.taxid][0] != row.parent:
            raise ValueError(f"TaxID {row.taxid}: report parent {row.parent} disagrees with nodes.dmp")
        if not re.fullmatch(r"[RDKPCOFGS]\d*|\d+|-", row.rank):
            raise ValueError(f"TaxID {row.taxid}: unknown Kraken rank code {row.rank!r}")
        old = row.rank
        rank = RANKS.get(taxonomy[row.taxid][1])
        if rank is None:
            ancestor = rows[row.parent].rank
            rank = ancestor[0] + str(int(ancestor[1:] or 0) + 1)
        if old in RANKS.values() and old != rank:
            raise ValueError(f"TaxID {row.taxid}: report rank {old}, taxonomy implies {rank}")
        row.rank = rank
        child_sums[row.parent] += row.clade
    for row in rows.values():
        if row.direct + child_sums[row.taxid] != row.clade:
            raise ValueError(f"TaxID {row.taxid}: direct + child clades differs from {row.clade}")

    log = sys.stdin.read() if str(args.kraken_log) == "-" else args.kraken_log.read_text()
    total = logged(log, r"^\s*(\d+) sequences?\s+\([^\n]*?\) processed")
    classified = logged(log, r"^\s*(\d+) sequences? classified\b")
    unclassified = logged(log, r"^\s*(\d+) sequences? unclassified\b")
    report_unclassified = rows[0].direct if 0 in rows else 0
    if (classified + unclassified != total or classified != rows[1].clade or
            unclassified != report_unclassified):
        raise ValueError(f"Paired-fragment totals disagree: processed {total}, "
                         f"classified {classified}/{rows[1].clade}, unclassified {unclassified}/{report_unclassified}")
    with args.output.open("x", encoding="utf-8", newline="") as output:
        for row in rows.values():
            output.write(f"{row.pct}\t{row.clade}\t{row.direct}\t{row.rank}\t{row.taxid}\t{row.name}\n")


def species_pools(rows, threshold):
    """Separate above-species direct reads from mutually exclusive species clades."""
    kept, discarded, owners, genome_support, above = {}, 0, {}, {}, {}
    for row in rows.values():
        if row.taxid == 0:
            continue
        owner = owners.get(row.parent)
        if row.rank == "S":
            if owner is not None:
                raise ValueError(f"Nested species at taxid {row.taxid}")
            owner = row.taxid
            if row.clade >= threshold:
                kept[owner] = row.clade
            else:
                discarded += row.clade
        owners[row.taxid] = owner
        if owner in kept:
            genome_support[row.taxid] = row.direct
        elif owner is None and row.direct:
            above[row.taxid] = row.direct
    return kept, discarded, genome_support, above


def model_pools(model, above, genome_support):
    """Bracken logs model matches before checking if any recipient has a positive prior."""
    reported, allocatable = 0, 0
    seen = set()
    with model.open(encoding="utf-8") as handle:
        next(handle)
        for line in handle:
            taxid, entries = line.rstrip().split("\t", 1)
            node = int(taxid)
            if node not in above:
                continue
            if node in seen:
                raise ValueError(f"Duplicate model distribution for TaxID {node}")
            seen.add(node)
            matches = False
            for entry in entries.split():
                genome, mapped, _ = map(int, entry.split(":"))
                if genome in genome_support:
                    matches = True
                    if genome_support[genome] > 0 and mapped > 0:
                        allocatable += above[node]
                        break
            if matches:
                reported += above[node]
    return reported, allocatable


def check(args):
    rows = read_report(args.input)
    kept, discarded, genome_support, above = species_pools(rows, args.threshold)
    matched, allocatable = model_pools(args.model, above, genome_support)
    kept_sum = sum(kept.values())
    unclassified = rows[0].direct if 0 in rows else 0
    unmatched = sum(above.values()) - matched
    total = rows[1].clade + unclassified
    if kept_sum + discarded + matched + unmatched + unclassified != total:
        raise ValueError("Species clades and above-species direct counts do not partition the input")

    log = args.log.read_text(encoding="utf-8")
    for label, expected in (
        ("Threshold", args.threshold), ("Total reads in sample", total),
        (r"Total reads kept at [^:\n]+", kept_sum), (r"Total reads discarded [^:\n]+", discarded),
        ("Reads distributed", matched), (r"Reads not distributed [^:\n]+", unmatched),
        ("Unclassified reads", unclassified),
    ):
        observed = logged(log, label + r":\s*(\d+)")
        if observed != expected:
            raise ValueError(f"Bracken {label}: log {observed}, expected {expected} paired fragments")

    estimates = {}
    with args.species.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            node = int(row["taxonomy_id"])
            assigned = int(row["kraken_assigned_reads"])
            added = int(row["added_reads"])
            estimate = int(row["new_est_reads"])
            if (node in estimates or row["taxonomy_lvl"] != "S" or kept.get(node) != assigned
                    or added < 0 or estimate != assigned + added):
                raise ValueError(f"Invalid Bracken species counts or TaxID {node}")
            estimates[node] = estimate
    if estimates.keys() != kept.keys() or not estimates:
        raise ValueError("Bracken species do not match the nonempty set passing the threshold")
    estimated_sum = sum(estimates.values())
    rounding = kept_sum + allocatable - estimated_sum
    if not 0 <= rounding <= len(estimates):
        raise ValueError(f"Distributable fragments missing beyond integer truncation: {rounding}")

    bracken_tree = read_report(args.report)
    tree_species = {r.taxid: r.clade for r in bracken_tree.values() if r.rank == "S"}
    root_reads = bracken_tree[1].clade
    if tree_species != estimates or not 0 <= kept_sum + allocatable - root_reads <= 1:
        raise ValueError(f"Bracken report root ({root_reads}) or species disagree with the estimates")
    print(json.dumps(dict(input_pairs=total, unclassified=unclassified,
                          species_kept=kept_sum, species_below_threshold=discarded,
                          redistributed=allocatable, model_match_without_support=matched-allocatable,
                          no_model_recipient=unmatched, added_integer=estimated_sum-kept_sum,
                          rounding_loss=rounding, retained_species=len(estimates))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    pre = commands.add_parser("prepare")
    for key in ("report", "nodes", "kraken-log", "output"):
        pre.add_argument("--" + key, type=Path, required=True)
    post = commands.add_parser("check")
    for key in ("input", "species", "report", "log", "model"):
        post.add_argument("--" + key, type=Path, required=True)
    post.add_argument("--threshold", type=int, required=True)
    options = parser.parse_args()
    (prepare if options.action == "prepare" else check)(options)
