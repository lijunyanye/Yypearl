"""Apply the frozen short-read lineage gate to one pruned NCBI profile."""
import csv
import io
import re
from decimal import Decimal


def records(raw):
    return csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t")


def lineage(node, parent):
    while node > 1:
        yield str(node)
        node = parent[node]


def anchors(scan, fungi, mapping, parent):
    nodes = set()
    for row in records(scan):
        if float(row["Eff_cov"]) > 0:
            accession = re.search(r"GC[AF]_\d+\.\d+", row["Genome_file"]).group()
            for taxon in mapping[accession]:
                if taxon:
                    nodes.update(lineage(int(taxon), parent))
    for row in records(fungi):
        if row["domain"] == "fungus" and row["profile_hit"] == "1":
            taxon = row["july_species_taxid"] or row["july_taxid"]
            if taxon.isdigit():
                nodes.update(lineage(int(taxon), parent))
    return nodes


def derive(raw, report, positive, parent):
    evidence = {}
    for line in report.decode().splitlines():
        _, clade, direct, _, distinct, _, taxid, _ = line.split("\t")
        evidence[taxid] = (int(clade), int(direct), int(distinct))
    lines = raw.decode().splitlines()
    rows = [s.split("\t") for s in lines[4:]]
    failed, audits = set(), []
    human = set(lineage(9606, parent))
    for node, rank, pathstr, _, mass in sorted(rows, key=lambda r: len(r[2].split("|"))):
        path = pathstr.split("|")
        if failed.intersection(path[:-1]):
            continue
        eligible = rank in ("phylum","class","order","family") or {"10239","2759"}.intersection(path)
        clade, direct, distinct = evidence.get(node, (0, 0, 0))
        if (eligible and node not in human and "9606" not in path and node not in positive
                and Decimal(mass) < Decimal("0.01") and distinct < 30):
            failed.add(node)
            group = next((k for k in ("10239", "2759", "2157", "2") if k in path), "other")
            audits.append(dict(node=node, rank=rank, group=group, top=len(path)==1,
                               percent=mass, clade_pairs=clade, direct_pairs=direct,
                               distinct=distinct, report_present=node in evidence))
    kept = [r for r in rows if not failed.intersection(r[2].split("|")[:-1])
            and (r[0] not in failed or r[2] == r[0])]
    return ("\n".join(lines[:4]+["\t".join(r) for r in kept])+"\n").encode(), audits
