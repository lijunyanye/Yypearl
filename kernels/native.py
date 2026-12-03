from collections import Counter
from decimal import Decimal
from pathlib import Path
import re
RANKS=("domain","phylum","class","order","family","genus","species")
TICKS=10_000_000

def block(sample, records, lineages, raw_name, min_containment):
    leaf = Counter()
    seen = set()
    for row in records:
        if "Genome_file" in row:
            if row["Sample_file"] != raw_name:
                raise ValueError(f"Wrong Sylph Sample_file {row['Sample_file']} for {sample}")
            acc = re.fullmatch(r"(GC[AF]_\d+\.\d+)_genomic\.fna(?:\.gz)?", Path(row["Genome_file"]).name)
            if acc is None:
                raise ValueError(f"Missing versioned assembly in {row['Genome_file']}")
            accession = acc.group(1)
            if min_containment and int(row["Containment_ind"].split("/")[0]) < min_containment:
                continue
        else:
            accession = row["accession_version"]
            if row["sample_id"] != str(int(sample.rsplit("_", 1)[1])) or row["gtdb_lineage"] != lineages[accession]:
                raise ValueError(f"Frozen lineage/sample mismatch: {sample}, {accession}")
        if accession in seen:
            raise ValueError(f"Duplicate hit: {sample}, {accession}")
        seen.add(accession)
        parts = lineages[accession].split(";")
        if len(parts) != 7 or parts[0] not in ("d__Bacteria", "d__Archaea"):
            raise ValueError(f"Bad R226 domain/lineage: {accession}")
        named = []
        for i, (prefix, name) in enumerate(zip("dpcofgs", parts)):
            if not name.startswith(prefix + "__") or ("|" in name):
                raise ValueError(f"Bad R226 rank: {accession}, {name}")
            if len(name) > 3:
                if len(named) != i:
                    raise ValueError(f"Noncontiguous R226 lineage: {accession}")
                named.append(name)
        mass = Decimal(row["Taxonomic_abundance"])
        if not mass.is_finite() or mass < 0:
            raise ValueError(f"Bad abundance: {sample}, {accession}")
        leaf[tuple(named)] += mass
    total = sum(leaf.values())
    if total <= 0:
        raise ValueError(f"Empty prokaryotic denominator: {sample}")
    quotas = {path: mass * TICKS / total for path, mass in leaf.items()}
    ticks = {path: int(q) for path, q in quotas.items()}
    remainder = TICKS - sum(ticks.values())
    for path in sorted(quotas, key=lambda p: (ticks[p] - quotas[p], p))[:remainder]:
        ticks[path] += 1
    tree = Counter()
    for path, mass in ticks.items():
        if mass:
            for level in range(1, len(path) + 1):
                tree[path[:level]] += mass
    if sum(value for path, value in tree.items() if len(path) == 1) != TICKS:
        raise ValueError(f"Domain mass does not close: {sample}")
    lines = ["@SampleID:" + sample, "@Version:0.9.2", "@Ranks:" + "|".join(RANKS),
             "@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE"]
    for path in sorted(tree, key=lambda p: (len(p), p)):
        lineage = "|".join(path)
        lines.append("\t".join([path[-1], RANKS[len(path)-1], lineage, lineage,
                                f"{Decimal(tree[path]) / 100000:.5f}"]))
    return "\n".join(lines) + "\n", total
