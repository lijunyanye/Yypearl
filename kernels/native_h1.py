from fractions import Fraction
from collections import Counter
from decimal import Decimal
import native as v3
DOMAINS={"d__Bacteria","d__Archaea"}

def profile(sample, leaves):
    """Challengers use V3's ranks, integer budget, lexical tie break and row ordering."""
    leaves = {p: Fraction(m) for p, m in leaves.items() if m}
    if (not leaves or any(m < 0 or not p or p[0] not in DOMAINS or len(p) > 7
                          for p, m in leaves.items())):
        raise ValueError("Invalid GTDB denominator or lineage")
    total = sum(leaves.values())
    quotas = {p: m * v3.TICKS / total for p, m in leaves.items()}
    ticks = {p: int(q) for p, q in quotas.items()}
    for path in sorted(ticks, key=lambda p: (ticks[p] - quotas[p], p))[:v3.TICKS - sum(ticks.values())]:
        ticks[path] += 1
    tree = Counter()
    for path, value in ticks.items():
        if value:
            for depth in range(1, len(path) + 1):
                tree[path[:depth]] += value
    if sum(value for p, value in tree.items() if len(p) == 1) != v3.TICKS:
        raise ArithmeticError("GTDB domain closure failed")
    lines = ["@SampleID:" + sample, "@Version:0.9.2", "@Ranks:" + "|".join(v3.RANKS),
             "@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE"]
    for path in sorted(tree, key=lambda p: (len(p), p)):
        lineage = "|".join(path)
        lines.append("\t".join((path[-1], v3.RANKS[len(path)-1], lineage, lineage,
                               f"{Decimal(tree[path]) / 100000:.5f}")))
    return ("\n".join(lines) + "\n").encode()
