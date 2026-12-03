from collections import Counter
from decimal import Decimal
GUT = {"815","186803","216572","171551","81850","2005525"}
DELTA = Decimal("0.02")

def transform(raw, biome="generic", *, platform, anchors=None):
    if biome == "generic":
        return raw, {}
    if biome != "human-gut" or platform not in ("short", "long"):
        raise ValueError("Unknown biome or platform")
    if platform == "short" and anchors is None:
        raise ValueError("Short reads require c200 anchor TaxIDs")
    lines = raw.decode().splitlines()
    rows = {r[0]: r for r in (s.split("\t") for s in lines[4:])}
    paths = {n: tuple(filter(None, r[2].split("|"))) for n, r in rows.items()}
    mass = {n: Decimal(r[4]) for n, r in rows.items()}
    children = Counter()
    genera = set()
    for n, path in paths.items():
        if len(path) > 1:
            children[path[-2]] += mass[n]
        if (mass[n] > 0 and rows[n][1] == "genus" and "2" in path and GUT.intersection(path)
                and (platform == "long" or n in anchors)):
            genera.add(n)
    direct = {n: v - children[n] for n, v in mass.items()}
    receipt = dict(D2=str(direct.get("2", 0)), genera=sorted(genera), x=None)
    if "45202" in rows or len(genera) < 2:
        return raw, receipt
    x = next((n for n in ("2", "131567") if direct.get(n, 0) >= DELTA), None)
    if x is None:
        leaves = [n for n in rows if n not in children and rows[n][1] == "species"
                  and "2" in paths[n] and direct[n] > DELTA]
        x = min(leaves, key=lambda n: (-mass[n], int(n)), default=None)
    if x is None:
        return raw, receipt
    def formatted(value, template):
        digits = max(0, -Decimal(template).as_tuple().exponent)
        result = f"{value:.{digits}f}"
        if Decimal(result) != value:
            raise ValueError("Input precision cannot represent transfer")
        return result
    original = set(rows)
    amount = formatted(DELTA, rows[x][4])
    for n in paths[x]:
        rows[n][4] = formatted(mass[n] - DELTA, rows[n][4])
    root = "2787854"
    if root in rows:
        rows[root][4] = formatted(mass[root] + DELTA, rows[root][4])
    else:
        rows[root] = [root, "other entries", root, "other entries", amount]
    rows["45202"] = ["45202", "species", root + "|"*8 + "45202",
                     "other entries" + "|"*8 + "unidentified plasmid", amount]
    if set(rows) != original | {root, "45202"}: raise ValueError("Unexpected habitat nodes")
    if sum(Decimal(rows[n][4]) for n in ("10239","131567",root) if n in rows) != 100: raise ValueError("Habitat root mass does not close")
    receipt["x"] = x
    return ("\n".join(lines[:4] + ["\t".join(r) for r in rows.values()])+"\n").encode(), receipt
