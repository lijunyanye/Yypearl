from collections import Counter, defaultdict
from decimal import Decimal
import math
from predict_profile import read_names
from taxonomy_mapping import LEVEL_OF,RANK_HEADER,lineage,taxonomy
PROK=(2,2157)
FUNGI=4751

def parse_baseline(data, sample):
    # Frozen S16 has exact integer millionths of a percentage point.
    lines = data.decode("utf-8").splitlines()
    if lines[0] != "@SampleID:" + sample or RANK_HEADER not in lines[:5]:
        raise ValueError(f"Unexpected S16 header for {sample}")
    rolled, metadata = {}, {}
    for line in lines:
        if not line or line.startswith(("@", "#")):
            continue
        node_s, rank, taxpath, names, percent = line.split("\t")
        node = int(node_s)
        route = tuple(int(x) if x else 0 for x in taxpath.split("|"))
        micro = Decimal(percent) * 1_000_000
        if node in rolled or route[-1] != node or micro != int(micro) or micro < 0:
            raise ValueError(f"Malformed S16 row: {line}")
        rolled[node] = int(micro)
        metadata[node] = (rank, route, names)
    direct = rolled.copy()
    for n, (_, route, _) in metadata.items():
        ancestors = [a for a in route[:-1] if a]
        if ancestors:
            direct[ancestors[-1]] -= rolled[n]
    if min(direct.values()) < 0 or sum(direct.values()) != 100_000_000:
        raise ValueError(f"Inconsistent direct or total S16 mass: {sample}")
    return Counter({n: v / 1e6 for n, v in direct.items() if v}), metadata

def add_july_metadata(metadata, species, TREE):
    # Only the two compact integer arrays cover the whole tree. Names are retained for used paths.
    tree = taxonomy(TREE / "nodes.dmp")
    needed = {}
    for n in species:
        path = lineage(n, *tree)
        if not path or path[0] != (n, "species"):
            raise ValueError(f"Sylph mapped to non-species {n}")
        for a, rank in path:
            if a not in metadata and a not in needed:
                needed[a] = (rank, lineage(a, *tree))
    names = read_names(TREE / "names.dmp", {n for _, p in needed.values() for n, _ in p}) if needed else {}
    for n, (rank, path) in needed.items():
        ids = [0] * (LEVEL_OF[rank] + 1)
        labels = [""] * len(ids)
        for a, r in path:
            index = LEVEL_OF[r]
            if index < len(ids) and ids[index] == 0:
                ids[index], labels[index] = a, names[a]
        metadata[n] = (rank, tuple(ids), "|".join(labels))

def rolled_up(masses, metadata):
    rolled = Counter()
    for node, mass in masses.items():
        if mass > 0:
            for anc in metadata[node][1]:
                if anc:
                    rolled[anc] += mass
    return rolled

def at_rank(node, rank, metadata):
    path = metadata[node][1]
    index = LEVEL_OF[rank]
    return path[index] if index < len(path) else 0

def derive_arm(arm, base, metadata, prok, fungi):
    baseline = rolled_up(base, metadata)
    domain = {s: at_rank(s, "domain", metadata) for s in prok}
    if not set(domain.values()) <= set(PROK) or any(FUNGI not in metadata[s][1] for s in fungi):
        raise ValueError("A projected species is outside its declared library domain")
    shared = {s for s in prok if baseline[s] > 0}
    # The frozen S16 is species-based: no descendant strain abundance under a shared species.
    if any(abs(base[s] - baseline[s]) > 1e-10 for s in shared):
        raise ValueError("Nonzero sub-species S16 mass requires explicit redistribution")
    d_shared = {d: sorted(s for s in shared if domain[s] == d) for d in PROK}
    k = math.fsum(prok[s] for s in shared) / math.fsum(base[s] for s in shared) if len(shared) >= 2 else None
    stat = dict(J_bacteria=len(d_shared[2]), J_archaea=len(d_shared[2157]), k_cov_per_S16_pct=k,
                transferred_within_genus_pct=0., novel_genus_mass_pct=0., fungi_added_pct=0.,
                species_grafted=0, fungi_grafted=0, overlap_F_changed_genera=0,
                transferred_genera_with_direct_mass=0, genus_direct_mass_before_transfer_pct=0.)
    mass = base.copy()
    if arm in ("F_shared", "ALL"):
        for members in d_shared.values():
            if len(members) >= 2:
                total = math.fsum(base[s] for s in members)
                cov = math.fsum(prok[s] for s in members)
                for s in members:
                    mass[s] = (base[s] + total * prok[s] / cov) / 2
        frolled = rolled_up(mass, metadata)
        if set(frolled) != set(baseline) or any(abs(frolled[d] - baseline[d]) > 1e-9 for d in PROK):
            raise ValueError("Shared fusion changed support or domain mass")
    if k is not None and arm in ("G_species", "ALL"):
        before_g = rolled_up(mass, metadata)
        old_by_genus = defaultdict(list)
        for node in mass:
            g = at_rank(node, "genus", metadata)
            if g:
                old_by_genus[g].append(node)
        new_by_genus = defaultdict(list)
        genus_cov = Counter()
        for s, value in prok.items():
            g = at_rank(s, "genus", metadata)
            genus_cov[g] += value
            if s not in shared:
                new_by_genus[g].append(s)
        for g, members in new_by_genus.items():
            stat["species_grafted"] += len(members)
            if g and baseline[g] > 0:
                # G is sequential: the membership and k are fixed at S16, the mass
                # transferred is the mass entering this switch (F may change a genus).
                mg = before_g[g]
                additions = {s: min(prok[s] / k, 0.5 * mg * prok[s] / genus_cov[g]) for s in members}
                delta = math.fsum(additions.values())
                factor = 1 - delta / mg
                if factor < 0.5 - 1e-12:
                    raise ValueError("Within-genus transfer exceeded the half-mass cap")
                stat["transferred_within_genus_pct"] += delta
                stat["overlap_F_changed_genera"] += int(abs(mg - baseline[g]) > 1e-9)
                if mass[g] > 1e-9:
                    stat["transferred_genera_with_direct_mass"] += 1
                    stat["genus_direct_mass_before_transfer_pct"] += mass[g]
                for n in old_by_genus[g]:
                    mass[n] *= factor
                if abs(math.fsum(mass[n] for n in old_by_genus[g]) + delta - mg) > 1e-9:
                    raise ValueError(f"Mass transfer failed in genus {g}")
            else:
                # A taxon with no assigned July genus cannot borrow from a named genus.
                additions = {s: prok[s] / k for s in members}
                stat["novel_genus_mass_pct"] += math.fsum(additions.values())
            mass.update(additions)
    if k is not None and arm in ("G_fungi", "ALL"):
        additions = {s: cov / k for s, cov in fungi.items()}
        mass.update(additions)
        stat.update(fungi_added_pct=math.fsum(additions.values()), fungi_grafted=len(additions))
    if any(mass[n] <= 0 for n in base):
        raise ValueError("Lost positive S16 direct mass")
    return mass, stat

def serialize(sample, masses, metadata):
    # Keep even the smallest original positive species after grafting. Quantise
    # the direct masses at 12 decimal places, then roll exact integers up the tree.
    units = 10 ** 12
    total = math.fsum(masses.values())
    exact = {n: v * (100 * units) / total for n, v in masses.items()}
    compact = {n: int(v) for n, v in exact.items()}
    remaining = 100 * units - sum(compact.values())
    if not 0 <= remaining <= len(compact):
        raise ValueError("Unrepresentable CAMI closure")
    for n in sorted(compact, key=lambda n: (compact[n] - exact[n], n))[:remaining]:
        compact[n] += 1
    if min(compact.values()) <= 0:
        raise ValueError("Precision would erase a positive leaf")
    full = rolled_up(compact, metadata)
    rows = [f"@SampleID:{sample}", "@Version:0.9.2", RANK_HEADER,
            "@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE"]
    for node in sorted(full, key=lambda n: (LEVEL_OF[metadata[n][0]], -full[n], n)):
        rank, route, names = metadata[node]
        pct = f"{full[node] // units}.{full[node] % units:012d}"
        rows.append("\t".join((str(node), rank, "|".join(str(x) if x else "" for x in route), names, pct)))
    return ("\n".join(rows) + "\n").encode()
