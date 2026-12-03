import math
import fusion as original

def derive(sample, arm, source, base, meta, cov):
    # The frozen original supplies calibration, shared-species fusion and prokaryotic grafts.
    # Fungi are added separately to retain existing mass on overlapping species.
    mass, stat = original.derive_arm(arm, base, meta, cov["prokaryote"], {})
    k = stat["k_cov_per_S16_pct"]
    if k is not None:
        for species, value in cov["fungus"].items():
            if original.FUNGI not in meta[species][1]:
                raise ValueError(f"Fungal projection outside its July lineage: {species}")
            mass[species] += value / k
        stat.update(fungi_added_pct=math.fsum(v/k for v in cov["fungus"].values()), fungi_grafted=len(cov["fungus"]))
    data = source if mass == base else original.serialize(sample, mass, meta)
    return data, stat
