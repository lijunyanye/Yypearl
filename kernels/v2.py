import csv, io, re
from pathlib import Path
from decimal import Decimal
from collections import defaultdict
def require(ok,msg):
    if not ok: raise ValueError(msg)

def references(MAP, OLD):
    members = defaultdict(set)
    with MAP.open(encoding="utf8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            members[row["july_species_taxid"]].add(row["representative_accession"])
    with OLD.open(encoding="utf8") as f:
        old = {r["accession_version"]: r["species_ancestor_taxid"] for r in csv.DictReader(f, delimiter="\t")}
    return members, old

def upper(raw):
    return [l for l in raw.splitlines(True) if l.startswith((b"@", b"#")) or l.split(b"\t")[1] != b"species"]

def derive(sid, scan, raw, refs, scan_id=None):
    members, old = refs
    require(raw.splitlines()[0] == ("@SampleID:" + sid).encode(), "Profile ID differs")
    positive = set()
    for r in csv.DictReader(io.StringIO(scan.decode()), delimiter="\t"):
        require(r["Sample_file"] == (scan_id or sid), "Wrong scan ID")
        cov = Decimal(r["Eff_cov"])
        require(cov.is_finite() and cov >= 0, "Invalid coverage")
        if cov:
            rep = re.search(r"GC[AF]_\d+\.\d+", Path(r["Genome_file"]).name).group()
            require(rep in old, "Unknown representative")
            positive.add(rep)
    projected = defaultdict(list)
    for rep in sorted(positive):
        projected[old[rep]].append(rep)
    kept, drops, rescued, seen = [], {}, {}, set()
    for line in raw.splitlines(True):
        require(line.strip(), "Empty profile line")
        if not line.startswith((b"@", b"#")):
            fields = line.decode().rstrip("\r\n").split("\t")
            tax, rank, path = fields[:3]
            require(rank != "strain", "Residual strain row")
            if rank == "species":
                require(tax and tax not in seen, "Empty or repeated species TaxID")
                seen.add(tax)
            if rank == "species" and {"2", "2157"}.intersection(path.split("|")):
                if Decimal(fields[-1]) > 0 and not positive.intersection(members.get(tax, ())):
                    record = dict(pp=fields[-1], unmapped=tax not in members, projected=projected.get(tax, []))
                    if projected.get(tax):
                        rescued[tax] = record
                    else:
                        drops[tax] = record
                        continue
        kept.append(line)
    after = b"".join(kept)
    require(upper(after) == upper(raw), "Higher-rank change")
    return after, drops, rescued
