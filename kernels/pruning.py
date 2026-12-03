import csv, io
from decimal import Decimal

def prune(raw, hits, tau, parent, sample):
    protected=set()
    for r in csv.DictReader(io.StringIO(hits.decode()),delimiter="\t"):
        if r["sample_id"]!=str(sample):
            raise ValueError("Hit sample mismatch")
        if r["domain"]=="prokaryote" and r["profile_hit"]=="1" and r["july_species_taxid"].isdigit():
            node=int(r["july_species_taxid"])
            while node>1 and node not in protected:
                protected.add(node)
                node=parent[node]
    kept=[]
    for line in raw.splitlines(keepends=True):
        if not line.startswith(b"@"):
            node,rank,path,_,value=line.rstrip().split(b"\t")
            if (rank in b"kingdom phylum class order family genus species".split()
                    and {b"2",b"2157"}.intersection(path.split(b"|"))
                    and int(node) not in protected and Decimal(value.decode())<Decimal(tau)):
                continue
        kept.append(line)
    return b"".join(kept)
