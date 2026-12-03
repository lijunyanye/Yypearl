"""Stream query-ordered full-length PAF to H1 sufficient statistics."""
from collections import Counter, defaultdict
from decimal import Decimal
from itertools import groupby
from math import expm1
import csv
from pathlib import Path
from profiles import by_genus

GRIDS=(0,1,2,3,5,10)
STATES=("NOHIT","SAT","UNIQUE","TIE","CROSS_DOMAIN")

def lca(paths):
    prefix=[]
    for level in zip(*paths):
        if len(set(level))!=1:break
        prefix.append(level[0])
    return tuple(prefix)

def reads(paf,total):
    """Unmapped queries have no PAF row; reconstruct them from the signed count."""
    with Path(paf).open(encoding="ascii") as stream:
        rows=(line.rstrip().split("\t") for line in stream)
        expected=0
        for name,group in groupby(rows,key=lambda r:r[0]):
            idx=int(name.removesuffix(":F"))
            if name!=f"{idx}:F" or not expected<=idx<total:
                raise ValueError("Unexpected full-query order")
            while expected<idx:
                yield "NOHIT",{},0
                expected+=1
            hits={}
            secondaries=0
            for f in group:
                secondaries+= "tp:A:S" in f[12:]
                size,lo,hi=map(int,f[1:4])
                span=hi-lo
                if span<max(min(500,size),(size+1)//2) or 5*int(f[9])<4*int(f[10]):continue
                acc,ctg=f[5].rsplit(":",1)
                start,end=map(int,f[7:9])
                score=next(int(t[5:]) for t in f[12:] if t.startswith("AS:i:"))
                key=(score,span,-int(ctg),-start,-end)
                if acc not in hits or key>hits[acc][0]:
                    hits[acc]=(key,(int(ctg),start,end,int(f[6])))
            status="SAT" if secondaries>=50 else "OK" if hits else "NOHIT"
            best=max((v[0][:2] for v in hits.values()),default=(0,0))
            if best[0]<0:status="NOHIT"
            yield status,hits,best[1]
            expected=idx+1
        while expected<total:
            yield "NOHIT",{},0
            expected+=1

def competition(hits,g):
    best=max(v[0][0] for v in hits.values())
    return tuple(sorted(a for a,v in hits.items() if 100*v[0][0]>=(100-g)*best))

def mark(bits,lo,hi):
    """Set a half-open nucleotide range in a packed contig bitmap."""
    if hi<=lo:return
    first,last=lo//8,(hi-1)//8
    left=(255 << (lo%8)) & 255
    right=(1<<((hi-1)%8+1))-1
    if first==last:
        bits[first]|=left & right
    else:
        bits[first]|=left
        bits[last]|=right
        bits[first+1:last]=b"\xff"*(last-first-1)

def aggregate(paf,total,paths):
    species=defaultdict(lambda:[0]*5)
    ties=defaultdict(lambda:[0,0])
    status=Counter()
    masks={}
    for state,hits,bp in reads(paf,total):
        for g in GRIDS:
            code=state
            if state=="OK":
                c=competition(hits,g)
                if len(c)==1:
                    a,=c
                    ctg,lo,hi,size=hits[a][1]
                    entry=species[g,a]
                    entry[0]+=1
                    entry[1]+=len(hits)==1
                    entry[2]+=bp
                    entry[3]+=hi-lo
                    key=(g,a,ctg)
                    if key not in masks:masks[key]=bytearray((size+7)//8)
                    mark(masks[key],lo,hi)
                    code="UNIQUE"
                elif len({paths[a][0] for a in c})==1:
                    entry=ties[g,c]
                    entry[0]+=1
                    entry[1]+=bp
                    code="TIE"
                else:code="CROSS_DOMAIN"
            status[g,code]+=1
    for (g,a,_),mask in masks.items():
        species[g,a][4]+=int.from_bytes(mask,"little").bit_count()
    for g in GRIDS:
        assert sum(status[g,k] for k in STATES)==total
    return species,ties,status

def pass_gate(n,A,U,L,nmin,bmin):
    return n>=nmin and A>0 and (U/L)/(-expm1(-A/L))>=bmin

def distribute(basis,lengths,anchors,promoted,paths):
    """Separate rejected singleton contributions from original genus-direct mass."""
    leaves=Counter()
    pools=Counter()
    groups=by_genus(anchors)
    for (path,a,k),q in sorted(basis.items()):
        amount=Decimal(q)/(k*lengths[a])
        if promoted is not None and k==1 and path in groups and (path,a) in promoted:
            pools[path]+=amount
        else:
            leaves[path]+=amount
    if promoted is None:return leaves
    for p in list(leaves):
        if p in anchors and len(p)==7 and anchors[p]>0:
            pools[p[:-1]]+=leaves.pop(p)
    for genus,pool in sorted(pools.items()):
        weights=groups[genus]
        total=sum(weights.values())
        for p,m in sorted(weights.items()):
            leaves[p]+=pool*m/total
    return leaves

def derive(stats,g,lengths,paths,anchors,gate=None,intersect=True):
    species,ties,_=stats
    kept=set(paths) if gate is None else {a for a,p in paths.items() if anchors.get(p,0)>0}
    if gate:
        for (h,a),(n,_,q,A,U) in species.items():
            if h==g and pass_gate(n,A,U,lengths[a],*gate):kept.add(a)
    basis,promoted=Counter(),Counter()
    for (h,a),(_,_,q,_,_) in species.items():
        if h!=g:continue
        p=paths[a] if a in kept else paths[a][:-1]
        basis[p,a,1]+=q
        if a not in kept:promoted[p,a]+=q
    for (h,c),(_,q) in ties.items():
        if h!=g:continue
        k=tuple(a for a in c if a in kept) if intersect else c
        k=k or c
        p=lca([paths[a] for a in k])
        for a in k:basis[p,a,len(k)]+=q
    return distribute(basis,lengths,anchors,promoted if gate else None,paths)

def save_tables(out,stats,lengths,paths,contigs):
    species,ties,status=stats
    names=sorted(lengths)
    index={a:i for i,a in enumerate(names)}
    tables=[
        ("species_dict",("s","accession_version","L_s","lineage","n_contigs"),
         ((index[a],a,lengths[a],";".join(paths[a]),contigs[a]) for a in names)),
        ("species_stats",("G","s","n","n_solo","Q","A","U"),
         ((g,index[a],*v) for (g,a),v in sorted(species.items()))),
        ("competitor_sets",("G","C","n_tie","Q_tie"),
         ((g,",".join(str(index[a]) for a in c),*v) for (g,c),v in sorted(ties.items()))),
        ("status_counts",("G",*STATES),((g,*(status[g,s] for s in STATES)) for g in GRIDS))]
    for name,header,rows in tables:
        with (out/(name+".tsv")).open("x",encoding="utf-8",newline="") as f:
            writer=csv.writer(f,delimiter="\t",lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)

def load_tables(out):
    def entries(name):
        with (out/(name+".tsv")).open(encoding="utf-8",newline="") as f:
            yield from csv.DictReader(f,delimiter="\t")
    d={int(r["s"]):r for r in entries("species_dict")}
    def acc(i):return d[int(i)]["accession_version"]
    lengths={acc(i):int(r["L_s"]) for i,r in d.items()}
    paths={acc(i):tuple(r["lineage"].split(";")) for i,r in d.items()}
    species={(int(r["G"]),acc(r["s"])):[int(r[k]) for k in ("n","n_solo","Q","A","U")]
             for r in entries("species_stats")}
    ties={(int(r["G"]),tuple(map(acc,r["C"].split(",")))):[int(r["n_tie"]),int(r["Q_tie"])]
          for r in entries("competitor_sets")}
    status={(int(r["G"]),k):int(r[k]) for r in entries("status_counts") for k in STATES}
    return (species,ties,status),lengths,paths
