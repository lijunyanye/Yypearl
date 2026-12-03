from collections import Counter
from pathlib import Path
import re, math
from taxonomy_mapping import LEVEL_OF as LEVEL, RANK_HEADER
HEADER=RANK_HEADER.removeprefix("@Ranks:")

def check(ok,msg):
    if not ok:raise ValueError(msg)

def acc(row):
    import re
    match=re.search(r'(GC[AF]_\d{9}\.\d+)(?!\d)',Path(row["Genome_file"]).name)
    check(match,"Missing versioned accession")
    return match.group(1)

def profile(sid,direct,paths,names,protect=None):
    check(all(math.isfinite(x) and x>=0 for x in direct.values()),"Profile input")
    denom=sum(direct.values())
    check(denom>0,"No supported mass")
    exact={n:v/denom*10_000_000 for n,v in direct.items() if v>0}
    ticks={n:int(v) for n,v in exact.items()}
    for n in sorted(ticks,key=lambda n:(ticks[n]-exact[n],n))[:10_000_000-sum(ticks.values())]:
        ticks[n]+=1
    tree=Counter()
    for n,v in ticks.items():
        if n and v:
            for ancestor,_ in paths(n):tree[ancestor]+=v
    keep={x for n in (protect or ()) for x,_ in paths(n)}
    lines=[f"@SampleID:{sid}","@Version:0.9.2","@Ranks:"+HEADER,"@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE"]
    for node in sorted(tree,key=lambda n:(LEVEL[paths(n)[0][1]],n)):
        path=paths(node)
        rank=path[0][1]
        if (protect is not None and tree[node]<100 and node not in keep and
                rank in ("kingdom","phylum","class","order","family","genus","species") and any(n in (2,2157) for n,_ in path)):continue
        tax=[""]*(LEVEL[rank]+1)
        labels=tax.copy()
        for n,r in reversed(path):
            tax[LEVEL[r]]=str(n)
            labels[LEVEL[r]]=names[n]
        lines.append("\t".join((str(node),rank,"|".join(tax),"|".join(labels),f"{tree[node]/100000:.5f}")))
    return ("\n".join(lines)+"\n").encode()
