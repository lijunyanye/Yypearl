import gzip, hashlib, json, os, tempfile
from pathlib import Path
def queries(source,dest,limit):
    n=bp=0
    with gzip.open(source,"rb") as f,dest.open("xb") as out:
        while limit is None or n<limit:
            name=f.readline()
            if not name:break
            seq,sep,qual=f.readline().strip(),f.readline(),f.readline().strip()
            if not name.startswith(b"@") or not sep.startswith(b"+") or not seq or len(seq)!=len(qual):
                raise ValueError("Malformed ONT FASTQ")
            out.write(f">{n}:F\n".encode()+seq+b"\n")
            n+=1
            bp+=len(seq)
    if not n:raise ValueError("Empty queries")
    return n,bp

def reference(cache,refs,dest):
    lengths,contigs={},{}
    with dest.open("xb") as out:
        for a in sorted(refs):
            n=L=0
            with gzip.open(cache/(a+"_genomic.fna.gz"),"rb") as f:
                for line in f:
                    if line.startswith(b">"):
                        n+=1
                        out.write(f">{a}:{n}\n".encode())
                    else:
                        seq=line.strip()
                        L+=len(seq)
                        out.write(seq+b"\n")
            if not n or not L:raise ValueError(f"Empty reference {a}")
            lengths[a],contigs[a]=L,n
    return lengths,contigs
