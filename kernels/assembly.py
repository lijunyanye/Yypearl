from functools import lru_cache
import gzip, hashlib
from joint import check

@lru_cache(maxsize=None)
def assembly_key(filename,size,mtime):
    """Ignore record labels and wrapping when collapsing identical reference assemblies."""
    records=[]
    current=None
    with gzip.open(filename,"rb") as source:
        for line in source:
            if line.startswith(b">"):
                if current is not None:records.append(current.digest())
                current=hashlib.sha256()
            elif line.strip():
                check(current is not None,"FASTA header")
                current.update(line.strip().upper())
    check(current is not None,"Empty FASTA")
    records.append(current.digest())
    return hashlib.sha256(b"".join(sorted(records))).digest()
