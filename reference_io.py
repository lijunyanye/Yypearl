"""Verified public reference caches for the standalone profiler."""
import contextlib
import time
import subprocess
import email.utils
import csv
import hashlib
import http.client
import json
import os
import re
import shutil
import tarfile
import tempfile
import urllib.parse
from pathlib import Path, PurePosixPath
import profile_cli as c
ACC=re.compile(r"GC[AF]_\d+\.\d+")
def jsonfile(p):return json.loads(Path(p).read_bytes())
def seal_archive(path, lock):
    expected=jsonfile(lock)['r226_archive']
    before=path.stat()
    if c.digest(path)!=expected:
        raise ValueError("R226 archive digest differs")
    after=path.stat()
    c.require((before.st_dev,before.st_ino,before.st_size,before.st_mtime_ns,before.st_ctime_ns)==
              (after.st_dev,after.st_ino,after.st_size,after.st_mtime_ns,after.st_ctime_ns),"Archive changed during seal")
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        staged=Path(tmp)/'receipt'
        staged.write_text(json.dumps(dict(sha256=expected,bytes=after.st_size,mtime_ns=after.st_mtime_ns)))
        os.replace(staged,Path(str(path)+'.k09.json'))

def verify_archive_receipt(path, expected):
    receipt = jsonfile(Path(str(path) + '.k09.json'))
    stat = path.stat()
    c.require((receipt.get('sha256'), receipt.get('bytes'), receipt.get('mtime_ns')) ==
              (expected, stat.st_size, stat.st_mtime_ns), 'Unverified R226 archive')

def budget(folder,extra):
    usage=shutil.disk_usage(folder)
    c.require(0<=extra and usage.free>=extra+2_000_000_000,'Projected filesystem budget exceeded')
@contextlib.contextmanager
def archive_stream(path):
    tool = shutil.which('pigz') or shutil.which('gzip')
    if not tool:
        with tarfile.open(path, 'r|gz') as archive:
            yield archive
        return
    with subprocess.Popen([tool, '-dc', str(path)], stdout=subprocess.PIPE) as proc:
        try:
            with tarfile.open(fileobj=proc.stdout, mode='r|') as archive:
                yield archive
        finally:
            proc.stdout.close()
            if proc.poll() is None:
                proc.terminate()

def archive_reps(refs,accessions):
    lock=jsonfile(c.HERE/'reference_lock.json')['r226_archive']
    cache=refs.file('cache');cache.mkdir(exist_ok=True)
    pending=set()
    for a in set(accessions):
        c.require(ACC.fullmatch(a),'Invalid representative')
        p=cache/(a+'_genomic.fna.gz');rec=Path(str(p)+'.k09.json')
        if p.is_file() and rec.is_file():
            v=jsonfile(rec)
            c.require(v['name']==p.name and v['archive_sha256']==lock and v['bytes']==p.stat().st_size
                      and v['member_sha256']==c.digest(p),'Invalid R226 cache receipt')
        else:pending.add(p.name)
    if not pending:return
    arch=refs.file('gtdb_genomes_reps_r226.tar.gz')
    verify_archive_receipt(arch, lock)
    with archive_stream(arch) as z:
        for member in z:
            name=PurePosixPath(member.name).name.removeprefix('RS_').removeprefix('GB_')
            if name not in pending or not member.isfile():continue
            budget(cache,member.size)
            with tempfile.TemporaryDirectory(dir=cache) as td:
                p=Path(td)/name
                with z.extractfile(member) as inp,p.open('xb') as out:shutil.copyfileobj(inp,out)
                c.require(p.stat().st_size==member.size,'Truncated representative')
                rr=dict(name=name,archive_sha256=lock,bytes=member.size,member_sha256=c.digest(p))
                receipt=Path(td)/'receipt'
                receipt.write_text(json.dumps(rr));os.replace(p,cache/name);os.replace(receipt,cache/(name+'.k09.json'))
            pending.remove(name)
            if not pending:break
    c.require(not pending,'Missing nominated representative(s)')
def materialize(acc,refs,online):
    c.require(ACC.fullmatch(acc) and acc in refs.july,'Unknown July version')
    base=refs.july[acc][0];loc=urllib.parse.urlsplit(base)
    c.require(loc.scheme=='https' and loc.netloc=='ftp.ncbi.nlm.nih.gov' and loc.path.startswith('/genomes/all/')
              and not loc.query and not loc.fragment and '..' not in loc.path and loc.path.split('/')[-1].startswith(acc+'_'),'Untrusted July location')
    name=loc.path.split('/')[-1]+'_genomic.fna.gz'
    cache=refs.file('cache')/'july';cache.mkdir(parents=True,exist_ok=True)
    path=cache/(acc+'_genomic.fna.gz');receipt=cache/(acc+'.md5')
    # Use a distinct namespace for July downloads and checksums.
    negative=cache/(acc+'.july404.json')
    stamp={'assembly':acc,'snapshot':jsonfile(c.HERE/'reference_lock.json')['sha256'][c.SNAP],'status':404}
    def absent():
        data=json.dumps(stamp,sort_keys=True).encode()
        with tempfile.TemporaryDirectory(dir=cache) as staging:
            staged = Path(staging) / "absence"
            staged.write_bytes(data)
            os.replace(staged, negative)
        return False
    def md5(text):
        matches=[r.split()[0] for r in text.splitlines() if r.split() and r.split()[-1]=='./'+name]
        c.require(len(matches)==1 and re.fullmatch(r'[0-9a-f]{32}',matches[0]),'Bad July publisher manifest')
        return matches[0]
    public=refs.file('public')
    cached=public/path.name;manifest=public/receipt.name
    for link in (path, receipt):
        if link.is_symlink() and not link.exists():
            link.unlink(missing_ok=True)
    if (not path.exists() or not receipt.exists()) and cached.is_file() and manifest.is_file():
        c.require(c.digest(cached,'md5')==md5(manifest.read_text()),'P5 cached FASTA checksum mismatch')
        for link, source in ((path, cached), (receipt, manifest)):
            if not link.exists():
                try:
                    link.symlink_to(os.path.relpath(source, link.parent))
                except FileExistsError:
                    if not link.is_file():
                        raise
    if path.exists() and receipt.exists():
        c.require(c.digest(path,'md5')==md5(receipt.read_text()),'July cache checksum mismatch')
        return True
    if negative.is_file():
        c.require(jsonfile(negative)==stamp,'Invalid frozen July absence');return False
    c.require(online,'July FASTA cache miss; supply the reference or enable --fetch-july')
    def attempt(suffix,target,limit):
        conn=http.client.HTTPSConnection(loc.netloc,timeout=120)
        try:
            conn.request('GET',loc.path+'/'+suffix);res=conn.getresponse()
            if res.status==404:return False
            if res.status == 429 or res.status >= 500:
                delay = res.getheader('Retry-After')
                if delay and not delay.isdigit():
                    delay = max(0, email.utils.parsedate_to_datetime(delay).timestamp()-time.time())
                error = OSError('HTTP '+str(res.status))
                error.retry_after = float(delay or 0)
                raise error
            c.require(res.status==200,'Public reference service error '+str(res.status))
            with target.open('xb') as f:
                while data:=res.read(1024**2):
                    c.require(f.tell()+len(data)<=limit,'Public reference size gate')
                    budget(cache,len(data));f.write(data)
            return True
        finally:conn.close()
    def fetch(suffix, target, limit):
        for i in range(4):
            try:
                return attempt(suffix, target, limit)
            except (OSError, http.client.HTTPException) as exc:
                target.unlink(missing_ok=True)
                delay = max(2**i, getattr(exc, 'retry_after', 0))
                if i == 3 or delay > 120:
                    raise
                time.sleep(delay)
    with tempfile.TemporaryDirectory(dir=cache) as t:
        t=Path(t);m=t/'manifest';p=t/'data'
        if not fetch('md5checksums.txt',m,16*1024**2):return absent()
        expected=md5(m.read_text())
        if path.exists():c.require(c.digest(path,'md5')==expected,'R226/July reference bytes conflict')
        else:
            if not fetch(name,p,2_000_000_000):return absent()
            c.require(c.digest(p,'md5')==expected,'July FASTA checksum mismatch')
            os.replace(p,path)
        os.replace(m,receipt);return True

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    sub=parser.add_subparsers(dest='action',required=True)
    sub.add_parser('seal-archive').add_argument('archive',type=Path)
    seal_archive(parser.parse_args().archive,c.HERE/'reference_lock.json')
