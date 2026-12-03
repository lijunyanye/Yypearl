"""Single-visit taxonomic profiler. Linux for native tools, portable table replay."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import warnings
from collections import Counter, defaultdict
from decimal import Decimal
from functools import cached_property
from pathlib import Path
from types import SimpleNamespace
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "kernels.zip"))
import hybrid
import assembly, fusion, h1, habitat, joint, native, native_h1, prediction_helpers
import predict_profile, pruning, short_inputs, strong, taxonomy_mapping as tx, v2

DB = "gtdb-r226-c200-dbv1.syldb"
SPARSE = "gtdb-r226-c1000-dbv1.syldb"
FUNGI = "fungi-refseq-2025-10-11-c200-dbv1.syldb"
MAP = "gtdb_r226_to_ncbi_20260701.tsv"
BRIDGE = "r226_cluster_july_species.tsv"
LINES = "gtdb_r226_lineages.tsv.gz"
SNAP = "cami_20260701_assembly_summary.txt"
H1_DECISION_SHA = "cb80b202efb1ca3705f6d8c595d17ed9795ba9fdf07275ecc5513c8af8801c37"
H1_TABLES = ("species_dict.tsv","species_stats.tsv","competitor_sets.tsv","status_counts.tsv")
MODE = ("short.gtdb","short.ncbi","long.gtdb","long.ncbi")

def digest(path, method="sha256"):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, method).hexdigest()

def require(ok, message):
    if not ok:
        raise ValueError(message)

def table(raw):
    return csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t")

def write_file(path, data):
    with path.open("xb") as out:
        out.write(data)

class References:
    def __init__(self, folder):
        self.folder = Path(folder)
    def file(self, name):
        return self.folder / name
    @cached_property
    def mapping(self):
        return {r["accession_version"]:(r["ncbi_target_taxid"],r["species_ancestor_taxid"])
                for r in table(self.file(MAP).read_bytes())}
    @cached_property
    def tree(self):
        return tx.taxonomy(self.file("july/nodes.dmp"))
    @cached_property
    def bridge(self):
        return v2.references(self.file(BRIDGE),self.file(MAP))
    @cached_property
    def lineages(self):
        with gzip.open(self.file(LINES),"rt",encoding="utf8") as f:
            return {r["accession_version"]:r["gtdb_lineage"] for r in csv.DictReader(f,delimiter="\t")}
    @cached_property
    def july(self):
        with self.file(SNAP).open(encoding="utf8") as f:
            return {r[0]:(r[19].rstrip("/"),int(r[6]),r[24]) for r in csv.reader(f,delimiter="\t")
                    if r and r[0].startswith("GCF_") and r[14].replace("/","-") <= "2026-07-01"}
    @cached_property
    def fungal(self):
        return {r["sketched_accession"]:int(r["july_species_key"]) for r in
                table(self.file("trigger_lookup/fungal_triggers.tsv").read_bytes()) if r["july_species_key"].isdigit()}
    @cached_property
    def choices(self):
        result = defaultdict(list)
        with self.file("ssr1_choices.tsv").open(encoding="ascii") as f:
            for row in csv.DictReader(f,delimiter="\t"):
                result[row["representative"]].append((int(row["species"]),row["assembly"]))
        return result

def verify_refs(refs, names):
    # Memoise only on the same private account and immutable mounted reference files.
    cache=os.environ.get("CAMI_VERIFY_CACHE")
    if cache:
        root=Path(cache)
        try:
            root.mkdir(mode=0o700,parents=True,exist_ok=True)
            st = root.lstat()
            cache = (hasattr(os, "geteuid") and root.is_dir() and not root.is_symlink()
                     and st.st_uid == os.geteuid() and st.st_mode & 0o077 == 0)
        except OSError:
            cache = False
    lock = json.loads((HERE/"reference_lock.json").read_bytes())
    for name in names:
        expected = lock["sha256"][name]
        p=refs.file(name).resolve(strict=True)
        st=p.stat()
        signature=[str(p),st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns,st.st_ctime_ns,expected]
        if cache:
            receipt=root/hashlib.sha256(str(p).encode()).hexdigest()
            try:
                if not receipt.is_symlink() and json.loads(receipt.read_bytes())==signature:
                    continue
            except (OSError, ValueError):
                pass  # A missing or unreadable receipt requires a fresh hash.
        require(digest(p)==expected, "Reference digest mismatch: "+name)
        if cache:
            try:
                with tempfile.TemporaryDirectory(dir=root) as staging:
                    candidate = Path(staging) / "receipt"
                    candidate.write_bytes(json.dumps(signature).encode())
                    os.replace(candidate, receipt)
            except OSError:
                cache = False  # The asset digest above was verified.

def tool(name):
    bundled = HERE / "tools" / name
    return str(bundled) if bundled.is_file() else shutil.which(name) or name


def available_memory(meminfo=Path("/proc/meminfo"), cgroup=Path("/sys/fs/cgroup")):
    with meminfo.open() as stream:
        available = next(int(line.split()[1]) * 1024 for line in stream if line.startswith("MemAvailable:"))
    groups = [cgroup]
    membership = Path("/proc/self/cgroup")
    if membership.is_file():
        for line in membership.read_text().splitlines():
            if line.startswith("0::/"):
                sub = cgroup / line[4:].lstrip("/")
                if ".." not in sub.parts:
                    groups.extend(p for p in (sub, *sub.parents) if cgroup in p.parents)
    for group in groups:
        limit, current = group / "memory.max", group / "memory.current"
        if limit.is_file() and (value := limit.read_text().strip()) != "max":
            usage = int(current.read_text())
            inactive = 0
            try:
                with (group / "memory.stat").open() as stats:
                    inactive = next((int(row.split()[1]) for row in stats
                                     if row.startswith("inactive_file ")), 0)
            except FileNotFoundError:
                pass
            working_set = max(0, usage - inactive)
            available = min(available, max(0, int(value) - working_set))
    return available


def scan(sid, sketch, db, out, threads, mode="profile", ani=95):
    subprocess.run([tool("sylph"),mode,"-m",str(ani),"-M","10","--min-contain","7","-t",str(threads),
                    str(db),str(sketch),"-o",str(out)],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    data = out.read_bytes()
    rows = table(data)
    require("Sample_file" in (rows.fieldnames or ()) and all(r["Sample_file"]==sid for r in rows),
            "Scan belongs to a different visit")
    return data

def gtdb(sid, data, refs, scan_id=None):
    return native.block(sid,table(data),refs.lineages,scan_id or sid,0)[0].encode()

def short_post(sid, full, hits, report, dense, refs, final, biome, scan_id=None, hit_id=None):
    rows = list(table(dense))
    require(all(r["Sample_file"]==(scan_id or sid) for r in rows),"Unexpected dense scan ID")
    if final and biome=="human-gut":
        require(any(Decimal(r["Eff_cov"])>0 for r in rows),"Empty positive c200 scan in short human-gut")
    positive = strong.anchors(dense,hits,refs.mapping,refs.tree[0])
    pruned = pruning.prune(full,hits,"0.001",refs.tree[0],hit_id if hit_id is not None else sid)
    base,_ = strong.derive(pruned,report,positive,refs.tree[0])
    filtered = v2.derive(sid,dense,base,refs.bridge,scan_id)[0] if final else base
    result,receipt = habitat.transform(filtered,biome,platform="short",anchors=positive)
    return result,base,filtered,receipt

def short_full(sid, counts, hits, refs, scratch):
    db = refs.file("s16")
    args = SimpleNamespace(bracken=counts,sizes=refs.file("short_ncbi_july/species_genome_size.txt.gz"),
            viral_sizes=refs.file("short_ncbi_july/viral_assembly_summary.txt"),nodes=db/"nodes.dmp",names=db/"names.dmp",
            source_taxonomy=db,target_taxonomy=refs.file("july"),source_history_mode="conservative_no_history",
            taxonomy_id="NCBI 2026-07-01",sample_id=sid,output_dir=scratch/"base",
            length_strategy="reestimate",candidate_length_table=refs.file("short_ncbi_july/candidate_lengths.tsv"),profile_inputs=None)
    predict_profile.predict(args)
    raw = (args.output_dir/"profile_cami.profile").read_bytes()
    direct, meta = fusion.parse_baseline(raw,sid)
    cov = {"prokaryote":Counter(),"fungus":Counter()}
    for r in table(hits):
        if r["profile_hit"]=="1" and r["july_species_taxid"]:
            val = float(r["profile_coverage"])
            require(math.isfinite(val) and val>0 and r["july_rank"] in ("species","strain"),"Invalid projected coverage")
            cov[r["domain"]][int(r["july_species_taxid"])]+=val
    fusion.add_july_metadata(meta,set(cov["prokaryote"])|set(cov["fungus"]),refs.file("july"))
    return hybrid.derive(sid,"ALL",raw,direct,meta,cov)[0]

def read_fastq(stream):
    while head:=stream.readline():
        seq=stream.readline().rstrip(b"\r\n")
        plus=stream.readline()
        qual=stream.readline().rstrip(b"\r\n")
        require(head.startswith(b"@") and plus.startswith(b"+") and seq and len(seq)==len(qual),"Invalid FASTQ")
        yield head,seq,qual

def paired_files(a, tmp):
    from contextlib import ExitStack
    from itertools import zip_longest
    with ExitStack() as stack:
        def records(path):
            return read_fastq(stack.enter_context(gzip.open(path,"rb") if str(path).endswith(".gz") else open(path,"rb")))
        if a.interleaved:
            itr=records(a.interleaved)
            pairs=zip_longest(itr,itr)
        else:
            pairs=zip_longest(records(a.r1),records(a.r2))
        paths=[tmp/"r1.fa.gz",tmp/"r2.fa.gz",tmp/"interleaved.fq.gz"]
        outputs=[stack.enter_context(gzip.open(p,"wb",compresslevel=1)) for p in paths]
        count=0
        warned_length=False
        for left,right in pairs:
            require(left is not None and right is not None,"Unpaired trailing read")
            tag=[]
            for mate,record in enumerate((left,right),1):
                fields=record[0][1:].split()
                require(fields,"Empty mate ID")
                token=fields[0]; suffix=b"/"+str(mate).encode()
                if token.endswith((b"/1",b"/2")):
                    require(token.endswith(suffix) and len(token)>2,"Wrong mate orientation")
                    token=token[:-2]
                if len(fields)>1 and fields[1][:2] in (b"1:",b"2:"):
                    require(fields[1][:2]==str(mate).encode()+b":","Invalid mate metadata")
                tag.append(token)
            if tag[0] != tag[1] and tag[0].endswith(b".1") and tag[1].endswith(b".2"):
                tag = [value[:-2] for value in tag]
            require(tag[0] and tag[0]==tag[1],"Different mate IDs")
            for n,(header,seq,qual) in enumerate((left,right)):
                if a.track=="short.ncbi" and a.mode=="s16-hybrid":
                    require(len(seq)>=35,"S16 requires at least 35 bp per mate")
                    if len(seq)!=150 and not warned_length:
                        warnings.warn("Read length differs from 150 bp. Bracken uses the locked 150 bp distribution.")
                        warned_length=True
                data=header.rstrip(b"\r\n")+b"\n"+seq+b"\n+\n"+qual+b"\n"
                outputs[n].write(b'>'+tag[n]+b'/'+str(n+1).encode()+b'\n'+seq+b'\n')
                outputs[2].write(data)
            count+=1
        require(count>0,"Empty paired input")
    return paths,count

def make_sketch(sid, paths, c, threads, tmp):
    folder=tmp/("sketch"+str(c))
    folder.mkdir()
    args=["-r",str(paths[0])] if len(paths)==1 else ["-1",str(paths[0]),"-2",str(paths[1])]
    subprocess.run([tool("sylph"),"sketch","-c",str(c),"-k","31","-t",str(1 if len(paths)==2 else threads),"-S",sid,"-d",folder,*args],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    result,=folder.glob("*.sylsp")
    return result

def locked_n(decision):
    evidence=json.loads(Path(decision).read_bytes())
    comparisons=evidence["comparisons"]
    require(set(comparisons)=={"H0-prime","long.c200"},"Invalid H1 development comparison")
    passed=all(x["donors_won"]>=5 and min(x["default_rank_margin"],x["metric_equal_rank_margin"])>1e-9
               for x in comparisons.values())
    n=evidence["h1_n"]
    require(n==(4 if passed else 3),"Inconsistent H1 threshold decision")
    return n

def long_h1(sid, ont, sketch, baseline, refs, tmp, a, dest, query=None):
    n=locked_n(a.decision)
    candidates=sorted({joint.acc(r) for r in table(query if query is not None else scan(sid,sketch,refs.file(DB),tmp/"query.tsv",a.threads,"query",90))})
    require(candidates,"Empty H1 nominations")
    from reference_io import archive_reps, budget
    archive_reps(refs,candidates)
    paths={c:tuple(refs.lineages[c].split(";")) for c in candidates}
    require(len(set(paths.values()))==len(paths),"Ambiguous R226 paths")
    compressed=sum((refs.file("cache")/(c+"_genomic.fna.gz")).stat().st_size for c in candidates)
    budget(tmp,6*(compressed+ont.stat().st_size))
    lengths,contigs=prediction_helpers.reference(refs.file("cache"),candidates,tmp/"ref.fa")
    count,_=prediction_helpers.queries(ont,tmp/"query.fa",None)
    total=sum(lengths.values())
    part=next((v for limit,v in [(3.8e9,"4G"),(8e9,"8G"),(16e9,"16G"),(32e9,"32G")] if total<limit),None)
    require(part,"Candidate index exceeds approved single-part size")
    available=available_memory()
    require(available>=8*total+2_000_000_000,"Insufficient available RAM for a single minimap2 index")
    command=[tool("minimap2"),"-x","map-ont","-c","--secondary=yes","-p","0.8","-N","50","-I",part,
             "-K","32M","-t",str(a.threads),"--split-prefix",tmp/"parts",tmp/"ref.fa",tmp/"query.fa"]
    with (tmp/"minimap.log").open("wb") as log,subprocess.Popen(command,stdout=subprocess.PIPE,stderr=log) as p:
        try:
            stats=h1.aggregate(Path("/proc/self/fd")/str(p.stdout.fileno()),count,paths)
            require(p.wait()==0,"minimap2 failed")
        finally:
            if p.poll() is None: p.kill()
            p.stdout.close()
    require((tmp/"minimap.log").read_text().count("loaded/built the index for")==1,"Multiple index parts")
    anchors={tuple(r[2].split("|")):Decimal(r[4]) for r in profile_rows(baseline)}
    h1.save_tables(dest,stats,lengths,paths,contigs)
    raw=native_h1.profile(sid,h1.derive(stats,5,lengths,paths,anchors,(n,.70)))
    return raw,{"|".join(p):str(m) for p,m in anchors.items() if len(p)==7 and m>0}

def replay_h1(folder,sid,species_anchors):
    stats,lengths,paths=h1.load_tables(folder)
    anchors={tuple(p.split("|")):Decimal(m) for p,m in species_anchors.items()}
    return native_h1.profile(sid,h1.derive(stats,5,lengths,paths,anchors,(4,.70)))

def profile_rows(raw):
    return [line.split("\t") for line in raw.decode().splitlines() if line and not line.startswith(("@","#"))]

def prok_pool(keys,mapping,choices,available):
    nominated={}
    missing=set()
    def add(acc,tax):
        require(acc not in nominated or nominated[acc]==tax,"Conflicting July label")
        nominated[acc]=tax
    for key in keys:
        target,species=mapping[key]
        base=int(species or target) if (species or target).isdigit() else 0
        options=dict(choices.get(key,()))
        if not options or (species.isdigit() and set(options)<={int(species)}):
            if base:add(key,base)
            continue
        picked={}
        fallback=False
        for tax,acc in sorted(options.items()):
            if acc==key or available(acc):picked[tax]=acc
            else:
                missing.add(acc)
                fallback=True
        own = key in options.values()
        if base and not own and (fallback or (species.isdigit() and base not in picked)):picked[base]=key
        for tax,acc in picked.items():add(acc,tax)
    return nominated,len(missing)

def long_ncbi(sid, sketch, refs, tmp, args, shared_scans=None):
    from reference_io import materialize, archive_reps, budget
    n=args.threads
    def hits(db, name, mode="profile"):
        if shared_scans is None:return list(table(scan(sid,sketch,refs.file(db),tmp/name,n,mode)))
        key=(sid,db,mode)
        if key in shared_scans:write_file(tmp/name,shared_scans[key])
        else:shared_scans[key]=scan(sid,sketch,refs.file(db),tmp/name,n,mode)
        return list(table(shared_scans[key]))
    keys=sorted({joint.acc(r) for r in hits(DB,"prok.tsv")})
    archive_reps(refs,keys)
    nominated,unavailable=prok_pool(keys,refs.mapping,refs.choices if args.ssr1 else {},
                                     lambda acc:acc in keys or materialize(acc,refs,args.fetch_july))
    files={acc:(refs.file('cache') if acc in keys else refs.file('cache')/'july')/(acc+'_genomic.fna.gz') for acc in nominated}
    for r in hits(FUNGI,"fungus.tsv"):
        acc=joint.acc(r)
        if acc in refs.fungal and acc in refs.july and materialize(acc,refs,args.fetch_july):
            nominated[acc]=refs.fungal[acc]
            files[acc]=refs.file('cache')/'july'/(acc+'_genomic.fna.gz')
    for r in hits("viral.syldb","virus.tsv"):
        acc=joint.acc(r)
        require(acc in refs.july and materialize(acc,refs,args.fetch_july),"Missing frozen viral reference")
        nominated[acc]=refs.july[acc][1]
        files[acc]=refs.file('cache')/'july'/(acc+'_genomic.fna.gz')
    def lineage(node):
        return tx.lineage(node,*refs.tree) if node else []
    aliases=defaultdict(list)
    for acc,tax in sorted(nominated.items()):
        if not lineage(tax): continue
        file=files[acc]
        st=file.stat()
        aliases[assembly.assembly_key(file,st.st_size,st.st_mtime_ns)].append(acc)
    labels={}
    for group in aliases.values():
        chains=[lineage(nominated[k]) for k in group]
        common=set(chains[0]).intersection(*chains[1:])
        labels[group[0]]=next((i for i,r in chains[0] if (i,r) in common),0)
    cov=Counter()
    hosts=hits("human_c200.syldb","host.tsv","query")
    if hosts:
        require(len(hosts)==1 and joint.acc(hosts[0])=="GCF_000001405.40","Invalid host query")
        value=float(hosts[0]["Eff_cov"])
        require(math.isfinite(value) and value>0,"Invalid host coverage")
        cov[9606]=value
    if labels:
        sources=[files[acc] for acc in sorted(labels)]
        budget(tmp,6*sum(p.stat().st_size for p in sources))
        for path in sources: (tmp/path.name).symlink_to(path.resolve())
        subprocess.run([tool("sylph"),"sketch","-t","1","-k","31","-c","50","-o","db","-g",
                        *sorted(p.name for p in sources)],cwd=tmp,check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
        for row in table(scan(sid,sketch,tmp/"db.syldb",tmp/"competitive.tsv",n)):
            node=labels[joint.acc(row)]
            weight=float(row["Eff_cov"])
            require(math.isfinite(weight) and weight>=0,"Invalid nonhost coverage")
            dest=next((i for i,r in lineage(node) if r=="species"),node)
            cov[dest]+=weight
    require(sum(cov.values())>0,"No quantifiable community")
    names=predict_profile.read_names(refs.file("july/names.dmp"),{i for t in cov for i,_ in lineage(t)})
    raw=joint.profile(sid,cov,lineage,names)
    if args.track=="short.ncbi":
        positive=strong.anchors((tmp/"prok.tsv").read_bytes(),b"",refs.mapping,refs.tree[0])
        model="short"
    else:
        model="long";positive=None
    gut,biorec=habitat.transform(raw,"human-gut",platform=model,anchors=positive)
    pool_sha=hashlib.sha256(json.dumps(sorted(nominated.items())).encode()).hexdigest()
    audit=dict(pool_sha256=pool_sha,ssr1_http404=unavailable,nominated=len(nominated),joint_genomes=len(labels),unresolved_weight=cov[0],habitat=biorec)
    if getattr(args,"retain_scans",False):audit["total_eff_cov"]=sum(cov.values())
    return raw,gut,audit

def check_args(a):
    require(re.fullmatch(r"[A-Za-z0-9_.-]+",a.sample_id) and a.sample_id not in (".",".."),"Invalid sample ID")
    require(a.threads>0,"Positive thread count required")
    if a.track=="short.ncbi":require(a.biome in ("generic","human-gut"),"Choose the short.ncbi habitat explicitly")
    if a.track.startswith("short"):
        require(not a.ont and (bool(a.interleaved) != bool(a.r1 and a.r2)) and bool(a.r1)==bool(a.r2),"Select one paired input")
    else:
        require(a.ont and not any([a.r1,a.r2,a.interleaved]),"Select one single-end ONT input")
    require(not a.both or a.track=="long.ncbi","Both modes are published together for long.ncbi")
    require(not a.h1 or (a.track=="long.gtdb" and a.decision),"H1 requires long.gtdb and the signed n decision")
    require(a.mode=="s16-hybrid" or a.track=="short.ncbi","July-only backup applies to short.ncbi")
    require(not a.baseline or (a.track=="short.ncbi" and a.mode=="s16-hybrid"),"Invalid baseline option")
    require(not a.ssr1 or a.track=="long.ncbi" or a.mode=="sylph-july-pure","Invalid extension option")
    if a.h1:require(str(a.ont).endswith(".gz"),"H1 uses gzip-compressed ONT FASTQ")
    if a.h1:require(a.decision_sha256 and digest(a.decision)==a.decision_sha256,"H1 gate SHA mismatch")
    require(not (a.track=="long.ncbi" and not a.both),"long.ncbi must preserve both habitat modes")

def run(a,prepared=None,shared_scans=None):
    require(a.scratch is not None, "Native profiling requires --scratch")
    check_args(a)
    sid=a.sample_id
    refs=References(a.refs)
    pure=a.track=="short.ncbi" and a.mode=="sylph-july-pure"
    names=[DB,LINES]
    if a.track.endswith("ncbi"):
        names += [MAP,"july/nodes.dmp","july/names.dmp",FUNGI]
    if a.track=="short.ncbi" and not pure:
        names += [SPARSE,BRIDGE,short_inputs.FUNGI,"short_ncbi_july/species_genome_size.txt.gz","short_ncbi_july/viral_assembly_summary.txt","short_ncbi_july/candidate_lengths.tsv",
                  *["s16/"+s for s in ("nodes.dmp","names.dmp","hash.k2d","opts.k2d","taxo.k2d","database150mers.kmer_distrib")],
                  "july/merged.dmp","july/delnodes.dmp"]
    if a.track=="long.ncbi" or pure: names += ["trigger_lookup/fungal_triggers.tsv",SNAP,"viral.syldb","human_c200.syldb"]
    if a.ssr1: names.append("ssr1_choices.tsv")
    verify_refs(refs,names)
    require(subprocess.check_output([tool("sylph"),"--version"],text=True).strip()=="sylph 1.0.0","Sylph build")
    require(digest(tool("sylph"))=="a8bfdf5f296c2437ac7e01d74533084226e380a74ff00f8c35767363f2f42394","Sylph executable digest")
    if a.h1: require(Path(tool("minimap2")).is_file(), "Missing minimap2")
    if a.h1: require(digest(tool("minimap2"))=="b6c81294dc0b68b2f54f8e2f6f3ad6be71a40bccc47a6e244ecebc73bae9501d","Frozen minimap2 binary SHA")
    if a.h1: require(subprocess.check_output([tool("minimap2"),"--version"],text=True).strip()=="2.31-r1302","minimap2 build")
    output=Path(a.output)
    require(not output.exists(),"Output exists")
    output.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=a.scratch) as td, tempfile.TemporaryDirectory(dir=output.parent) as publish:
        tmp=Path(td)
        dest=Path(publish)/"publish"
        dest.mkdir()
        if a.track.startswith("short"):
            paths,count=paired_files(a,tmp)
            sketch=make_sketch(sid,paths[:2],50 if pure else 200,a.threads,tmp)
        else:
            sketch=prepared if prepared is not None else make_sketch(sid,[a.ont],50 if a.track=="long.ncbi" else 200,a.threads,tmp)
        if a.track!="long.ncbi" and not pure:
            dense=(shared_scans[sid, DB, "profile"] if shared_scans is not None else scan(sid,sketch,refs.file(DB),tmp/"dense.tsv",a.threads))
        if a.track.endswith(".gtdb"):
            raw=gtdb(sid,dense,refs)
            if a.h1: raw,species_anchors=long_h1(sid,a.ont,sketch,raw,refs,tmp,a,dest,shared_scans.get((sid, DB, "query")) if shared_scans is not None else None)
            write_file(dest/"result.profile",raw)
        elif a.track=="short.ncbi" and not pure:
            with ZipFile(HERE/"kernels.zip") as z: z.extract("kraken_report.py",tmp)
            short_inputs.classify(tmp/"s16",refs.file("s16"),Path(sys.prefix),paths[2],count,tmp/"kraken_report.py",a.threads)
            for group,lib in (("prokaryote",SPARSE),("fungus",FUNGI)):
                scan(sid,sketch,refs.file(lib),tmp/(group+".profile.tsv"),a.threads)
            short_inputs.mapped_hits(tmp,refs.folder,sid,sid)
            hits=(tmp/"sylph_hits.tsv").read_bytes()
            full=short_full(sid,tmp/"s16/bracken_species.tsv",hits,refs,tmp)
            result,_,_,audit=short_post(sid,full,hits,(tmp/"s16/kraken.extended.report").read_bytes(),dense,refs,
                                        not a.baseline,a.biome)
            write_file(dest/"result.profile",result)
            write_file(dest/"habitat.json",json.dumps(audit,sort_keys=True).encode())
        else:
            generic,gut,audit=long_ncbi(sid,sketch,refs,tmp,a,shared_scans)
            if getattr(a, "retain_scans", False):
                for name in ("virus.tsv", "competitive.tsv"):
                    source = tmp/name
                    write_file(dest/name, source.read_bytes() if source.exists() else (tmp/"virus.tsv").read_bytes().splitlines(keepends=True)[0])
                audit["scan_sha256"] = {name:digest(dest/name) for name in ("virus.tsv", "competitive.tsv")}
            write_file(dest/"competition.json",json.dumps(audit,sort_keys=True).encode())
            if pure:write_file(dest/"result.profile",gut if a.biome=="human-gut" else generic)
            write_file(dest/"generic.profile",generic)
            write_file(dest/"human-gut.profile",gut)
        write_file(dest/"receipt.json",json.dumps({"sample":sid,"track":a.track,"h1_n":locked_n(a.decision) if a.h1 else None,
                   "decision_sha256":a.decision_sha256 if a.h1 else None,"mode":a.mode if a.track=="short.ncbi" else None,
                   "ssr1":a.ssr1,"baseline":a.baseline,"biome":a.biome if a.track=="short.ncbi" else None,
                   "competition_sha256":digest(dest/"competition.json") if (dest/"competition.json").is_file() else None,
                   "kernels_sha256":digest(HERE/"kernels.zip"),"reference_lock_sha256":digest(HERE/"reference_lock.json"),
                   "species_anchors":species_anchors if a.h1 else None,
                   "tables":{n:digest(dest/n) for n in H1_TABLES} if a.h1 else {},
                   "profiles":{p.name:digest(p) for p in dest.glob("*.profile")}},sort_keys=True).encode())
        dest.rename(output)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--track",choices=MODE,required=True)
    for key in ("sample-id","refs","output"): p.add_argument("--"+key,required=True)
    for key in ("ont","r1","r2","interleaved","scratch","decision"): p.add_argument("--"+key,type=Path)
    p.add_argument("--decision-sha256")
    p.add_argument("--mode",choices=("s16-hybrid","sylph-july-pure"),default="s16-hybrid")
    p.add_argument("--threads",type=int,default=12)
    p.add_argument("--biome",choices=("generic","human-gut"),default="generic")
    for key in ("baseline","both","ssr1","h1","fetch-july"): p.add_argument("--"+key,action="store_true")
    run(p.parse_args())
