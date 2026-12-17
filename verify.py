"""PC-90099 reproduction driver."""
import os,sys,subprocess,resource,signal
from data import require,root,run,prepare,P
from family import upper,check_family
from ledger import expand,digest,source
import graft28 as graft, instrument

logs={
 "X28":"98045345968f6fee07f3c16d48f770912f061d60a3f69784b3eb61cdd10d06ea",
 "Z28":"3dedda29e7a9f5375c9824a8b7ee19c01cea18fc405131fc33b0741e7f1f25ae",
 "PX1920":"e6a97d7d16769c12fff1817dbba83935fbff9173ddb2bfdad4676f4694ce7161",
 "PZ1920":"5a73c195a812658040fccdd42ae1a5dbed752645a210ff5c71c481adf732e90e",
}
def build(n,src=None,extra=()):
    f=root/(n+".cpp")
    if src is not None:
        f=run/(n+".cpp");f.write_text(src)
    subprocess.run(["g++","-O3","-march=native","-std=c++20","-fopenmp",
                    "-Wall","-Wextra",*extra,str(f),"-o",str(run/n)],check=True)

def layout(p,s):
    if p==P:return "census28",s+"28",28
    return "period","P"+s+str(p),{1920:22,1280:14,768:8}[p]

def restore(s,p):
    engine,key,cutoff=layout(p,s)
    src=run/(s+("" if p==P else str(p))+".in")
    if p<1920:
        ledger=root/(key+".txt")
    else:
        ledger=run/(key+".txt")
        expand(root/(key+".counts.xz"),src,run/("restore_"+engine),ledger,logs[key])
    return src,ledger

def cover(s,p,ledger,src):
    if p==P or p==1920:
        prefix="" if p==P else "half"
        pairs=run/(prefix+"roots"+s+".txt")
        with src.open("rb") as inp,pairs.open("wb") as out:
            subprocess.run([str(run/(prefix+"join"))],stdin=inp,stdout=out,check=True)
        report=subprocess.check_output([str(run/("match28" if p==P else "halfmatch")),str(src),str(pairs),str(ledger)])
        print(p,s,report.decode().strip(),flush=True)
    else:
        n=12*(p//16)
        rows=ledger.read_text().splitlines()
        require(rows[0]==f"p {p} shift {n//12} stab rank {3*p-2}","singleton header")
        require(len(rows)==n+4 and rows[1]==f"polygons 1 {n}","singleton jobs")
        total=0
        for i in range(n):
            a=rows[i+2].split()
            require(a[:3]==["job","1",str(i)] and len(a)==7,"singleton job")
            visits,leaves,closed,q=map(int,a[3:])
            require(q==i and visits>=leaves>=1 and closed==0,"singleton contents")
            total+=visits
        cutoff=layout(p,s)[2]
        require(rows[-2:]==[f"done 1 {total} 0",f"through {cutoff} cuts 4 calls {total} hits 0"],"singleton totals")
        print(p,s,n,"singleton roots",total,"visits",flush=True)

def verify_one(s,p,physical,H,mode):
    engine,key,cutoff=layout(p,s)
    src,ledger=restore(s,p)
    cover(s,p,ledger,src)
    if p==1920:
        red=set()
        hits=0
        with ledger.open('rb') as f:
            for row in f:
                if row.startswith(b"hit "):
                    g,i,w,*a=map(int,row.split()[1:])
                    require(len(a)==w==22,"short closure")
                    hits+=1
                    for j in range(16):
                        red.add(tuple(sorted(physical[(x+j*1440)%23040] for x in a)))
        require(hits==2160,"wrong number of closures")
        check_family(H,s,red)
    elif p==P:
        with ledger.open('rb') as f:
            f.seek(-100,2)
            last=f.read().splitlines()[-1].decode()
        require(last.startswith("through 28 cuts 4 calls ") and last.endswith(" hits 0"),"full cutoff")
    if mode in ("full","all"):
        path=run/("rerun_"+key+".txt")
        with src.open('rb') as f,path.open('wb') as out:
            subprocess.run([str(run/engine),"4"],stdin=f,stdout=out,check=True)
        require(digest(path)==digest(ledger),"search log mismatch")
        print("Direct log matched",key,flush=True)
    if mode in ("audit","all") or (mode=="test" and p<1920):
        exe=run/("audit" if p==P else "replay"+str(p))
        result=subprocess.check_output([str(exe),str(src),str(ledger),"4",str(cutoff)])
        report=root/(("audit"+s+"28") if p==P else ("replay"+s+str(p)))
        require(result==report.with_suffix(".txt").read_bytes(),"checked traversal mismatch")
        print("Replay",key,result.decode(),flush=True)

def negative_checks():
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    env=dict(os.environ,OMP_NUM_THREADS="1")
    sample=run/"sample.txt"
    def action(exe,source,w,expected):
        result=subprocess.run([str(run/exe),str(run/source),str(sample),"4",str(w)],env=env,capture_output=True)
        require(result.returncode==expected,"unexpected control outcome "+exe)

    # Use a positive job. Keep the number and sizes of the closures, but
    # replace one coordinate in one of the recorded hit sets.
    with (run/"PX1920.txt").open() as f:
        job=next(a for a in f if a.startswith("job 3 2 "))
        hits=[row for row in f if row.startswith("hit 3 2 ")]
    require(len(hits)==int(job.split()[5])==18,"closure fixture")
    sample.write_text(job+"".join(hits))
    action("replay1920","X1920.in",22,0)
    a=hits[0].split()
    v=list(map(int,a[4:]))
    v[0]=next(q for q in range(23040) if q not in v)
    hits[0]=" ".join(a[:4]+list(map(str,sorted(v))))+"\n"
    sample.write_text(job+"".join(hits))
    action("replay1920","X1920.in",22,-signal.SIGABRT)

    # Break the hint producer in two ways. For both trials disable the
    # visit guard so a count mismatch cannot explain the rejection.
    jobs=[]
    with (run/"Z28.txt").open() as f:
        for row in f:
            if row.startswith("job 6 ") and 100<int(row.split()[3])<3000:jobs.append(row)
            if len(jobs)==8:break
    require(len(jobs)==8,"no live sample")
    sample.write_text("".join(jobs))
    action("audit","Z.in",28,0)
    template=graft.generate()
    guard="if(a.visits!=jobs[i].expected)abort();"
    require(template.count(guard)==1,"visit guard")
    template=template.replace(guard,"")
    for old,new in [("if(row>=0)rowids[nextid++]=row;",
                     "if(row>=0){rowids[nextid++]=row;rowids[nextid++]=row;}"),
                    ("basepoint=choose;return expand(choose,lb,b,out);",
                     "basepoint=choose;(void)out;return 0;")]:
        require(template.count(old)==1,"producer change failed")
        build("bad",template.replace(old,new))
        action("bad","Z.in",28,-signal.SIGABRT)
    print("Changed closure, doubled row and lost branches all rejected",flush=True)

def main(mode):
    os.chdir(root)
    os.environ.setdefault("OMP_NUM_THREADS","8")
    H,ph=prepare(P)
    upper(H)
    if mode=="upper":return
    if mode=="family":
        for s in "XZ":check_family(H,s)
        return
    positions={P:ph}
    for p in (1920,1280,768):positions[p]=prepare(p)[1]
    from periods import dimensions
    dimensions(prepared=True)
    for engine in ("census28","period"):
        build("restore_"+engine,source(root/(engine+".cpp")))
        if mode in ("full","all"):build(engine)
    for item in ("join","match28","halfjoin","halfmatch"):build(item)
    if mode in ("test","audit","all"):
        build("audit",graft.generate())
        for p in (768,1280,1920):
            build("replay"+str(p),instrument.generate(),("-DQUOTIENT="+str(p),))
    def sector(s):
        for p in (768,1280,1920,P):
            verify_one(s,p,positions[p],H,mode)
    if os.environ.get("BOTH_SECTORS")=="1":
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=2) as pool:
            list(pool.map(sector,"XZ"))
    else:
        for s in "XZ":sector(s)
    if mode in ("test","audit","all"):negative_checks()
    print(mode,"OK")

if __name__=="__main__":
    if len(sys.argv)!=2 or sys.argv[1] not in ("upper","family","quick","test","full","audit","all"):
        raise SystemExit("usage: python3 -B verify.py upper|family|quick|test|full|audit|all")
    main(sys.argv[1])
