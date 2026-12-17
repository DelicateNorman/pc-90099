"""PC-90099: bind the exact input and validate physical logical operators."""
from pathlib import Path
from collections import Counter
from itertools import combinations
from hashlib import sha256
from urllib.request import urlopen

root=Path(__file__).resolve().parent
run=root/"run"
P=3840
N=12*P
source="https://kasai.ict.eng.isct.ac.jp/files/2601.08824_codes/H_P3840_J3_L12_dmax3_nc0-3_seed17622378158439083_best39_ub128_att56640.txt"
pin="232b7a652c8aeb65aa5adbd1ec477dacd36bfef51c938a5b96748c1345dd50b2"

def require(ok,msg):
    if not ok:raise ValueError(msg)

def matrices(P):
    path=run/"seed.txt"
    if path.exists():raw=path.read_bytes()
    else:
        with urlopen(source,timeout=60) as stream:raw=stream.read()
    require(sha256(raw).hexdigest()==pin,"seed digest")
    if not path.exists():path.write_bytes(raw)
    d=raw.decode().splitlines()
    require(d[:2]==["3840 3 12","17622378158439083"],"seed")
    a,b,c,e=[list(map(int,line.split())) for line in d[2:6]]
    require(all(len(v)==6 for v in (a,b,c,e)),"array size")
    f=[[(x*t+y)%P for t in range(P)] for x,y in zip(a,b)]
    g=[[(x*t+y)%P for t in range(P)] for x,y in zip(c,e)]
    def inverse(p):
        require(sorted(p)==list(range(P)),"affine map not bijective")
        inv=[0]*P
        for i,j in enumerate(p):inv[j]=i
        return inv
    fi,gi=[list(map(inverse,L)) for L in (f,g)]
    return {s:[tuple(P*j+(L if j<6 else R)[sign*(j-i)%6][t]
                     for j in range(12)) for i in range(3) for t in range(P)]
            for s,L,R,sign in (("X",f,g,1),("Z",gi,fi,-1))}

def bits(qs):
    return sum(1<<q for q in qs)

def basis(rows):
    basis={}
    for v in rows:
        while v:
            i=v.bit_length()
            if i not in basis:
                basis[i]=v
                break
            v^=basis[i]
    return basis

def rank(rows):
    return len(basis(rows))

def nonmember(A,x):
    while x:
        i=x.bit_length()
        if i not in A:return True
        x^=A[i]
    return False

def translate(q,p):
    j,u=divmod(q,p)
    d=p//16
    return j*p+((14*d+1)*u+9*d)%p

def geometry(rows,p):
    universe=set(rows)
    require(len(rows)==len(universe)==3*p,"duplicate row")
    for i in range(3):
        require(sorted(q for r in rows[p*i:p*(i+1)] for q in r)==list(range(12*p)),"partition")
    nb=[set() for _ in range(p*12)]
    for r in rows:
        require(len(r)==12 and tuple(translate(q,p) for q in r) in universe,"shift")
        if p>=1280:
            for x,y in combinations(r,2):
                require(x not in nb[y],"square")
                nb[x].add(y);nb[y].add(x)
    if p==3840:
        for r in rows:
            for x,y in combinations(r,2):
                require((nb[x]&nb[y]).issubset(r),"hexagon")

def prepare(p):
    run.mkdir(exist_ok=True)
    M=matrices(p)
    for s in "XZ":geometry(M[s],p)
    incident=[[] for _ in range(12*p)]
    for i,r in enumerate(M["Z"]):
        for q in r:incident[q].append(i)
    for r in M["X"]:
        require(all(n%2==0 for n in Counter(i for q in r for i in incident[q]).values()),"CSS")
    H={s:list(map(bits,M[s])) for s in "XZ"}
    require(rank(H["X"])==rank(H["Z"])==3*p-2,"ranks")
    shift=p//16
    physical=[]
    block=[p*j+r for r in range(shift) for j in range(12)]
    for k in range(p//shift):
        physical.extend(block)
        block=[translate(q,p) for q in block]
    require(sorted(physical)==list(range(12*p)) and all(
        translate(q,p)==physical[(i+12*shift)%(12*p)] for i,q in enumerate(physical)),"coordinates")
    pos={v:i for i,v in enumerate(physical)}
    for s,t in ("XZ","ZX"):
        raw=(f"{p} {shift}\n"+"".join(" ".join(str(pos[q]) for q in r)+"\n" for r in M[t]+M[s])).encode()
        name=s+("" if p==P else str(p))+".in"
        (run/name).write_bytes(raw)
        print(name,sha256(raw).hexdigest(),flush=True)
    return H,physical
