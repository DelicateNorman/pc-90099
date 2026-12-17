"""Shortest selections whose physical XOR is a nonzero stabilizer.
All coordinates here use the order 720*j + 120*k + r for t=120*j+r.
"""
from itertools import combinations
from collections import Counter
from data import require, basis
N=11520
STRIPE=(1<<720)-1

def order(x):
    # Slice t=120*j+r in each fixed-k block.
    return sum(((x>>(1920*k+120*j))&((1<<120)-1))<<(720*j+120*k)
               for k in range(6) for j in range(16))

def delta(x,j):
    b=720*j
    return x^(x>>b)^((x&((1<<b)-1))<<(N-b))

def split(A,project):
    """Image pivots with preimages and a basis of the kernel on A."""
    piv={}
    ker=[]
    for x in A:
        v=project(x)
        while v:
            k=v.bit_length()
            if k not in piv:
                piv[k]=v,x
                break
            a,b=piv[k]
            v^=a;x^=b
        else:
            ker.append(x)
    return piv,ker

def lift(piv,v):
    x=0
    while v:
        k=v.bit_length()
        require(k in piv,"not in image")
        a,b=piv[k]
        v^=a;x^=b
    return x

def small(piv,offset,cap,sets):
    """Enumerate a Hamming ball in an affine translate of a linear code."""
    found=set()
    avail=(1<<N)-1
    for _ in range(sets):
        # Reduce on fresh columns only; retain full rows on the right.
        rows=[w for w,x in piv.values()]
        ids=[]
        for i in range(len(rows)):
            j=0
            for v in rows[i:]:
                j|=v
            j&=avail
            require(j!=0,"dependent restriction")
            bit=j&-j
            a=next(t for t in range(i,len(rows)) if rows[t]&bit)
            rows[i],rows[a]=rows[a],rows[i]
            for t in range(len(rows)):
                if t!=i and rows[t]&bit:rows[t]^=rows[i]
            ids.append(bit)
            avail^=bit
        mask=sum(ids)
        base=offset
        for v,idbit in zip(rows,ids):
            require(v&mask==idbit,"bad pivots")
            if base&idbit:base^=v
        require(not base&mask,"offset")
        for h in range(1+cap//sets):
            for chosen in combinations(rows,h):
                v=base
                for u in chosen:v^=u
                if v.bit_count()<=cap:found.add(v)
    return found

def expand(x,K):
    for i in range(1<<len(K)):
        y=x
        for j,v in enumerate(K):
            if (i>>j)&1:y^=v
        yield y

def recover_X(w,x,B):
    # w = delta_2(x), |w|=1120. B=ker delta_2, allowing further
    # changes without changing w. Charge stripes with w=0 first.
    zero=STRIPE&~(w|(w>>720))
    proj=lambda u:delta(u,1)&zero
    C,K=split(B,proj)
    require(len(C)==23 and len(K)==605,"secondary rank")
    z=proj(x)
    candidates=small(C,z,10,6)
    require(len(candidates)==1,"secondary minimum count")
    for v in candidates:
        require(v.bit_count()==10,"secondary minimum")
        a=x^lift(C,v^z)
        # At equality, every pair of equal bits at distance 2 must
        # vanish except in the ten charged stripes.
        forced=~(w|sum(v<<(720*j) for j in range(16)))&((1<<N)-1)
        P,F=split(K,lambda y:y&forced)
        require(len(F)==1,"X minimum fiber")
        yield from expand(a^lift(P,a&forced),F)

def recover_Z(w,x,B,j):
    # At |w|=2|x| no selected bit may be outside supp(w).
    P,F=split(B,lambda v:v&~w)
    require(len(F)==(1 if j==2 else 3),"Z minimum fiber")
    yield from expand(x^lift(P,x&~w),F)

def verify(s,A,words):
    pool=[order(x) for x in A]
    require(len(basis(pool))==664 and all(not delta(x,8) for x in pool),"period eight")
    best=640 if s=="X" else 480
    found={}
    for j,dim in ((4,8),(2,28),(1,24)):
        piv,pool=split(pool,lambda x:delta(x,j))
        require(len(piv)==dim,"difference image")
        if j==4:
            codes={v for v in expand(0,[v for v,x in piv.values()]) if v.bit_count()<=2*best}
        else:
            codes=small(piv,0,2*best,330)
        codes.remove(0)
        number=0 if j==4 else 16 if j==2 else 0 if s=="X" else 8
        require(len(codes)==number,"small differences")
        for w in codes:
            require(w.bit_count()==(1120 if s=="X" else 960),"small difference weight")
            x=lift(piv,w)
            chosen=recover_X(w,x,pool) if s=="X" else recover_Z(w,x,pool,j)
            for v in chosen:
                require(v.bit_count()==best and delta(v,j)==w,"wrong minimum")
                result=0
                a=v
                while a:
                    i=(a&-a).bit_length()-1
                    layer,b=divmod(i,720)
                    k,r=divmod(b,120)
                    result^=words[k,120*layer+r]
                    a&=a-1
                require(result!=0,"physical zero")
                found[v]=result
    require(len(pool)==604,"stripe kernel")
    require(len(found)==(32 if s=="X" else 96),"wrong multiplicity")
    outputs=Counter(found.values())
    distribution=Counter((w.bit_count(),m) for w,m in outputs.items())
    expected={(5760,1):32} if s=="X" else {(2880,8):8,(5200,1):32}
    require(distribution==expected,"stabilizer distribution")
    print(s,"nonzero stabilizer minimum",best,"count",len(found),
          "distinct outputs",len(outputs),flush=True)
    return set(found)
