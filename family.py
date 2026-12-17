"""The periodic minimum family from three-by-three minors.
Use incidence tables (site to row) built from the problem's row lists."""
from data import *
from itertools import permutations
Q=P//2

def logical(a,H,s):
    t="Z" if s=="X" else "X"
    require(len(a)==len(set(a))==44 and min(a)>=0 and max(a)<N,"support")
    v=bits(a)
    require(all((r&v).bit_count()%2==0 for r in H[t]),"syndrome")
    require(rank(H[s]+[v])==11519,"stabilizer")

def upper(H):
    for s,t in ("XZ","ZX"):
        a=tuple(map(int,(root/(s+"w44.txt")).read_text().split()))
        logical(a,H,s)
        require(Counter((bits(a)&r).bit_count() for r in H[t])=={0:11454,2:66},"intersection")
        for bad in [a[1:],a[:-1]+a[:1],a[:-1]+(N,),a[:-1]+(a[-1]^1,)]:
            try:logical(bad,H,s)
            except ValueError:continue
            raise ValueError("invalid witness passed")
        require(not nonmember(basis(H[s]),H[s][0]),"stabilizer accepted")
        print(s,"weight 44; rank 11518 to 11519; negative controls passed",flush=True)

def minors(s):
    other="Z" if s=="X" else "X"
    f=[[[None]*Q for _ in range(12)] for _ in range(3)]
    for r,a in enumerate(matrices(Q)[other]):
        i,x=divmod(r,Q)
        for j,q in enumerate(a):f[i][j][q%Q]=x
    triples=list(permutations(range(3)))
    representatives={}
    for k in range(6):
        cols=[k,9,10,11] if s=="X" else [6+k,3,4,5]
        for j,l in combinations(cols,2):
            for row in f:
                for second in f:
                    a,b=row[j],second[l]
                    require(all(a[b[t]]==b[a[t]] for t in range(Q)),"commutation")

        for t in range(Q):
            word=set()
            for j in cols:
                rest=[v for v in cols if v!=j]
                for order in triples:
                    q=t
                    for i in (2,1,0):q=f[i][rest[order[i]]][q]
                    word.symmetric_difference_update([j*Q+q])
            require(len(word)==22,"minor weight")
            representatives[k,t]=tuple(sorted(word))
    require(len(set(representatives.values()))==11520,"minor union")
    return representatives

def lift(q):
    return tuple(sorted(t//Q*P+t%Q+b for t in q for b in (0,Q)))

def check_family(H,s,expected=None):
    t="Z" if s=="X" else "X"
    indexed=minors(s)
    red=set(indexed.values())
    if expected is not None:require(red==expected,"reduced closure list")
    words={lift(w) for w in red}
    require(tuple(map(int,(root/(s+"w44.txt")).read_text().split())) in words,"example")
    # All have period Q. Check orbit representatives against the full matrices.
    unseen=set(words)
    A=basis(H[s])
    reps=0
    while unseen:
        w=unseen.pop()
        v=bits(w)
        require(all((r&v).bit_count()%2==0 for r in H[t]),"syndrome")
        require(nonmember(A,v),"logical")
        require(rank(r&v for r in H[s])==44,"mixed minimum")
        require(rank(r&v for r in H[t])==43,"restricted kernel")
        reps+=1
        a=w
        for k in range(7):
            a=tuple(sorted(translate(q,P) for q in a))
            unseen.remove(a)
        require(tuple(sorted(translate(q,P) for q in a))==w,"orbit length")
    require(reps==1440,"representative count")
    print(s,len(words),"physical words,",reps,"orbits",flush=True)
    from dependence import verify
    verify(H[s],s,{key:bits(lift(w)) for key,w in indexed.items()})

if __name__=="__main__":
    H,ph=prepare(P)
    upper(H)
    for s in "XZ":check_family(H,s)
