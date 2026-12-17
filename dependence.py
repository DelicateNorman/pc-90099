"""All shortest dependencies in the four-block family; arithmetic over GF(2)."""
from data import require, basis

# Label (k,t) by 1920*k+t and a stripe (k,t mod 120) by 120*k+t mod 120.
def relations(rows,words):
    B={}
    def insert(x,v):
        while x:
            j=x.bit_length()
            if j not in B:
                B[j]=x,v
                return 0
            y,u=B[j]
            x^=y; v^=u
        return v
    for w in rows:insert(w,0)
    require(len(B)==11518,"stabilizer rank")
    kernel=[]
    for i in range(11520):
        z=insert(words[divmod(i,1920)],1<<i)
        if z:kernel.append(z)
    require(len(B)==11518+10856 and len(kernel)==664,"logical rank")
    return kernel

def differences(A):
    # Compare adjacent entries along each 16-element stripe.
    mask=sum(((1<<120)-1)<<(k*1920) for k in range(6))
    D=basis(x^((x&~mask)>>120)^((x&mask)<<1800) for x in A)
    require(len(D)==60,"difference rank")
    # Interleave the six k blocks. The greedy packing below depends on
    # which columns come first. Map (k,120*j+r) to 720*j+120*k+r.
    def order(x):
        result=0
        for k in range(6):
            for j in range(16):
                part=(x>>(1920*k+120*j))&((1<<120)-1)
                result|=part<<(720*j+120*k)
        return result
    return [order(v) for v in D.values()]

def information_sets(D):
    left=(1<<11520)-1
    for _ in range(185):
        # Least-bit pivots in unused positions certify an invertible
        # submatrix on the pivot columns; discard those columns.
        piv={}
        for v in D:
            v&=left
            while v:
                j=(v&-v).bit_length()-1
                if j not in piv:
                    piv[j]=v
                    break
                v^=piv[j]
        require(len(piv)==60,"not a full information set")
        left^=sum(1<<j for j in piv)

def verify(rows,s,words):
    A=relations(rows,words)
    information_sets(differences(A))
    # Sixteen equal bits per stripe, remaining dimension 664-60=604.
    groups={}
    for i in range(720):
        k,t=divmod(i,120)
        x=0
        for j in range(16):x^=words[k,t+120*j]
        require(x!=0,"zero stripe")
        groups.setdefault(x,[]).append(i)
    require(len(basis(groups))==116,"physical stripe rank")
    # Every dependency with zero differences is therefore physically zero.
    require(max(map(len,groups.values()))==2,"triple collision")
    pairs=sorted(tuple(q) for q in groups.values() if len(q)==2)
    if s=="X":
        expected=[(240+(64+15*j)%120,360+15*j) for j in range(8)]
        expected+=[(612+15*j,672+15*j) for j in range(4)]
    else:
        expected=[((59+15*j)%120,603+15*j) for j in range(8)]
        expected+=[(364+15*j,424+15*j) for j in range(4)]
    require(len(groups)==708 and pairs==sorted(expected),"shortest relations")
    print(s,"logical dimension 10856; difference rank 60; 185 disjoint information sets;",
          "minimum dependence 32 with exactly 12 pairs of stripes",flush=True)
    import nonzero
    nonzero.verify(s,A,words)
