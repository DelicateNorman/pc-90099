"""Check the dimensions of logical images of periodic kernels, any weight."""
from collections import Counter
from data import matrices, bits, rank, require, P

def dimensions(prepared=False):
    sizes=(128,256,384,640,768,1280,1920,P)
    for p in sizes:
        if prepared and p>=768:continue
        M=matrices(p)
        for rows in M.values():
            require(len(rows)==3*p,"length")
            for i in range(3):
                part=rows[p*i:p*(i+1)]
                require(sorted(v for r in part for v in r)==list(range(12*p)),"partition")
            require(rank(map(bits,rows))==3*p-2,"period rank")
        inc=[[] for v in range(12*p)]
        for i,row in enumerate(M["Z"]):
            for q in row:inc[q].append(i)
        for row in M["X"]:
            require(all(c%2==0 for c in Counter(i for q in row for i in inc[q]).values()),"CSS")
    # For even r, first double p to 2p. The remaining factor is odd.
    # For each r the class space is the image of the kernel at p.
    image={}
    for p in sizes:
        r=P//p
        image[r]=9*p+2-(3*p-(2 if r%2 else 0))
    require(image=={1:23044,2:11522,3:7684,5:4612,6:3842,10:2306,15:1540,30:770},"dimensions")
    d=sum(image[i] for i in (2,3,5,30))-sum(image[i] for i in (6,10,15))
    require(d==16900,"periodic span")
    print("Per sector, dimensions by repetition count:",image,"span:",d,flush=True)
if __name__=="__main__":dimensions()
