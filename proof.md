# Distance bounds and the exact periodic minimum for the 46,080-qubit Kasai code

Xinglang Zhang and Zhiqing Cui

**Partial result for [Physics Commons PC-90099](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90099).**
On the fixed checks of [#1178](https://github.com/OpenRSI-Foundation/physics-commons/issues/1178),
with physical qubit weight and seed 17622378158439083, we obtain
$$30\le d_X\le44,\qquad 30\le d_Z\le44,\qquad 30\le d\le44.$$


These distances are even. We do **not** determine the unrestricted
minimum. The [author's catalogue](https://kasai.ict.eng.isct.ac.jp/kasai-code-catalog.html)
lists the one-sided bound $d\le128$ for this seed.

Call a Pauli *periodic* if the same nonzero translation of the lift
coordinate in all twelve blocks fixes its binary components. This is
a condition on a physical representative, not on its class modulo
stabilizers. Among periodic representatives the minimum is exactly
44 in both sectors. There are 11,520 minimum periodic pure X operators
and 11,520 minimum periodic pure Z operators up to phase, and no mixed
ones. Their classes span 10,856 dimensions in each sector. All the
listed representatives are given by an explicit minor formula. Any
improvement below 44 must use a nonperiodic representative.

Any 31 different entries of a sector's list are linearly independent
modulo stabilizers; precisely twelve 32-element subsets are dependent.
We identify all twelve. To obtain a nonzero stabilizer instead of
physical zero requires at least 640 words for X or 480 for Z, and
both bounds are sharp. We also count all logical classes admitting
a periodic representative, without restricting their weight.

## Fixed instance

Use [Kasai's parameter file](https://kasai.ict.eng.isct.ac.jp/files/2601.08824_codes/H_P3840_J3_L12_dmax3_nc0-3_seed17622378158439083_best39_ub128_att56640.txt)
with the digest pinned in **data.py**.
Write $P=3840$. Label qubits by $q=Pj+u$ with $0\le j<12$ and
$0\le u<P$. In the notation of the problem use lines 3 through
6 for $a,b,c,d$ and form the permutation tables
$f_r(t)=a_rt+b_r$ and $g_r(t)=c_rt+d_r$ modulo $P$.
In row $Pi+t$ ($0\le i<3$), the entries in blocks $j$ and $j+6$
for $0\le j<6$ are at
$$
 H_X:\quad f_{j-i}(t),\ g_{j-i}(t),\qquad
 H_Z:\quad g^{-1}_{i-j}(t),\ f^{-1}_{i-j}(t)
$$
with subscripts modulo six. The verifier inverts lists and checks
every permutation. For each fixed $i$, the $P$ rows partition the
sites. Thus each site meets three rows of each type and every
zero-syndrome support has even size. The binary ranks are both
11,518, and all cross intersections have even size, giving
$46080-2\cdot11518=23044$ encoded qubits.

## Physical upper bounds

The X support is

~~~~
0 240 630 1710 1920 2160 2550 3630 34762 34914 35346
36024 36366 36472 36682 36834 37266 37944 38286 38392 38722 39294
39516 39832 39936 40044 40642 41214 41436 41752 41856 41964 42546
42666 43102 43404 43824 44002 44466 44586 45022 45324 45744 45922
~~~~

The Z support is

~~~~
11520 11524 11526 11884 12186 12660 13440 13444 13446 13804 14106
14580 15546 15994 16170 16536 16800 17254 17466 17914 18090 18456
18720 19174 19320 19530 19806 20196 20344 20644 21240 21450 21726
22116 22264 22564 35158 35848 35878 36448 37078 37768 37798 38368
~~~~

Each has 44 distinct sites. Each meets 66 opposite rows twice and the
other 11,454 rows not at all. Adjoining the corresponding binary
indicator to its same-type matrix increases the rank from 11,518 to
11,519. This proves both upper bounds without any assumption about
the form of a shortest operator. The supports repeat after 1,920
sites within each block.

## Periodic reduction

For each divisor $p$ of $P$, use $H_X(p),H_Z(p)$ formed by the
same rules modulo $p$. All slopes are units modulo $P$, so affine
maps and their inverses commute with reduction. Write $L_p$ for
repetition in each block from $p$ to $P$. For either type $B$,
$$H_B(P)L_p v=L_p^{\rm rows}H_B(p)v,$$
where the right-hand repetition is on each of the three row blocks.
Moreover $L_p$ takes a row $(i,t)$ of $H_B(p)$ to the sum of the rows
$(i,t+kp)$ of $H_B(P)$, for $0\le k<P/p$. This follows because each
block is a permutation, carrying a full residue fiber bijectively onto
a full fiber. Thus if $L_p v$ is logical, $v$ must be logical in the
reduced code. For the reverse direction we test full representatives
explicitly.


If a nonzero translation fixes a word, the subgroup it generates
contains one of prime order $r\in\{2,3,5\}$ since $3840=2^{8}\cdot3\cdot5$.
That subgroup consists of the multiples of $p=P/r$. Hence the word is
$L_p v$ and has weight $r|v|$. A periodic logical of physical weight at
most 44 therefore requires a reduced logical in one of the following
ranges, using even weight in each reduced kernel.

| $p$ | Repetitions | Reduced cutoff | Rows per matrix | Rank |
|---:|---:|---:|---:|---:|
| 1,920 | 2 | 22 | 5,760 | 5,758 |
| 1,280 | 3 | 14 | 3,840 | 3,838 |
| 768 | 5 | 8 | 2,304 | 2,302 |

The reduced binary matrices are separately verified, including
partitions and cross orthogonality. Repetition does not give a lower
bound for arbitrary physical logicals. For those we run a separate
search at $p=P$ through 28.

## The periodic family from minors

At modulus $Q=1920$, choose a sector. For a column block $j$ let
$M_{ij}$ map a site index $u$ to the row coordinate of its unique
opposite check in row block $i$. Thus for X, use $g_{i-j}$ in the
first half and $f_{i-j}$ in the second; for Z, use $f^{-1}_{j-i}$
in the first half and $g^{-1}_{j-i}$ in the second, all subscripts
modulo six. Also write $M_{ij}$ for the permutation matrix taking
the unit vector $e_u$ to $e_{M_{ij}(u)}$.

For $k=0,\ldots,5$ take one of the following four-element sets:
$$
J_X(k)=\{k,9,10,11\},\qquad J_Z(k)=\{6+k,3,4,5\}.
$$

Inside the chosen set, entries from **different columns** commute:
$M_{ij}M_{h\ell}=M_{h\ell}M_{ij}$ whenever $j\ne\ell$.
The fixed columns use only $f_1,f_2,f_3,f_4,f_5$ for X or
their inverses for Z. These five commute with one another and
with each $g_r$ modulo $Q$. For affine maps $(a,b)$ and $(c,d)$
the commutation criterion is $(a-1)d=(c-1)b\bmod Q$.
The verifier checks every required equality on permutation tables.
No two entries from the same column need commute.

For every $t\in\mathbb Z_Q$ define the binary vector $v$ by zero
outside $J$ and by the following rule in block $j\in J$:
$$
 v_j=\sum_{(a,b,c)\,\text{ordering of }J\setminus\{j\}}
 M_{0a}M_{1b}M_{2c}e_t .
$$
This adapts the permanent construction of Smarandache and Vontobel,
Lemma 6, to this commuting-column situation. In the syndrome row
block $i$, each summand has the further left factor $M_{ij}$.
Pair terms by swapping $j$ with the column assigned to row $i$
in the ordering. The two products agree by different-column
commutation, and the swap has no fixed term. Thus the syndrome
vanishes in characteristic two.

The verifier evaluates these six-term sums for all $6Q=11520$
choices in each sector. They give distinct words of weight 22.
Their doubled versions all pass the full logical tests, using
the affine action below. The proof that no additional periodic
minimizers exist requires the searches; the formula alone does
not imply exhaustiveness.

## Coordinates for four searches in each sector

For $p=3840,1920,1280,768$, let $d_0=p/16$ and $b_0=12d_0$.
At that modulus the permutation
$$
 T_p(j,u)=(j,(14d_0+1)u+9d_0\bmod p)
$$
preserves both row sets. The program verifies the row action, as
well as the following bijection: internal site $b_0k+12r+j$
means $T_p^k(j,r)$, with $0\le r<d_0$ and $0\le k<16$.
In these coordinates $T_p$ adds $b_0$ modulo $12p$.
Below, $T$ means the action for the particular search.
This is distinct from the common translations used to define
periodicity, which need not preserve the code. Nor do we need a
symmetry at one modulus to coincide with the reduction of a
symmetry at another. The physical action has order 16, but acts
on the doubled minor words in orbits of size eight, whereas the
action at 1,920 gives orbits of size 16 on reduced words.

## Exhaustive roots

In a sector, call opposite rows checks and same-type rows stabilizers.
A minimum logical support $S$ has no nonempty proper zero-syndrome
subset. Such a subset would itself be a smaller logical or else
could be removed as a stabilizer. No stabilizer row meets $S$ in more
than six sites: adding that row would reduce the weight. We allow all
ties. In particular the search covers every minimum within its bound.

For $p=1280,768$ use **all singleton roots** up to the simultaneous
shift. This needs no assumption about short cycles. For $p=3840,1920$
the Tanner graph (vertices for checks and sites, edges for incidence)
has no squares, because no pair of sites shares two checks. At
$p=3840$ it has no hexagons either: in the site graph joining every
pair sharing a check, neighbors in a common check have no common
neighbor off that check. Both are direct tests in **data.py**.

For the two larger moduli pair up the selected sites on each check
arbitrarily. Since every site meets three checks and there are
no Tanner squares, the resulting graph on $S$ is simple and cubic.
For $p=3840$ a girth of at least eight would require
$2(1+2+4+8)=30$ sites in the two depth-three trees about an edge.
A repeated vertex would give a cycle of length at most seven.
This exceeds the search limit of 28 sites.

For $p=1920$, a girth of at least seven requires at least
$1+3+6+12=22$ distinct vertices about any vertex. The following
argument, also used for PC-90080, rules out equality at our cutoff.
**Ruling out equality.** Suppose the graph has 22 vertices and girth
at least seven. Let $A$ denote its adjacency matrix over the rationals
and $J$ the all-ones matrix. From each vertex, the nonbacktracking
walks of lengths 0 through 3 visit every vertex exactly once in total.
Their counting matrices give
$$
 J=I+A+(A^2-3I)+(A^3-5A)=A^3+A^2-4A-2I.
$$
For length three, the walks with an immediate reversal in the first
two or the last two steps contribute $3A+3A$, with $A$ counted twice.
On the invariant 21-dimensional sum-zero subspace the polynomial
$f(x)=x^3+x^2-4x-2$ therefore annihilates $A$. It has no rational
root (test $\pm1,\pm2$), hence is irreducible. Every irreducible factor
of the characteristic polynomial of that restriction divides $f$.
The restriction thus has characteristic polynomial $f^7$ and trace
$-7$. Adding the eigenvalue 3 on the constants would give trace
$-4$ for $A$, contradicting its zero diagonal.

A cycle in the cubic graph yields a nonbacktracking closed walk
in the Tanner graph by inserting checks, because the three pairs
at a vertex use different checks. Even if a check recurs, there
is a simple cycle no longer than the walk. Take a shortest Tanner
cycle in the support. Its number $g$ of sites lies in $4,\ldots,7$
in the physical search or $3,\ldots,6$ at modulus 1,920.
No nonconsecutive sites of it can share a check, as that would
shorten the cycle. For a three-site cycle we need a triangle with
three distinct intervening checks.

The enumerator grows chordless site paths and closes at the first
possible return. At a step it may skip paths whose distance back
to the start exceeds the number of steps left, using distance
in the whole site graph. It never takes two consecutive edges
from the same check. For a triangle, the absence of Tanner squares
then implies that the closing check is different as well.
Start at a site of least residue modulo $b_0$, shifting it into
$[0,b_0)$. Keep the lexicographically least sequence over all tied
starting points and both directions.

An independent comparison uses induced paths of lengths
$\lfloor g/2\rfloor$ and $\lceil g/2\rceil$ meeting at both ends
with disjoint interiors and no cross chord for $g\ge4$.
For triangles it checks adjacency between neighbors at the first
site coming from two different checks. Try all $b_0$ starting
positions. Normalize each unordered set of sites by sorting and
taking its least translate. The minimizing translate must have
a site below $b_0$; otherwise subtracting $b_0$ improves it. The
comparison checks all roots in the logs, verifies edges and
nonedges, and requires exact set equality without duplicates.

## Admissible sites and cuts

At any node the selected set is $A$, a superset of the root. For
cutoff $W$ the budget for further sites is $b=W-|A|$. The remaining part of a
target must avoid the selected and previously forbidden sites.
It must also respect the stabilizer limits above. If the root is
a shortest cycle, the target cannot introduce a cycle with fewer
than $g$ sites. This can be
tested before adding a site $v$: two different incident checks of
$v$ must not already be connected through at most $g-2$ selected
sites. In the shared-check graph this is a distance of at most
$g-3$ between the old neighbors. The search uses bit neighborhoods;
the replay uses a walk through actual check lists. Both apply this
test only for $g\ge5$. For singleton roots and smaller cycles the
program may therefore retain unnecessary branches, which is harmless.

**When can we forbid a third hit on a check?** If three selected
sites occur on a check, a completion needs at least four there by
parity. For $g\ge6$, the completed Tanner graph has no cycle through
length ten, so the ball of radius five around this check has distinct
sites at each of its three site layers, at least $4,8,16$ respectively.
Each site has two further checks and each such check needs another
site. Thus at least 28 sites are needed, which excludes this event
at modulus 1,920 and cutoff 22.

This argument alone does **not** exclude equality at cutoff 28.
On the physical graph we forbid the third hit only for $g=7$.
In that case there is no cycle of length at most twelve. The
16 third-layer sites lead to at least 32 distinct outward checks
at distance six. None of these can meet another of the sites at
distance at most five: two paths to the check would make a cycle
of length at most twelve. Each needs another site, so even allowing
three such checks per new site we would need at least
$28+\lceil32/3\rceil=39$ sites.

A check is **odd** when it meets $A$ oddly. Write $U$ for the still
admissible sites at the node. Every completion must hit each odd
check with at least one member of $U$. If the number of odd checks
exceeds $3b$, three incidences per site cannot suffice. If there
are no odd checks, the search records the entire support and stops this
branch because no minimum contains a proper nonempty zero-syndrome subset.

More generally let $L$ be any list of check rows whose binary sum
$D_L$ has odd overlap with $A$. Its **cut** is $D_L\cap U$,
identifying the sum with its support. Any completion must meet
this cut oddly. Consequently $h$ mutually disjoint cuts cost at
least $h$ further sites. This remains true for lists with repeated
rows and even when some cuts are empty, in which case completion
is impossible.

**Making cuts.** First pack disjoint single odd checks, recording
a reserved set of sites that contains the cuts. To find an extra cut
start with an odd row. For every reserved site in this row attach
another incident row which is even. This cancels that site in the
binary sum. In the child deal in the same way with every reserved
site except its incoming site. Thus any successful finite tree
has odd parity on $A$ and cancels every reserved site: occurrences
on reserved sites are paired along tree edges. The argument counts
occurrences, so repetitions do not invalidate it. After success,
reserve the union of the admissible sites of all the rows used, a
possibly larger set than the cut itself. Depth and scratch limits,
or failure to find a suitable row, merely abandon an attempted cut.
They do not reject the branch. All searches use depth at most four.

**Branch and omit.** If the bound has not already ruled out a
completion, choose an odd row $r$. An empty admissible neighborhood
rules out completion. Otherwise for each admissible candidate $v$ on
$r$, suppose it is selected. At most one packed cut is hit. Let
$\delta$ be 1 if $v$ lies in the reserved set, 0 otherwise.
At least $h-\delta$ cuts remain odd. Each previously even row
through $v$ becomes odd. If its other admissible sites avoid the
reserved set it supplies another disjoint cut. In the polygon
searches all such extra rows meet pairwise only at $v$ because
there are no Tanner squares. In the singleton searches we charge
at most one extra row, even if several qualify, so we do not rely
on such an intersection property. For $e$ extra rows charged, omit
$v$ only if
$$h-\delta+e>b-1.$$
The strict inequality is important.

Try the retained candidates in order. In child $i$ add candidate
$i$ and forbid the preceding candidates for the rest of that branch.
Any target extending this node includes a first retained candidate
of $r$; the corresponding child retains it as a possible target.
Induction on the remaining budget, starting at the normalized
shortest polygon or singleton, proves completeness. Whenever the sector minimum is at most $W$, every such minimizer is retained up to a power of $T$.

## Computation and checks

The proof uses the four cutoffs $(p,W)=(3840,28),(1920,22),$
$(1280,14),(768,8)$. Every input starts with the opposite matrix followed
by the stabilizer matrix. See **verify.py** for build commands,
argument 4 for cut depth, compressed job records, and exact replay.
A hit is a zero-syndrome closure, which may recur at different roots.

**Physical instance, through 28.**

| $g$ | X roots | Z roots | X visits | Z visits | X hits | Z hits |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 9,938 | 9,938 | 1,038,893,877 | 1,060,445,942 | 0 | 0 |
| 5 | 32,816 | 32,938 | 185,069,188 | 197,697,384 | 0 | 0 |
| 6 | 774,664 | 790,722 | 337,490,007 | 354,017,479 | 0 | 0 |
| 7 | 11,789,132 | 11,857,096 | 350,957,293 | 365,622,209 | 0 | 0 |
| Total | 12,606,550 | 12,690,694 | 1,912,410,365 | 1,977,783,014 | 0 | 0 |

**Half period, through 22.**

| $g$ | X roots | Z roots | X visits | Z visits | X hits | Z hits |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 360 | 360 | 49,255,601 | 50,489,034 | 2,160 | 2,160 |
| 4 | 6,106 | 5,994 | 74,377,597 | 75,660,815 | 0 | 0 |
| 5 | 34,986 | 34,836 | 21,543,274 | 22,647,431 | 0 | 0 |
| 6 | 731,968 | 738,468 | 33,376,467 | 35,352,135 | 0 | 0 |
| Total | 773,420 | 779,658 | 178,552,939 | 184,149,415 | 2,160 | 2,160 |

**Singleton-root checks.** At modulus 1,280 there are 960 roots
per sector and the searches took 1,591,954 X and 1,530,530 Z visits.
At modulus 768 the 576 roots took 6,338 X and 5,864 Z visits.
All four runs ended without a closure.

**Full replay with checked hints.** We also ran a second traversal
(**audit28.inc**, **repeat.inc**). It uses the search code as a source of hints:
a proposed list of rows per cut, a pivot, and proposed children.
**graft28.py** and **instrument.py** expose the hints directly from the released program.
This shares the search heuristics but checks their conclusions.
The replay reads the physical rows independently. It keeps its own
selected sites, degrees, stabilizer counts, forbidden sites and
remaining budget. At zero syndrome it reconstructs the physical support from its own
selected sites and requires exact agreement with the hit list per root.
It visits all the roots.

For each proposed cut it tests odd parity and explicitly computes
the XOR membership bits for physical sites. An overlap is permitted
only for a site proved unavailable. A proposed omission at the pivot
must have its own justification: either the site is unavailable
or the replay proves the child inequality from the **actual** cut
bits. It drops just the cuts that contain the site and counts
additional disjoint rows independently. The replay needs no
assumption that the tree construction of a cut was implemented
correctly. It also requires every offered site to belong to the pivot
and not be forbidden or already selected.

At modulus 3,840 the checked traversal verified 37,911,330,913 cuts
and 268,523,561 omitted pivot entries in X, and 39,194,476,549 cuts
and 278,271,788 omissions in Z. It matched every per-root visit
count in the physical ledgers with zero closures.

At modulus 1,920 the replay checked 2,614,220,529 cuts and
41,773,477 omitted pivot entries in X, and 2,693,749,208 cuts
and 44,267,075 omissions in Z. All 2,160 closures per sector
matched the logs, including the root of each occurrence.

The compressed representations regenerate only deterministic
root fields. Byte comparisons of the reconstructed logs, exact
root checks and full branch replays serve different purposes;
neither matching log sizes nor a timeout proves an exclusion.

## Consequences and completeness of the periodic list

There is no full-code minimum in either sector through 28. Evenness
gives the lower bound of 30. At modulus 1,920 all 2,160 hits per
sector have weight 22. No smaller logical can exist, as every
minimum up to the cutoff would be retained. Any periodic logical
of physical weight at most 44 must be a double, since both other
reductions give no hits within their cutoffs. Its reduced word has
to be a minimum. On expanding the 1,920-modulus hits by all 16
powers of $T$ and deduplicating, we recover exactly the 11,520
minor words per sector, checked as an equality of sets. This
establishes completeness for periodic minimizers.

The doubles form 1,440 orbits of size eight per sector. For each
representative we check zero syndrome, non-membership in its
stabilizer span, and two ranks on its 44-site support $S$: the
same-type matrix restricted to $S$ has rank 44, and the opposite
matrix restricted to $S$ has rank 43. These properties persist on
the orbit. Thus every double in the list actually is a physical
logical. Adding the entire list to the same-type stabilizer matrix
increases its rank by 10,856 in each case. The two lists commute
across sectors because they are duplicated in both halves of
every block.

For a mixed Pauli modulo phase, weight is the size of the union
of the supports of its two components. An undetectable logical
must have at least one component nontrivial modulo stabilizers.
At a periodic minimum, that component already occupies all 44
sites and is in the corresponding list. The other component
must lie in the kernel of the first component's same-type matrix
on those sites. The rank 44 test forces it to vanish. This
proves the claim about periodic Paulis and makes no assumption
that an unrestricted minimizer shares that symmetry.

## Independence and all shortest relations in the formula family

Let $w_{k,t}$ denote the full double of a reduced minor and write
$[w_{k,t}]$ for its logical class. In either sector these 11,520
classes span 10,856 dimensions. Every set of 31 of them is
independent. Exactly twelve subsets of size 32 sum to the zero
class, and each of the twelve already sums to physical zero.
These statements are about the formula family and require no
search over other supports.

Fix the sector. By a dependency we mean a nonempty subset whose
binary sum is a stabilizer of that sector. Group the 11,520 indices
into 720 sets of size 16:
$$B_{k,r}=\{(k,r+120j):0\le j<16\},\quad
0\le k<6,\quad 0\le r<120.$$
Call these sets stripes; number them $120k+r$.
Here is the complete list of shortest dependencies, each specified
as the union of two stripes:

| Sector | First stripe | Second stripe | $j$ |
|:--:|:---|:---|:---:|
| X | $240+((64+15j)\bmod 120)$ | $360+15j$ | $0,\ldots,7$ |
| X | $612+15j$ | $672+15j$ | $0,\ldots,3$ |
| Z | $(59+15j)\bmod 120$ | $603+15j$ | $0,\ldots,7$ |
| Z | $364+15j$ | $424+15j$ | $0,\ldots,3$ |

To prove this classification, consider the binary relation space
$A$ of the classes, including the zero selector. By elimination
of the list against the physical stabilizers with coefficient
tracking, **dependence.py** verifies
$\dim A=11520-10856=664$. Let $D$ take cyclic differences on
each stripe:
$$(Dx)_{k,t}=x_{k,t}+x_{k,t+120\bmod 1920}.$$
The image $D(A)$ has dimension 60. We construct 185 pairwise
disjoint sets of 60 coordinates, each restricting this image
injectively. For this greedy construction we order the coordinates
$(k,120j+r)$ by $720j+120k+r$. At each step we take the leftmost
pivot columns of a basis
matrix of the image on all still unused positions. We verify
that the restricted rank is 60, then remove the pivot columns.

Consequently a nonzero $Dx$ has weight at least 185. But
$|Dx|\le2|x|$. Thus **any dependency of size at most 92**
has $Dx=0$ and is a union of whole stripes. The subspace of
stripe-constant elements of $A$ has dimension $664-60=604$.
The 720 physical XORs of the words of each stripe have binary
rank 116, so physical relations among the stripe XORs give
$720-116=604$ dimensions, exhausting that subspace. It follows
that a physical XOR equal to a nonzero stabilizer requires at
least 93 words.

Finally none of the 720 XORs is zero. Exactly 696 of the values
occur once and twelve occur twice, with the collisions precisely
as tabulated. This proves both the lower bound and the enumeration.
In particular all 11,520 classes in a sector are distinct.
The number 32 here counts logical words, not physical sites.

## The first dependencies giving a nonzero stabilizer

There is a sharp separation between physical and logical
dependencies. How many distinct entries of the list in one sector
are needed to sum to a **nonzero** stabilizer? The answer is 640
in X and 480 in Z. The complete minimum counts are:

| Sector | Selectors | Distinct outputs | Physical weight of output | Selectors per output |
|:---:|---:|---:|---:|---:|
| X | 32 | 32 | 5,760 | 1 |
| Z | 64 | 8 | 2,880 | 8 |
| Z | 32 | 32 | 5,200 | 1 |

Here a selector is a binary vector on the 11,520 list indices.
The output is the XOR of the selected physical words. The count
of selected words is not the weight of that output. For this result
we work inside the 664-dimensional relation space $A$ from above.

### Differences and a small-weight test

Within each stripe use positions $j=0,\ldots,15$ in order. Write
$\Delta_b x$ for the XOR with the shift by $b$ positions, so
$\Delta_1=D$. Let $K_b$ be its kernel on $A$. In particular $K_1$
is exactly the set of relations with physical sum zero, by the
rank argument above. Verification on a basis gives $K_8=A$.
The inclusions $K_1\subset K_2\subset K_4\subset K_8$ hold by
the periodicity conditions. Each relation outside $K_1$ occurs
in exactly one layer $K_{2b}\setminus K_b$ for $b=4,2,1$.
In that layer $w=\Delta_b x$ is nonzero, with
$|w|\le2|x|$. The verified data for **all** nonzero images at
most twice the claimed minima are:

| $b$ | Rank on $K_{2b}$ | $\dim K_b$ | X: weight $\le1280$ | Z: weight $\le960$ |
|---:|---:|---:|:---|:---|
| 4 | 8 | 656 | none | none |
| 2 | 28 | 628 | 16 of weight 1,120 | 16 of weight 960 |
| 1 | 24 | 604 | none | 8 of weight 960 |

To reproduce these finite tests, **nonzero.py** reduces the
images of a basis, tracking preimages. Dependent columns in the
map from basis coefficients supply a basis of the new kernel.
At rank eight it directly checks all 256 sums. At ranks 28 and
24 it instead verifies 330 disjoint information sets on the image.
For each set it reduces to a basis restricting to the identity
on it. A vector of weight at most $h$ must have at most
$\lfloor h/330\rfloor$ ones on some such set. It suffices to
test sums of at most that many systematic basis vectors for each
set, deduplicating. The largest order used is three. No statistical
assumption about the distribution of supports is needed.

### Fibers over these small images

For Z the table already forces at least 480 selected words.
At equality, $x$ and the shift by $b$ have disjoint supports,
or equivalently $x$ vanishes off the support of $w$. The
converse uses that $x\in K_{2b}$: the shift pairs the two
positions a distance $b$ apart within each period. For each $w$
the test solves this linear constraint in an arbitrary preimage
plus $K_b$. All 16 equations for images at $b=2$ are feasible
with one free bit each, and all eight at $b=1$ with three free
bits each. This gives $16\cdot2+8\cdot8=96$ distinct selectors.

For X it remains to consider $b=2$, so $x$ is a repetition of
a four-bit pattern in each stripe. In this pattern write $p,q$
for the two bits of $w$, i.e., the unequal-pair indicators on
positions $(0,2)$ and $(1,3)$ respectively. The cost in selected
words from the unequal pairs alone, summed over all stripes, is
$|w|/2=560$. Equal pairs need not vanish. On a stripe with
$p=q=0$, the pattern is $(a,b',a,b')$. If $a\ne b'$ this
stripe costs exactly eight additional words. For fixed $w$, let
$v$ have one bit per stripe: the XOR of the first two positions
of $x$ where $p=q=0$, and zero elsewhere. Thus
$$ |x|\ge560+8|v|. $$
To test $|x|\le640$ we need all $v$ of weight at most ten.
For each fixed $w$, the possible $v$ form an affine image of
a preimage plus $K_2$. Its direction has rank 23, leaving a
605-dimensional kernel. The verifier finds six disjoint information
sets on that direction. For each set it first translates the
affine offset to zero on the set by adding systematic rows.
It tests that offset and each one-row change: a word of weight
at most ten must have at most one bit on at least one of the six
sets. There is exactly one admissible $v$ for each $w$, and it
has weight ten.

Consequently equality at 640 requires all equal pairs to vanish
except in the ten stripes just charged. This is a linear restriction
on the remaining affine space. Every one of the 16 cases is
feasible with one free bit, giving 32 distinct selectors.
The verifier reconstructs all X and Z selectors, checks their
weights and differences, and forms their actual nonzero physical
sums to obtain the distribution above.

## Classes admitting any periodic representative

Here there is **no weight bound**. Write $U_r$ in either pure
sector for the subspace of logical classes admitting a representative
repeated $r$ times, from $p=P/r$. The classes with a periodic
representative form the **union** of $U_2,U_3,U_5$, since every
nontrivial subgroup contains a subgroup of prime order.

For each square-free $r$ dividing $P$, the two matrices at modulus
$p$ have ranks $3p-2$, as computed directly. We test the row
partitions and CSS commutation at each modulus as well.
Thus the dimension of either opposite kernel is $9p+2$.
In each pure sector the following are the dimensions of the images:

| Repetitions $r$ | $p$ | $\dim U_r$ |
|---:|---:|---:|
| 1 | 3,840 | 23,044 |
| 2 | 1,920 | 11,522 |
| 3 | 1,280 | 7,684 |
| 5 | 768 | 4,612 |
| 6 | 640 | 3,842 |
| 10 | 384 | 2,306 |
| 15 | 256 | 1,540 |
| 30 | 128 | 770 |

For an odd number $r$ of repeats, sum the coordinates in each
fiber over a site of the smaller code. This summation $D_r$ maps
the full kernel into the smaller kernel: syndromes on the smaller
code are sums of the full syndromes on the corresponding row
fibers. It maps each full stabilizer row onto its reduced row.
Moreover, $D_r L_p=I$ since $r$ is odd. Hence repetition injects
the logical quotient at modulus $p$ into the physical quotient.
This gives $\dim U_r=(9p+2)-(3p-2)=6p+4$.

For even $r$ in the table, first double from $p$ to $2p$, then
repeat an odd number of times. For the doubling stage let $A$
map same-type stabilizer coefficients to the row space at $2p$.
Its kernel $K$ consists of coefficients constant on each row block
with the three constants summing to zero. Indeed these dependencies
hold by the partitions and exhaust the nullity two. (The moduli
$2p$ used here also occur in the table.) All slopes are odd,
so the half-turn $F$ intertwines the row and site actions under $A$.
The vector $Ax$ is invariant iff $(1+F)x\in K$. On coefficients
$1+F$ has both kernel and image equal to the $3p$-dimensional fixed
space, consisting of vectors constant on the swapped pairs.
It contains $K$, so the preimage of $K$ has dimension $3p+2$.
Removing $K$ gives $3p$ invariant stabilizer dimensions. Thus
the doubling image, and hence $U_r$, has dimension $6p+2$.

It is essential to justify intersections **on the quotient**.
For $r=3,5$ the operators $E_r=L_{P/r}D_r$ project the quotient
onto $U_r$. On representatives they are sums of translations by
multiples of $P/r$. They therefore commute and preserve every
other repetition condition. If a class belongs to two or three
of $U_2,U_3,U_5$, choose a representative satisfying the doubling
condition if needed. Applying the relevant odd projections leaves
the class unchanged and yields a simultaneous representative.
The joint subgroup has order the product of the corresponding
primes, proving the pair and triple intersections are precisely
the listed $U_r$ for those products.

For the sum of these three spaces, ordinary inclusion-exclusion
of dimensions would not hold for arbitrary subspaces. Here
$$U_5\cap(U_2+U_3)=U_{10}+U_{15}$$
by applying $E_5$ to a chosen decomposition of a member of the
left side. Thus the dimension of the joint span is
$11522+7684+4612-3842-2306-1540+770=16900$ per sector.
The minor family spans a subspace of codimension 666 in $U_2$.

For Pauli classes modulo phase we require a common period for
both components. The set of such classes is the union of three
products of pure-sector spaces, one product per prime. Counting
the union, including zero, gives
$$2^{23044}+2^{15368}+2^{9224}
-2^{7684}-2^{4612}-2^{3080}+2^{1540}.$$
This counts classes admitting at least one periodic representative,
not the representatives themselves.

## Sources and method

- Qingyun Qian, [#1178](https://github.com/OpenRSI-Foundation/physics-commons/issues/1178).
  Kenta Kasai, [affine construction](https://arxiv.org/abs/2601.08824)
  and [upper bounds and restricted lifts](https://arxiv.org/abs/2604.15307),
  plus the catalogue and exact parameter file linked above.
- Roxana Smarandache and Pascal O. Vontobel,
  [Quasi-Cyclic LDPC Codes: Influence of Proto- and Tanner-Graph Structure on Minimum Hamming Distance Upper Bounds](https://arxiv.org/abs/0901.4129),
  Lemma 6. We give the cancellation proof for the particular
  different-column commutation condition used here.
- Hu and Zhang, [Agent Is All You Need](https://arxiv.org/abs/2612.06857),
  Supplement P2–P8, P15–P16, and [code10 research tools](https://github.com/hongyehu/AgentQED/tree/9b904f7cbbcc7733502c8e97a350c23fd4544800/memory/entries/0014_code10)
  for the polygon and parity-cut method on a different instance.
- Our [PC-90080 proof](https://github.com/OpenRSI-Foundation/physics-commons/issues/1901),
  [PC-90095 bounds](https://github.com/OpenRSI-Foundation/physics-commons/issues/1918),
  [PC-90096 calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/1934),
  [PC-90097 periodic argument](https://github.com/DelicateNorman/pc-90097/tree/1316900beac94514307d93868d9523d8cee995ab)
  and [PC-90098 calculation](https://github.com/DelicateNorman/pc-90098/tree/ab28aba93218be156043064d6af8fd489a73e560).
  We reuse and adapt parts of our proofs and verifiers. Here the affine
  action, parameters, shortest relations and classification of all
  periodic logical classes are for the specific seed in #1178.
