# PC-90099 · The 46,080-site Kasai code

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90099) · [proposal #1178](https://github.com/OpenRSI-Foundation/physics-commons/issues/1178) · [proof](proof.pdf) · [Markdown](proof.md)

This is a **partial result** for the unrestricted distance of the code with seed `17622378158439083`. The proved interval is **30 to 44 in both sectors**. The exact minimum for periodic physical representatives, as defined in the proof, is **44**. An unrestricted minimizer need not be periodic.

The periodic list has 11,520 minimum representatives per sector. A four-block minor formula generates them. In each sector the logical classes they represent span 10,856 dimensions. There is no mixed periodic minimum. In either list any 31 classes are independent, and precisely twelve subsets of size 32 are dependent. All twelve give physical zero. The smallest subsets giving **nonzero stabilizers** have 640 words for X (32 subsets) and 480 for Z (96 subsets). The proof also counts all logical classes with some periodic representative. We give full zero-based physical [X](Xw44.txt) and [Z](Zw44.txt) examples.

## Verification

Use Linux, Python 3.10+ with lzma in the standard library and, except for the first two modes, a C++20 compiler named `g++` with OpenMP. We used Python 3.12 and GCC 13.3. Allow several GB of RAM and at least 10 GB of free disk. Run from this directory. Use one command at a time since they share `run/`.

```sh
python3 -B verify.py upper
python3 -B verify.py family
python3 -B verify.py test
OMP_NUM_THREADS=8 python3 -B verify.py all
```

The only external input is the [author's original file](https://kasai.ict.eng.isct.ac.jp/files/2601.08824_codes/H_P3840_J3_L12_dmax3_nc0-3_seed17622378158439083_best39_ub128_att56640.txt). It is fetched unless `run/seed.txt` exists. For offline use put the original bytes there. Every mode checks the SHA-256:
`232b7a652c8aeb65aa5adbd1ec477dacd36bfef51c938a5b96748c1345dd50b2`.

| Mode | Purpose |
|---|---|
| `upper` | Verify the exact seed, physical checks, geometry, ranks, symmetry and both explicit witnesses. Also reject faulty inputs and recognize a stabilizer. |
| `family` | In addition, generate every minor word, test the commuting-column hypothesis and verify the physical family and its ranks, and prove the minimum relation sizes and multiplicities for zero and nonzero physical sums without running either distance search. |
| `quick` | Reconstruct all ledgers, verify both independent polygon covers and the singleton covers and the periodic image dimensions, and require exact equality between the half-period closure orbits and the minor family. |
| `test` | Also check all decisions in the two smaller reductions, test a damaged closure and reject two faulty hint producers. |
| `full` | Repeat all direct searches from scratch and verify the entire ledgers against the supplied results, in addition to `quick`. |
| `audit` | In addition to `test`, replay all decisions at the two larger moduli with their own selected sets, degrees, pivot and cut checks. |
| `all` | Both complete traversals and all controls. |


Use `audit` or `all` for a complete lower-bound and classification check. A partial replay, a list of hashes or a timed-out run cannot certify an exclusion. The two sectors normally run in sequence. Set `BOTH_SECTORS=1` to process them concurrently with `OMP_NUM_THREADS` threads per sector. Full verification may take hours with a limited thread count.

## Certificate layout

- [data.py](data.py) reconstructs the matrices and internal site action at each modulus p. In any search input, opposite checks come first, same-type stabilizers second. Let b = p/16; internal site `12*b*k+12*r+j` is external coordinate `p*j+T^k(r)` where `T(u)=((14*b+1)*u+9*b) mod p`. The witness files use physical coordinates at p = 3840.
- [family.py](family.py) uses opposite-check permutation tables at p = 1920 to form the six-term minors, then tests their doubles against the full code. Its rank computation uses highest-bit binary pivots. [dependence.py](dependence.py) uses opposite pivots, stripes of length 16 and 185 disjoint information sets in a difference space to enumerate every shortest relation. [nonzero.py](nonzero.py) treats nonzero stabilizer sums by three more difference tests and affine restrictions. [periods.py](periods.py) checks the ranks for the dimension argument, including the common reduction at modulus 128.
- [census28.cpp](census28.cpp), [join.cpp](join.cpp), [match28.cpp](match28.cpp) and [audit28.inc](audit28.inc) handle p = 3840. [period.cpp](period.cpp) and [repeat.inc](repeat.inc) handle p = 1920 as well as 1280 and 768. [halfjoin.cpp](halfjoin.cpp) and [halfmatch.cpp](halfmatch.cpp) include the triangle roots at 1920. Moduli 1280 and 768 use every singleton root modulo their affine actions. The graph at 768 has Tanner squares.
- [ledger.py](ledger.py) regenerates deterministic root sequences and their indices. The four compressed files retain all job statistics (visits, nonclosing leaves and closures), group totals and actual hit records. The complete expanded streams must match the original digests and the root sets enumerated by independent path joins. Singleton logs are stored directly.
- [graft28.py](graft28.py) and [instrument.py](instrument.py) expose hints to the separate traversals. The checked traversals compare the exact hit lists at every root to the direct runs. The auditX28 and auditZ28 reports give the full physical replay totals. The replay files indexed by sector and modulus give those for each reduction.
- [Work log](log.md) and [redacted research trajectory](trace/actions.jsonl) include preliminary runs, alternative trials, controls and the final verification.

## Credit and license

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions of supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) performed source searches, derivation, implementation, computation, testing and drafting. See the proof for prior work. Our text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Linked third-party sources remain under their own terms.
