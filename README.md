# One-hop Delaunay routing with two distance benchmarks

**MercuryOM · v0.7-preprint · Research preprint material, not peer reviewed**

We study deterministic one-hop routing under two benchmarks. The worst-case lower bounds exceed 1.97589 relative to direct distance and 1.64122 relative to graph distance. The finite-list optima are distinct from the general bounds. The upper bound is below 2.099 under the stated model. [Download verification.zip](https://github.com/MercuryOM/delaunay-local-routing/releases/download/v0.7-preprint/verification.zip) and retain its filename.

- H · [English paper](preprints/v0.7-preprint/routing.pdf) · [Source and reproducibility files](preprints/v0.7-preprint/source.zip)
- [SHA-256 checksums](preprints/v0.7-preprint/SHA256SUMS.txt)

AI systems contributed to mathematical exploration, implementation, drafting and internal checks. All rights reserved for original work.

---

## Earlier materials and version history

### One-hop Delaunay routing with two distance benchmarks

**MercuryOM · Research candidate · Not peer reviewed**

For deterministic one-hop routing with the source visible, the proposed direct-distance ratio is strictly between 1.97589172737178214925 and 2.099. The graph-distance ratio is strictly between 1.63275625219291741072 and 2.099. The lower bounds allow history and the upper rule is stateless. The two finite lists do not determine either global optimum. Internal review supports these bounds; the rational comparison budget now uses the second-rightmost crossed face. Run python -B assemble.py inside review6 before replay.ps1. This reconstructs family.bin from seven parts and checks the original digest. See the included notes for full replay requirements.

[Proof notes and supporting materials](review6/) in Chinese. References to earlier internal experiments may point outside this snapshot. No priority claim. AI systems contributed substantially to discovery, proofs, code, drafting and checks. Original work © MercuryOM. All rights reserved.

---

## Earlier work

# One-hop routing on Euclidean Delaunay triangulations

MercuryOM · Computer-assisted research manuscript · December 2026

A router knows the coordinates of the source, destination, current site and its immediate neighbours at every hop. How much longer than the direct distance must a route be in the worst case?

$$
1.9574096008 < \rho_H \le \rho_0 \le \frac{296674625453031}{140737488355328} < 2.108.
$$

The infimum is over uniform deterministic rules that always deliver on finite planar point sets in general position (no three collinear, no four cocircular). Every traversal counts, including backtracking. The history model permits arbitrary memory. The stateless model carries no information across hops. Neither receives instance labels or the number of sites. The exact global values and whether they coincide remain open.

## Arguments and certificates

* [Lower bound](真实族下界.md). A family of 8,192 inputs shares the endpoints. Grouping indistinguishable histories limits even strategies that probe and return. The matching stateless table is optimal on this particular family only.
* [Upper bound](三层价格.md) and [interval verification](三层核验.md). Choose the rightmost incident triangle crossed by the query segment, then compare two possible exits using the cost of the first edge and a three-layer estimate of the remaining cost. The proof combines a geometric induction with outward bounds on a continuous domain.
* [Limits of the certificate method](弦状态对偶.md) concern a restricted proof system. They do not give a stronger routing lower bound.
* [Chinese manuscript index and reproduction guide](guide.zh.md) · [Previous English manuscript and checks](previous/README.md). The earlier version has weaker bounds. Its memory example concerns a fixed pair of graphs.

## Replay

Run from this directory with Python 3.10+ (assertions enabled) and GCC with OpenMP and signed 128-bit integer support. Allow several GB of memory. No network access is required. Run in a disposable copy as constants.py regenerates constants.inc.

~~~sh
python -B proof.py real12.json
python -B strict.py
python -B constants.py
g++ -std=c++20 -O3 -Wall -fopenmp fine.cpp -o recheck
./recheck bound.dat
~~~

On Windows run recheck.exe from the current directory. Compare [family log](real12.log), [strict decimal check](strict.log) and [upper log](fine.log). Expect 6,312,850 reconstructed faces and 10,395,795 terminal boxes in the respective computations. The optional floating-point demonstration is not used in the proof.

The main bounds have received internal mathematical and computational review. The proofs have not been formally verified or externally peer reviewed. AI tools contributed extensively to research, checking, programming and writing. See [sources and model history](previous/SOURCES.md). All rights reserved for original contributions.