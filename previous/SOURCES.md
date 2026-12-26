# Sources and research status

**Proposed attribution** — MercuryOM.

This research draft presents the third iteration of the routing study. The argument, data and checks were developed with substantial AI assistance, including construction and optimization of instances, design of price functions, mathematical derivations, code, internal critique, numerical verification, English drafting and preparation of this package. An additional internal review used separate implementations for several checks. These activities do not constitute external peer review or proof-assistant verification. Errors may remain. No claim of priority or exhaustive literature coverage is made.

## Mathematical antecedents

* [Bonichon et al., ESA 2018, article 22](https://doi.org/10.4230/LIPIcs.ESA.2018.22) provides context for the one-hop coordinate model. The rightmost intersected face and comparison of a traversed chord plus remaining arc already have antecedents in this work, including BestChord in Section 5. Here each remaining price can also depend on the opposite endpoint. The proof tracks the order on both circles when a decision skips faces.
* [Bose and Morin, author manuscript on online routing in triangulations](https://cglab.ca/~morin/publications/online/triangs-siamjc.pdf) illustrates a different usage of memorylessness in which the source need not be supplied at subsequent hops. Our rule uses the source to recover the directed query axis at every decision.
* [The Delaunay routing preprint, arXiv:1501.01783](https://arxiv.org/abs/1501.01783) gives background on deterministic local lower bounds and the distinction between routing ratio and competitive ratio. The denominator here is always direct distance.

These references identify context recorded during the internal study. This packaging pass used the local research and review records, with no fresh literature search. The papers are external reading only. Their contents are unnecessary for replay and no copies are bundled.

## Origin of the evidence

* [polished.json](polished.json) is the fixed integer output of a branching construction followed by numerical search and geometric adjustments. A path that looks difficult in an idealized tree can admit shortcuts or earlier disclosure in a triangulation. The [lower proof](PROOF.md) uses all actual reconstructed edges and complete stars. No idealized search value is assumed.
* [proof.py](proof.py) derives from the study's integer triangulation and candidate-set solver. This edition fixes the input and modulus to the main family, checks dictionary coverage and expected certificate counts, and adds the internal review's strict dyadic comparison of numerator and denominator.
* [knotcoeff.txt](knotcoeff.txt) gives the two optimized integer control tables. The search involved numerical sampling and optimization. The proof depends only on these exact entries and the exhaustive bounds from [small.py](small.py) and [gate.cpp](gate.cpp), preserved from the third iteration.
* [nine.py](nine.py) is the internal review's separate bisector and path-pair checker for the nine-site construction. All its input coordinates are included.
* The four linked logs in the [replay guide](REPRODUCE.md) were regenerated from isolated copies for this edition. Earlier internal checks also used a lifted-face emptiness test, a separately implemented finite game and a different interval subdivision. Those additional runs are background only. The proof here can be checked with the packaged programs alone.

The global theorem uses only the main integer point family and the stated original rational upper target. Additional experimental targets, search histories and numerical routing demonstrations are outside this package.

