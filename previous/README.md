# One-hop routing on Euclidean Delaunay triangulations

**MercuryOM** · Computer-assisted research draft · No external peer review

How long a walk must a deterministic local router make when it can read the source again at every hop? For finite general-position point sets in the plane, the bounds proved here are

$$
\boxed{1.95010143969 < \rho_H \le \rho_0 < 2.116}.
$$

The router sees **source, destination, current point and all direct neighbors as coordinates at every hop**. It traverses one edge at a time and pays for every traversal. The ratio is total Euclidean length divided by straight-line source-to-destination distance. Each global value is the infimum over uniform rules of their worst ratio over all inputs and ordered queries. Delivery is required. History rules ($\rho_H$) can retain arbitrary past information. Stateless rules ($\rho_0$) have no cross-hop state. Both classes still see the source.

| Scope | Result | Key evidence |
|---|---|---|
| All inputs | Every history rule faces a ratio at least $R_{10}>1.95010143969$. | Complete coordinate stars on [2,048 instances](polished.json) and a [common-history calculation](logs/lower.log) |
| All inputs | One stateless rule achieves at most $1163283302187/549755813888<2.116$. | A geometric argument and a [full interval cover](logs/upper.log) for [two price tables](knotcoeff.txt) |
| Those 2,048 fixed queries only | Both optima equal the same explicit radical ratio $R_{10}$. | A common action table and all 450 first deviations |
| A separate pair of nine-site queries | One bit of memory suffices to achieve about 1.06617, while the best stateless ratio is about 1.33127. | [All pairs of simple paths](logs/nine.log) |

**Open questions.** The exact global values and whether history strictly improves the global optimum remain unresolved. No optimality claim is made for the universal rule. A definition that withholds the source after departure changes the problem.

## Reading and checking

1. Read the [proof](PROOF.md) for the model, finite obstruction, routing rule and geometric analysis.
2. Follow the [continuous estimates](INTERVALS.md) for the two scalar bounds used by the geometry.
3. See [finite lists and history trees](FINITE.md) for the nine-site example and the arbitrary-function limit theorem.
4. Use [offline reproduction](REPRODUCE.md) and the [SHA-256 manifest](SHA256SUMS) to inspect or replay the evidence.
5. See [sources and research status](SOURCES.md) for antecedents, AI involvement and the scope of internal checks.

The checks use integer geometry, rational estimates and directed interval arithmetic. The written reductions still require mathematical review. No formal proof assistant certification or priority claim is made.

