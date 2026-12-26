# What history changes on finite lists

These results supplement the [main theorem](PROOF.md). The first compares two rules on two fixed queries. The second describes the global history optimum through finite adversarial trees under the unrestricted function model. Neither result is needed to combine the two numerical bounds.

## 1. A pair of nine-site instances

Use query $0\to1$ on each of the following two point sets. Only the last two heights change.

| Local index | Horizontal coordinate | Height in A | Height in B |
|---:|---:|---:|---:|
| 0 | -1869872 | 1 | 1 |
| 1 | 100000000 | 0 | 0 |
| 2 | 0 | 0 | 0 |
| 3 | 13941706 | 13760604 | 13760604 |
| 4 | 13941705 | -13760605 | -13760605 |
| 5 | -13347663 | 22565742 | 22565742 |
| 6 | -13347664 | -22565741 | -22565741 |
| 7 | -35279320 | 20533637 | -20533637 |
| 8 | 69802898 | -41869114 | 41869114 |

The source sees neighbors 2, 5, 6 and 7. The position of 7 reveals which instance is present. At vertex 2 both stars contain exactly the same coordinates, those of 0, 3, 4, 5 and 6. The two shortest routes even arrive there by the same edge. A single retained bit suffices to choose different exits. A stateless rule must choose the same exit whenever it reaches that observation.

**Claim.** For delivery on these two queries alone, the exact optima are the lengths of the indicated B paths divided by $|01|$, with the following strict enclosures.

| Class | Path in A | Path in B | Open interval for the ratio |
|---|---|---|---|
| History | 0, 2, 3, 1 | 0, 2, 4, 1 | $(1.066166887,1.066166888)$ |
| Stateless | 0, 2, 3, 1 | 0, 2, 3, 8, 1 | $(1.331265158,1.331265159)$ |

**Proof.** The [checker](nine.py) constructs all edges by intersecting half-lines on each perpendicular bisector. Write $J$ for rotation by $\pi/2$. A center $2c=P_i+P_j+\lambda J(P_j-P_i)$ on the bisector is at least as close to $P_i$ as to any $P_k$ precisely when for every other $k$,

$$
\lambda J(P_j-P_i)\cdot(P_k-P_i)\le(P_k-P_j)\cdot(P_k-P_i).
$$

All coefficients of $\lambda$ are nonzero and the seven cut values per pair are distinct, ruling out collinearity and cocircularity. A positive-length feasible interval, possibly unbounded, supplies a Voronoi edge and hence Delaunay adjacency. The calculations use rational arithmetic.

Positive edge lengths make a shortest route simple. An arriving stateless route must also be simple because repeating a nonterminal vertex would repeat the same action forever. The source distinguishes the two instances, so a history rule can implement any chosen pair of simple paths by remembering which to follow. A pair is realizable without state exactly when every shared observation used on both paths requests the same next coordinate. Necessity follows from determinism. For sufficiency take the union of the two compatible action tables.

Enumerating all permutations of subsets of the seven internal sites and retaining edge paths gives 217 paths per instance. Among 47,089 pairs, 24,489 are compatible. For each path enclose its length in units of $2^{-140}$ by summing floored scaled lengths for the lower endpoint and adding one unit per edge for the upper endpoint. Each pair's objective is the larger length. Discard any pair whose objective lower endpoint exceeds the smallest objective upper endpoint. The [log](logs/nine.log) records just one survivor in each class and verifies B is longer for both surviving pairs. Enclosing $|01|$ in the same units and cross-multiplying gives the displayed strict intervals.

The example disproves equality for *every finite list*. In contrast, the 2,048-query list in the main proof admits a common optimal table. Neither finite comparison decides whether $\rho_H=\rho_0$ globally.

## 2. Completing a finite observation history

We now return to arbitrary point sets. A reported star consists of a visited vertex and all of its neighbor coordinates. Require repeated reports to agree and traversed edges to be legal. Let $E$ be the set of vertices whose stars have been read and $K$ the union of the endpoints, visited vertices and all reported coordinates.

**Completion test.** A finite history can occur in a general-position instance if and only if $K$ is in general position and the Delaunay triangulation of $K$ gives every $p\in E$ exactly its reported neighbors.

Sufficiency uses $K$ itself. For necessity, in any witnessing instance the closed Voronoi cell of $p$ is

$$
V_p=\bigcap_{q\in N(p)}
\{z: 2z\cdot(q-p)\le |q|^2-|p|^2\}.
$$

Indeed the intersection over all other sites has interior and may be unbounded. Its irredundant boundary half-planes are exactly those supporting Voronoi edges, hence those of Delaunay neighbors. A relative interior point of such an edge gives the equal-distance empty circle. Distinct neighbors cannot supply the same bisector for fixed $p$. Keeping every reported neighbor while deleting unreported sites outside $K$ leaves each such cell unchanged, including unbounded edges. The two-site case gives a single half-plane.

Equivalently, in general position an extra site $z$ preserves old reports precisely when its half-plane contains every corresponding old cell, that is,

$$
\sup_{v\in V_p}2v\cdot(z-p)\le |z|^2-|p|^2\quad(p\in E).
$$

Each redundant inequality can be added simultaneously. For unbounded cells this test includes unbounded directions, even when there are no vertices. New reports still have to match the enlarged instance. Sibling continuations may use different completions. Along a single chain the final $K$ realizes all earlier reports.

## 3. A limiting characterization for arbitrary history functions

Normalize $s=(0,0)$ and $t=(1,0)$. Restriction to these endpoints can only make the problem easier. Conversely any rule on normalized coordinates can be applied after a common orientation-preserving similarity and its choice mapped back, preserving the ratio. This works even for rules using absolute positions.

Let $\mathcal S$ contain the consistent reports and known coordinates just before first reading a vertex $p$. Initially $E$ is empty, $K=\{s,t\}$ and $p=s$. At $t$ stop. Else let $\mathcal A(\mathcal S,p)$ be the possible extensions $\mathcal S'$ by one complete finite star at $p$ passing the completion test. At least one exists by using $K$. Now $E'=E\cup\{p\}$. Let $B(\mathcal S',p)$ consist of the sites $q\in K'\setminus E'$ reachable from $p$ by known edges with all internal vertices in $E'$. Write $d_{\mathcal S'}(p,q)$ for the shortest length among such routes. These costs use only reported stars. The set of exits is finite and nonempty by taking the first exit along a path to $t$ in the connected triangulation of $K'$.

Set $W_0(\mathcal S,p)=|pt|$, $W_j(\mathcal S,t)=0$ and elsewhere

$$
W_{j+1}(\mathcal S,p)=
\sup_{\mathcal S'\in\mathcal A(\mathcal S,p)}
\min_{q\in B(\mathcal S',p)}
\big[d_{\mathcal S'}(p,q)+W_j(\mathcal S',q)\big].
$$

**Finite witnesses.** For $c<W_j(\mathcal S,p)$ there is one finite adversarial tree covering every deterministic continuation and every compatible past. At depth zero or the destination use the straight distance. Otherwise choose an extension whose minimum strictly exceeds $c$. Until the rule leaves $E'$ it acquires no further information. A rule that never leaves fails on any descendant completion. For each possible first exit $q$, attach a subtree with threshold $c-d_{\mathcal S'}(p,q)$ and one less level. Any actual walk to that first exit costs at least the subtracted amount. Each subtree works for every compatible past, including different numbers of returns before exiting. Thus the choice of tree does not depend on the rule. Branching is finite after the extension is chosen. Taking the minimal completion at each leaf gives finitely many real inputs realizing the guarantee. No supremum has to be attained.

**Passing to the limit.** The triangle inequality gives $W_1\ge W_0$, and the recurrence preserves order. Put $W=\sup_j W_j$. The two suprema commute. For each extension the minimum is over a finite set and commutes with this increasing limit, since any number below all the limits is eventually exceeded at a common index. Thus $W$ satisfies the same recurrence with $W$ on both sides. Its initial value is finite by the universal upper bound and the finite witnesses.

After observing $\mathcal S'$, choose a minimizing $q$ for the recurrence with $W$ and remember a shortest known route to it. Ties can be resolved by coordinate order. Paid length plus $W$ at successive exits cannot increase. Each stage observes a new vertex before proceeding, so on a finite graph the rule reaches $t$. With $\mathcal S_0$ the initial data,

$$
\rho_H=W(\mathcal S_0,s)=\sup_j W_j(\mathcal S_0,s)
$$

in the arbitrary-function model.

**Rational witnesses.** For any strict lower threshold, take a finite tree as above. Treat each shared coordinate as a single variable across the tree and keep the normalized endpoints fixed. A sufficiently small simultaneous rational perturbation preserves distinctness, all strict orientation and circle signs in every leaf, and all finitely many strict path margins. Known shortest lengths are minima of finitely many continuous simple-path lengths while the edges remain fixed. The reports therefore remain consistent, and every possible first exit still has a child even if the rule changes its choices. This gives rational finite witnesses for every strict lower bound.

The limit supplies no convergence rate or uniform algorithm for computing $W$. For a restriction to computable rules the finite lower witnesses remain valid, while the reverse construction would need a computability argument. Stateless rules couple the same observation across different pasts, a constraint this recurrence omits.

