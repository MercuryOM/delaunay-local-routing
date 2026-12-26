# Deterministic one-hop routing on Euclidean Delaunay triangulations

**MercuryOM** · Research draft · [Overview](README.md) · [Reproduction](REPRODUCE.md)

## 1. Problem and results

Let $S$ be any finite set of at least two points in the Euclidean plane with no three collinear and no four cocircular. Use the entire straight-line Delaunay triangulation, including the hull edges. For two points use their single edge. Choose any ordered pair $s\ne t$ in $S$.

At **every hop**, including after leaving $s$, the input is

$$
(s,t,p,N_S(p)),\qquad N_S(p)=\{q:pq\text{ is a Delaunay edge}\}.
$$

Each entry is a coordinate or a set of coordinates. A deterministic rule chooses one neighbor, pays the Euclidean length of the traversed edge and stops on first reaching $t$. The initial state contains no advice about this input. No graph identifier, vertex count, extra labels, induced graph on the neighbors or free probes are supplied. Computations on the visible coordinates are unrestricted. An observation includes everything derivable from them.

A **history rule** may retain arbitrary observations, decisions and internal state. A **stateless rule** uses just the displayed input. Even an incoming edge or a hop counter would be extra state. Write $H$ and $0$ for these two classes. For either class define

$$
\rho_{\mathcal C}=\inf_{A\in\mathcal C}\ \sup_{S,s\ne t}
       \frac{L_A(S,s,t)}{|st|}.
$$

Here $L_A$ is total paid distance, with failure or nonarrival charged $+\infty$. The denominator is straight-line distance, even if every graph path is longer. One rule must work for every query. We allow deterministic functions on exact real data. Section 6 also addresses approximate comparisons on rational inputs.

**Theorem.** With $V=1163283302187/549755813888$,

$$
1.95010143969 < R_{10}\le \rho_H\le \rho_0\le V < 2.116.
$$

The inner inequality follows by ignoring memory. Sections 2 and 3 construct the finite obstruction $R_{10}$. Sections 4–6 give a universal stateless rule. The [continuous estimates](INTERVALS.md) are part of the upper proof. The [finite examples and history trees](FINITE.md) explain the scope of the finite results. Neither global optimum nor their equality is determined here.

## 2. A finite obstruction with all observations available

### 2.1. The instances and their geometry

The complete input [polished.json](polished.json) consists of an integer coordinate dictionary `P` and arrays `graphs` of indices into it. Indices start at zero. In each array the first two entries specify the query

$$
s=(0,0),\qquad t=(71652226232760446881472513,1).
$$

There are 204,530 distinct coordinates and 2,048 distinct point sets of 442 to 537 points each. A dictionary index represents exactly one coordinate across all sets. A local position in an array carries no information for the router.

[proof.py](proof.py) checks the following conditions. Trial division certifies the prime $p=2000003$. Modulo $p$ the points of each instance are $(i,i^2)$ with distinct residues $0\le 4i<p$. The orientation determinant reduces to a nonzero Vandermonde determinant. In the circle determinant with columns $1,x,y,x^2+y^2$, subtract $y$ from the last column, leaving $i^4$ modulo $p$. Reducing $X^4$ by the monic product of the four factors $X-i$ gives a cubic with leading coefficient the sum of the four residues. This sum lies strictly between zero and $p$. The determinant is therefore a nonzero multiple of the four-row Vandermonde determinant modulo $p$. Both degeneracies are excluded over the integers.

To reconstruct the edges, insert the points in lexicographic order. Maintain upper and lower hull chains. A new rightmost point sees precisely the chain edges popped by the wrong-turn tests on the two chains. Each popped edge and the new point bound a triangle in the newly covered part of the hull. These triangles have disjoint interiors and fill that part, giving a triangulation by induction. Ties in horizontal coordinate can be ordered by an arbitrarily small shear $x\mapsto x+\epsilon y$ for this orientation argument only. All metric tests use the original coordinates.

For adjacent counterclockwise faces $(a,b,c),(b,a,d)$ put $T(a,b,c)=\det(b-a,c-a)$. The test for legality is

$$
((a-c)\cdot(b-c))T(b,a,d)+((a-d)\cdot(b-d))T(a,b,c)>0.
$$

Division by the product of the two positive turns gives the sum of the cotangents of the opposite angles. Its sign is that of the sine of their sum. A negative sign forces a convex quadrilateral with opposite angles summing to more than $\pi$. Flip its diagonal. For clarity, lifting $(x,y)$ to height $x^2+y^2$ turns the circumdisk interior into points below the plane through a lifted face, by completing squares. The illegal opposite point lies inside that disk by the inscribed-angle test. The new lifted diagonal is therefore lower at the crossing. Linear interpolation on the four subtriangles lowers the surface weakly everywhere and strictly somewhere. Finitely many triangulations preclude cycling.

The program checks legality again on every internal edge. Each final fold is convex, so slopes on a line crossing edges away from vertices cannot decrease. A limit gives convexity on every segment. Each lifted face plane now supports all sites from below, giving empty circumdisks and the full Delaunay triangulation. This retains all possible detours. The [run](logs/lower.log) counts 1,894,330 bounded faces and 2,897,238 undirected edges in total.

### 2.2. Candidate sets with a common past

Charge each edge temporarily at $\lambda(x,y)=\lfloor |xy|\rfloor$, using integer square roots. These costs are positive. Just before reading the star at $x$, let $I$ be a nonempty set of possible instances sharing $x$. Partition $I$ into classes $\mathcal P_x(I)$ by the **entire** neighbor coordinate set at $x$. For each set $I$ the labels are defined on all its common vertices.

* Set $D_I(t)=0$.
* If there is a split at $x\ne t$, put $D_I(x)=\max_{J\in\mathcal P_x(I)} D_J(x)$. Each child is smaller.
* If there is no split at $x\ne t$, all its neighbors are common and

$$
D_I(x)=\min_{y\in N_I(x)}\big(\lambda(x,y)+D_I(y)\big).
$$

For fixed $I$, the split sites and $t$ are fixed boundary values. An interior component has a path to the boundary. Otherwise its identical stars in the first instance would disconnect it from $t$. Reverse relaxation from boundary values thus labels every interior vertex. All improvements are integer decreases of finite nonnegative values after first assignment. The code verifies the minimum equation at every interior vertex. A split value is computed recursively from its children. The run gives 5,763 tables and the root value, for $I_0$ consisting of all instances,

$$
A=D_{I_0}(s)=139729109534142017118895639.
$$

To see why these labels apply to **any** deterministic history rule, retain a maximizing class at each observation, starting with $I_0$. Every surviving instance reproduces the full past and the new observation. The internal state and chosen edge are therefore the same for them all. After this edge, the amount already paid plus the remaining label cannot decrease. Earlier reports stay fixed because the sets only shrink. This argument permits returns, deliberate probing and use of all previously seen coordinates. At arrival the remaining label is zero. In an infinite walk the nested nonempty subsets of a finite set eventually stabilize, so a fixed input witnesses failure. Thus a single actual input always realizes the lower guarantee.

## 3. Removing the rounding loss on this list

For this section alone require delivery just on the listed queries. The rule can be designed for that list. It still receives no input index.

First compile one table indexed by $(x,N(x))$. On each instance update the surviving set by the observed star, propose a minimizing neighbor using the updated labels, and break ties by coordinate order. Reuse the first stored action whenever a key recurs. Each step is checked for adjacency and absence of repeated vertices. The recorded paths can therefore be followed using this table alone. The run reports 51,453 keys and zero conflicting suggestions. This agreement needs checking for this particular family.

The longest rounded path has cost $A$ and occurs on instance 1775. Its local index sequence $\sigma$ is

~~~text
0 3 5 4 7 405 20 21 22 23 24 29 70 141 224 225 226 227 228 303 354 377 388 389 390 1
~~~

Write $P_i$ for the coordinates at local position $i$ of this instance. Put

$$
L=\sum_{j=0}^{24}|P_{\sigma_j}P_{\sigma_{j+1}}|,\qquad R_{10}=L/|st|.
$$

Each path's real length is less than its rounded sum plus its hop count. On every other instance this latter upper estimate is strictly below $A$. Hence the table attains worst length exactly $L$, with $A\le L<A+25$.

For the reverse inequality, report the observations of instance 1775 until the first different action. On this path the candidate set shrinks eleven times, halving each time down to a singleton. At every step from $x$ to the designated $y$, with $I$ before and $J$ after the report, the program checks

$$
D_I(x)=D_J(x)=\lambda(x,y)+D_J(y).
$$

Every alternative $z\ne y$ is tested, including returns. Over 450 alternatives the minimum of $\lambda(x,z)+D_J(z)-D_J(x)$ is $11950722121028067>25$. The rounded prefix costs $A-D_J(x)$. The common-past argument applied after the deviation gives a compatible input with total real cost greater than $A+25$. If the rule never deviates, instance 1775 costs it $L$. This proves that **both finite optima equal $R_{10}$**. Restriction of any global rule to this list gives $\rho_H\ge R_{10}$. The compiled table has no delivery guarantee elsewhere.

The [lower log](logs/lower.log) lists all 25 squared lengths $r_j$ and the squared denominator $r_*$. For $U=2^{180}$ put $a=\sum_j\lfloor U\sqrt{r_j}\rfloor$, $d=\lfloor U\sqrt{r_*}\rfloor$, $T=10^{38}$ and $l=\lfloor aT/(d+1)\rfloor$. Integer comparisons give

$$
l(d+1)<aT<(a+25)T<(l+1)d.
$$

Thus the **strict** enclosure is

$$
1.95010143969896391705069828084441489614
<R_{10}<
1.95010143969896391705069828084441489615.
$$

The short global lower bound already follows from the common root charge. The table and deviation tests establish the stronger statement of exact finite optimality.


## 4. A stateless rule using both sides of a circle

### 4.1. Choosing the face

Use the directed line $st$ as the horizontal axis, with $s=(0,0)$ and $t=(D,0)$. Stop at $t$ and go directly to $t$ whenever it is adjacent. Otherwise take the **rightmost** triangle incident to the current vertex $p$ whose interior meets the open segment $st$. Use the edge through which the segment leaves that triangle, writing $a$ for its upper endpoint and $b$ for its lower endpoint.

This is local. Sort the neighbors around $p$. Consecutive rays with intervening angle less than $\pi$ bound precisely the incident bounded faces, since any exterior gap at a hull vertex exceeds $\pi$. Intersect these open triangles with the segment and compare right endpoints. At an unreachable observation with no such face one may take the lexicographically first neighbor.

When $st$ is an edge the first hop is direct. Otherwise the open segment is inside the hull and meets no third vertex or overlapping edge. It cuts a finite sequence of faces, passing between them across edges with endpoints strictly on opposite sides of the axis. The initial decision uses the first face. A nondirect decision face cannot contain $t$, so there is a next face. If the exit contained $p$, that next face would also be incident to $p$, contradicting rightmost choice. Thus the exit is opposite $p$, and both endpoints are neighbors. The next face contains whichever endpoint is chosen. Every subsequent nondirect decision must therefore have strictly larger face index. This proves existence of every required face and eventual delivery.

### 4.2. The two price functions

For the face circumcircle with center $O$ and radius $r$, write $\ell<X$ for its intersections with the axis, identifying axis points with their horizontal coordinates. Put

$$
\psi=\arcsin(O_y/r),\qquad x=\pi/2+\psi.
$$

Starting at $X$, the upper arc runs counterclockwise to $\ell$ through angle $2x$ and the lower arc clockwise through $2(\pi-x)$. Let $2m$ and $2n$ be the angles traveled from $X$ to $a$ and $b$ on these respective arcs. Thus $0<m<x$, $0<n<\pi-x$. These directed arcs may be major arcs. Reflection exchanges $(m,n,x)$ with $(n,m,\pi-x)$.

The first and last twelve rows of [knotcoeff.txt](knotcoeff.txt) define $F$ and $G$, respectively. For either block divide the entries by $10^8$ to get $v_{ij}$, indexed from zero. Write $x=(i+z)\pi/10$ with $0\le i<10$ and $0\le z\le1$. For each column $j$, take $B=v_{i+1,j}$ and

$$
A=\begin{cases}v_{0j}&i=0,\\(v_{ij}+B)/2&i>0,\end{cases}
\qquad
C=\begin{cases}v_{11,j}&i=9,\\(B+v_{i+2,j})/2&i<9.\end{cases}
$$

Set $Q_j(x)=(1-z)^2A+2z(1-z)B+z^2 C$. Adjacent quadratics agree in value and first derivative at a join by the midpoint construction. Linearly interpolate the $Q_j(x)$ at $m=2j/11$ and extend by zero beyond $m=2$, giving $Q(m,x)$. The last column is zero. Both blocks have nonnegative entries. Define their respective functions by

$$
f(m,x)=m+\int_0^m Q(v,x)\,dv .
$$

Both are continuously differentiable with $f_m\ge1$ and $f(0,x)=0$. Put $k=1/5$ and define

$$
P(m,n,x)=\min\{F(m,x),G(m,x)+kn\},
$$

$$
H_C(a;b)=2rP(m,n,x),\qquad H_C(b;a)=2rP(n,m,\pi-x).
$$

**Forwarding rule.** For each endpoint $v$ of the exit, let $w$ be the other endpoint. Choose the smaller of the two costs $|pv|+H_C(v;w)$, breaking ties in favor of the upper endpoint. Both prices use this same exit. The rule needs only the current observation.

### 4.3. What is carried in the proof

On a fixed circle, call motion along one's own arc toward $X$ an advance. Advancing the first argument reduces $H$ by at least the swept arc length because both branches have first partial derivative at least one before scaling. Advancing the other argument cannot increase $H$. At the right root one's own price is zero, so $H_C(a;b)\ge |aX|$.

For analysis define

$$
U_C(a;b)=\min\{H_C(a;b),\ |ab|+H_C(b;a)\}.
$$

Then $U_C(a;b)\ge |aX|$ by the triangle inequality. Advancing $b$ with $a$ fixed cannot increase $U_C(a;b)$. In the second term any increase of the chord length is at most the length swept by $b$, covered by the decrease of its own price.

The two numerical assertions proved in [Continuous estimates](INTERVALS.md) are as follows.

1. $F(x,x)\le V\sin x$ for $0\le x\le\pi/2$.
2. Move the center of a circle through a fixed cross-axis chord to the right along its perpendicular bisector. Whenever $H_C(a;b)\le |ab|+H_C(b;a)$, every branch attaining this $H_C(a;b)$ has derivative at most $V$ with respect to $X$. The same assertion holds after reflection.

## 5. Transport along a fixed chord

Here we derive the expression used in the second assertion. Let $e=(\cos g,\sin g)$ be the rightward unit normal of the chord, $|g|<\pi/2$, and $J$ rotation counterclockwise by $\pi/2$. Write

$$
a,b=O+r(\cos u\,e\ \pm\ \sin u\,Je),\qquad 0<u<\pi,
$$

with the plus sign for $a$. The chord crosses the axis inside the disk, so the right root is on the right side of the chord, giving $\cos(g+\psi)>\cos u$. As $|g+\psi|<\pi$, the relative angle $-(g+\psi)$ of the right root lies between $-u$ and $u$. The left root is on the opposite arc. Consequently

$$
m+n=u,\qquad m-n=g+\psi=\delta,\qquad
\Delta=\cos\delta-\cos u=2\sin m\sin n>0,\qquad |ab|=2r\sin u.
$$

Move the center at unit speed along $e$. The fixed midpoint and half-length give $(r\cos u)'=-1$ and $(r\sin u)'=0$. Differentiating $O_y=r\sin\psi$ and $X=O_x+r\cos\psi$ now gives

$$
r'=-\cos u,\quad ru'=\sin u,\quad
r\psi'=\sin\delta-\Delta\tan\psi,\quad X'=\Delta/\cos\psi>0.
$$

The fixed chord keeps the crossing inside every intermediate disk. These disks need no emptiness property.

Use $(f,\alpha)=(F,0)$ or $(G,k)$ and set $A=f/m$. Write $\operatorname{sinc} z=\sin z/z$ and $\tau(z)=(\operatorname{sinc}z-\cos z)/z^2$ with their continuous values at zero. Define

$$
E=\frac{A\cos(x-m)-A_x\sin(x-m)}{\operatorname{sinc}m},\qquad
C=A_m+A_x+Am\frac{\tau(m)}{\operatorname{sinc}m}.
$$

Here $C$ denotes a scalar coefficient in the derivative formula. Since $2m'=u'+\psi'$ and $2n'=u'-\psi'$, the derivative of $2rf$ before division by $X'$ is

$$
-2f\cos u+f_m\sin u+(f_m+2f_x)(\sin\delta-\Delta\tan\psi).
$$

Use $(\sin u+\sin\delta)/\Delta=\cot n$, $(\sin u-\sin\delta)/\Delta=\cot m$ and $2\cos u/\Delta=\cot m\cot n-1$. After division the $f$ contribution is

$$
\sin x\big[(f_m+f_x-f\cot m)\cot n+f-f_x\cot m\big]
+\cos x(f_m+2f_x).
$$

Since $mC=f_m+f_x-f\cot m$, collecting terms and adding the derivative of $2r\alpha n$ yields

$$
D_\alpha(n)=\frac{(2r(f+\alpha n))'}{X'}
=E+mC\frac{\sin(x+n)}{\sin n}
+\alpha\big[\sin x\big(n+\cot m(1-n\cot n)\big)-\cos x\big].
$$

**Endpoint principle.** For bounding this expression only, hold $m,x$ fixed and vary $n$. Then

$$
B(n)=\frac{\sin^2 n}{\sin x}\partial_n D_\alpha
=-mC+\alpha[\sin^2 n+(n-\sin n\cos n)\cot m],
$$

$$
B'(n)=2\alpha\frac{\sin n\sin(m+n)}{\sin m}\ge0
\quad(0<n<\pi-m).
$$

The derivative can change sign only from negative to positive. Hence a closed subinterval needs only its endpoints checked. If $C\le0$, then $B(0+)\ge0$ and the right endpoint alone suffices. The [interval proof](INTERVALS.md) constructs safe endpoints for both active branches, even when the feasible set is disconnected.

If the second term of $U$ is active, $H_C(b;a)\le H_C(a;b)-|ab|$, which suffices for the reflected derivative bound. The chord charge is constant. On any compact segment of center motion the angles $m,n$ stay positive and $0<x<\pi$. The price branches are continuously differentiable and their finite minimum is absolutely continuous. Wherever all derivatives exist, a branch equal to the minimum has the same derivative, since the difference has a local minimum of zero. This handles ties, including changes of branch. Integrating almost everywhere gives

$$
U_1(a;b)\le U_0(a;b)+V(X_1-X_0). \tag{1}
$$

## 6. From one decision to the next

### 6.1. Order of roots

A cut face contains points of the open segment inside its disk. Its empty open circumdisk excludes both sites $s,t$, so $0\le\ell<X\le D$. For consecutive cut faces consider the difference of their powers, later minus earlier, where power means $|z-O|^2-r^2$. This affine function vanishes on the shared edge line. At the earlier and later third vertices it is respectively positive and negative by strict emptiness. Along the axis it changes from positive to negative at the edge crossing, strictly inside both disks. At the earlier left root the later power is positive, and at the earlier right root it is negative. Both roots therefore move strictly to the right. This order holds across skipped faces by transitivity, and the center's horizontal coordinate $(\ell+X)/2$ also increases.

### 6.2. Changing the circle

Suppose the previous decision used exit $p,b_0$ and forwarded to $p$. Reflect for the proof if necessary so $p$ is above the axis. The next nondirect face has exit opposite $p$, so its entrance contains $p$. Write the entrance as $p,b_1$ and the exit as $a,b_1$, where $a$ is above and both $b_i$ are below. Number the two decision circles 0 and 1. We claim

$$
U_1(p;b_1)\le U_0(p;b_0)+V(X_1-X_0). \tag{2}
$$

**Overlapping axis intervals, $\ell_1<X_0$.** The power difference is positive at $\ell_1$ and negative at $X_0$. The radical axis passes through $p$ and through a point of the horizontal axis inside both disks. The other intersection $q$ of the circles is therefore strictly below the axis. The center displacement has positive horizontal component and is normal to $pq$, so (1) applies.

Follow the lower arc of circle 0 from $\ell_0$ to $X_0$. Relative to disk 1 it starts outside and ends inside, crossing at $q$ alone. Since **disk 1** has no site in its interior, $b_0$ is on the portion from $\ell_0$ to $q$. On circle 1 the lower arc runs from inside disk 0 to outside it. Emptiness of **disk 0** places $b_1$ between $q$ and $X_1$. Either endpoint may equal $q$. These two separate restrictions justify both advances in

$$
U_1(p;b_1)\le U_1(p;q)
\le U_0(p;q)+V(X_1-X_0)
\le U_0(p;b_0)+V(X_1-X_0).
$$

**Touching or separated axis intervals, $\ell_1\ge X_0$.** Write $\xi=\min(x,\pi-x)$ for the short side of circle 1. Then $2r\sin\xi=X_1-\ell_1$. If the upper arc is short, monotonicity and $P\le F$ bound $U_1(p;b_1)$ by $2rF(\xi,\xi)\le V(X_1-\ell_1)$. If the lower arc is short, the decrease in its price from $\ell_1$ to $b_1$ covers $|\ell_1 b_1|$. Using the cross-chord option and the triangle inequality gives

$$
U_1(p;b_1)\le |p\ell_1|+V(X_1-\ell_1).
$$

Since $|p\ell_1|\le U_0(p;b_0)+\ell_1-X_0$ and $V\ge1$, both cases imply (2).

### 6.3. Paying for the actual hop

The new face's third vertex $a$ and $X_1$ lie on the same side of the entrance chord, opposite the left root. The upper portion of that circular arc runs from $p$ to $X_1$, so $a$ is an advance from $p$. Trying $a$ costs at most $H_1(p;b_1)$ including its new price. Trying $b_1$ costs at most $|pb_1|+H_1(b_1;p)$ because $H_1(b_1;a)\le H_1(b_1;p)$. For the actual choice $v$ and other endpoint $w$,

$$
|pv|+U_1(v;w)\le |pv|+H_1(v;w)\le U_1(p;b_1).
$$

On the first face $\ell=s$. Trying its short side covers the first chord and remaining price by $2rF(\xi,\xi)\le VX$. Inductively by (2), paid length plus the exit potential never exceeds $VX$. At the last direct hop, $|pt|\le U_C(p;b)+D-X$ using the previous exit, giving total length at most $VD$. An immediately direct query has ratio one. The old circle, endpoints and virtual intersection occur only in the analysis. This proves $\rho_0\le V$, completing the theorem subject to the [two continuous estimates](INTERVALS.md).

### 6.4. Finite comparisons for rational input

For any rational $\epsilon>0$, allow an additive decision error of $\epsilon g$. At the source take $g=X$. Otherwise use the smallest difference between the current right root and those of all earlier incident cut faces. These faces are computable from the current star and include the previous decision face. Thus $0<g\le X_1-X_0$. At the source the same inequality holds with previous progress zero.

For rational input, orientation and incidence can be tested exactly. Enclose $g$ and both costs by successively finer rational intervals until a positive lower bound for $g$ is available and one choice is certified within tolerance. Convergent enclosures suffice even at a tie, since the tolerance is positive. The total excess is at most $\epsilon D$ by telescoping. Choosing $\epsilon<2.116-V$ preserves the strict decimal bound. This argument offers no fixed word size or uniform per-hop time.

