# Continuous estimates for the two arc prices

This appendix completes Sections 4–6 of the [proof](PROOF.md). It explains why the finite checks in [small.py](small.py) and [gate.cpp](gate.cpp) cover the required real domain for [these coefficients](knotcoeff.txt). See [reproduction instructions](REPRODUCE.md) for the exact invocation.

## 1. Target and initial value

Let $S=2^{42}$. The input `2116` produces a fixed-point enclosure of $2116/1000$. Its lower endpoint is

$$
V=\frac{\lfloor S\cdot2116/1000\rfloor}{S}
=\frac{1163283302187}{549755813888}.
$$

Indeed $2116\cdot549755813888-1000\cdot1163283302187=8$. This is a **uniform** strict improvement over the printed decimal. The initial comparisons hold for the full enclosure, and the derivative comparisons use its lower endpoint `V.l`.

Write $A_f(m,x)=f(m,x)/m$ with the right limit at zero. On $0\le x\le\pi/2$, `initial` verifies

$$
A_F(x,x)\le V\operatorname{sinc}x,\qquad 1+V^2+2V\cos 2<4.
$$

Multiplying the first inequality by $x$ proves the short-side estimate, with equality in the original statement at zero. Each of the first five horizontal cells is cut into 256 pieces. Intersecting their $x$ intervals with all possible vertical cells for $m=x$ gives 1,288 checks. The boxes contain the diagonal, so including off-diagonal values is conservative.

## 2. Reducing activity to endpoint tests

Take $0<m<x<\pi$, $b=\pi-x$, $0<n<b$, $k=1/5$. Suppose the own-side price can realize the potential and $(f,\alpha)$ realizes that price. Since the opposite price uses a minimum bounded above by $F(n,b)$, the necessary conditions are

$$
f(m,x)+\alpha n\le F(n,b)+\sin(m+n),\qquad
w_0=\frac{A_F(m,x)-A_G(m,x)}{k},
$$

$$
n\ge mw_0\quad\text{for }(F,0),\qquad
n\le mw_0\quad\text{for }(G,k).
$$

Equalities are allowed for both branches. The larger right side is deliberate. We can check points satisfying weaker tests without losing any true active point.

**Excluding large $m$.** The function $F(v,b)+\sin(m+v)$ is nondecreasing since $F_m\ge1$. At $v=b$ it equals $F(b,b)+\sin(x-m)$. When $m\ge2$ we have $b<\pi/2$, so this is at most

$$
V\sin x+\sin(x-m)
\le\sqrt{1+V^2+2V\cos m}
\le\sqrt{1+V^2+2V\cos 2}<2.
$$

The first square root bounds the linear combination of $\sin x,\cos x$ by its coefficient norm. The left side of the activity condition is at least $m$, a contradiction. Hence only $m\le2$ needs subdivision. Where $b\le2$, the same cap at $v=b$ can also directly exclude a branch whose $f$ exceeds it.

**Right endpoints.** Use $E,C,D_\alpha$ from Section 5 of the proof. For $F$ exclude $mw_0>b$ and otherwise check $D_0(b)=E$, since $\sin(x+b)=0$. For $G$ let $U$ be an upper bound for $w_0$, reduced by taking the minimum with an upper bound for $b/m$ when the lower bound of $m$ exceeds $1/1024$. If $U\le0$ this branch is impossible. Otherwise $n\le mU$. Unless excluded by the strict test below, the code verifies

$$
m(1+U)<\pi,\qquad D_k(mU)\le V.
$$

The first check is essential when the enclosing endpoint exceeds $b$. It keeps the endpoint principle valid all the way to $mU$. If $C\le0$ on the box, the right endpoint suffices. A sign-uncertain box still requires both ends.

**Positive left endpoints.** For $F$, a positive lower bound on $w_0$ can serve as $w$ with $n\ge mw$. Otherwise, or for $G$, put $q=mw$ with a trial $w>0$. The function `valid` tests

$$
A_f(m,x)-\operatorname{sinc}m
\ge w\big[A_F(q,b)+\cos(m+q/2)\operatorname{sinc}(q/2)-\alpha\big].
$$

Multiplication by $m$ and the sine difference identity give $f(m,x)\ge B_\alpha(q)$ with

$$
B_\alpha(v)=F(v,b)+\sin(m+v)-\alpha v.
$$

Feasibility requires $f(m,x)\le B_\alpha(n)$. For $\alpha=0$, the derivative is bounded below by $1+\cos(m+v)$, positive except at isolated points, giving strict increase. For $\alpha=k$ the code also verifies $m+q<\pi$ and $1+\cos(m+q)>k$, giving strict increase throughout $[0,q]$. Thus $n<q$ is impossible. A strict test at $w=U$ for $G$ excludes even equality, thereby excluding that branch. Other $G$ trials satisfy $w\le U$. For $F$ a certified lower endpoint above $b$ leaves no feasible $n$ at that point.

**Stable evaluation.** At $q=mw$ the function `upper` uses

$$
\begin{aligned}
T&=\frac{\sin x\cos q}{w\operatorname{sinc}q}+m\cos x,\\
J&=\alpha\left[\sin x\left(q+mw^2
\frac{\cos m}{\operatorname{sinc}m}\frac{\tau(q)}{\operatorname{sinc}q}\right)-\cos x\right],\\
D_\alpha(q)&=E+CT+J .
\end{aligned}
$$

Here $T=m\sin(x+q)/\sin q$ and $1-q\cot q=q^2\tau(q)/\operatorname{sinc}q$. All reciprocals require positive lower bounds. The program limits accepted trials and requires $q\le2$ for these evaluations. Failure to certify a trial forces subdivision or failure of the run. The trial restriction imposes no positive cutoff on the actual $m,n$. At $m=0$ the expressions only enclose limits. The proof applies to positive angles, however small.

## 3. Arithmetic enclosures

### Directed rounding

An interval stores two signed integers in units $1/S$. For a positive denominator, `down` corrects a quotient truncated toward zero by subtracting one if the remainder is negative. Upper rounding uses negation. Products take the extrema of four widened products before rescaling. Reciprocation reverses endpoints of a strictly positive interval.

Narrowing checks magnitude below $2^{62}$, so widened products have magnitude below $2^{124}$ in signed 128-bit arithmetic. Width plus one fits a signed 64-bit integer. Integer constructors are used for small constants. At the calls to `other` the argument lies in $[0,2]$, keeping its raw index product by 11 in range. These range statements concern the specified input and command. Signed overflow trapping is an additional precaution.

### Trigonometry

[small.py](small.py) encloses $\pi$ using $16\arctan(1/5)-4\arctan(1/239)$, twelve terms for each arctangent and the alternating remainder. The result lies within $1/S$ of $3141592653589793/10^{15}$, whose fixed-point enclosure is enlarged by that amount.

For $|z|\le4$, `trig` evaluates midpoint Taylor polynomials by normalized Horner recurrences. The degrees for cosine, sinc, sine and $\tau$ are 30, 30, 31 and 28. The last series has coefficient $(-1)^j(2j+2)/(2j+3)!$ at $z^{2j}$. The first omitted terms in that order are bounded by

$$
4^{32}/32!,\qquad 4^{32}/33!,\qquad
4^{33}/33!,\qquad 32\cdot4^{30}/33!.
$$

The tails alternate with decreasing magnitudes. Each displayed bound is below $1/S$ by integer comparison. The interval arithmetic encloses the polynomial evaluations, and two more units are added on each side. To extend to the full input interval, use its upward-rounded radius and derivative bounds $1,1/2,1,1/4$ in the same order. For the less familiar bounds use

$$
\operatorname{sinc}z=\int_0^1\cos(tz)\,dt,\qquad
\tau(z)=\int_0^1t^2\operatorname{sinc}(tz)\,dt .
$$

Differentiating under the integral gives $1/2$ and even $1/8$ respectively.

### Integrated quadratics

With $d=\pi/10$ and $u=x/d-i-1/2$, the coefficients of each quadratic in increasing powers of $u$ are $((a+2b+c)/4,c-a,a-2b+c)$ for its three controls $a,b,c$. The small checker also compares values and first derivatives exactly at all $2\cdot12\cdot9=216$ joins.

Let $h=2/11$, $m_0=jh$ on vertical cell $j$ and define the following polynomials in $u$.

$$
K=(Q_{j+1}-Q_j)/(2h),\qquad B=Q_j-2m_0K,\qquad
L=\int_0^{m_0} Q(v,x)\,dv-m_0(B+m_0K).
$$

Trapezoid integration is exact for the piecewise linear vertical interpolation. Hence $A_f=1+B+Km+L/m$, with the reciprocal term omitted in the first cell where $L=0$. The routine `calc` evaluates the function and its first derivatives at the box center. It encloses on the whole box

$$
A_{xx}=B''+K''m+L''/m,\qquad
A_{xm}=K'-L'/m^2,\qquad A_{mm}=2L/m^3,
$$

where primes here mean differentiation in $x$. The mean value theorem first encloses the gradient, then the function, using $d\,\Delta u$ for horizontal displacement. A rounded cell may extend a little beyond the exact one. Its own polynomial is extended there to enclose the true cell. Adjacent true cells are checked separately.

For the opposite side `other` uses horizontal cell $9-i$ and coordinate $-u$. It estimates the vertical cells from $q/h$, padding by one cell on each side, intersects with each candidate and takes the hull of the resulting intervals. This includes exact grid boundaries.

## 4. Coverage and acceptance

The main search starts with ten horizontal by eleven vertical cells. A box outside the domain or with excluded branches can pass immediately. All remaining potentially active branches must pass the applicable endpoint checks. Floating point proposes positive trials for the left endpoint. The trial converted to fixed-point units is checked again by integer intervals. A poor proposal can increase the work or leave an unresolved box. It cannot by itself authorize acceptance.

On failure to decide, `cover` bisects alternating coordinates into closed children that cover the parent. An unresolved box at depth 44 aborts. The [full run](logs/upper.log) reports all ten strips, 249 leaves outside by $m>x$, 11,020 excluded before the branch loop and 2,567,828 other successful leaves. The total is 2,579,097 with maximum depth 25. The depth histogram counts all nodes, hence sums to $2\cdot2579097-110$. Both numerical assertions used by the geometric proof follow. A partial strip check cannot establish the second assertion.

