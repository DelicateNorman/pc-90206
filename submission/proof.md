# A subquadratic information cone for the static square-lattice Bose–Hubbard model

**PC-90206: Xinglang Zhang and Zhiqing Cui**

## 1. Result

Use the torus, graph metric and hypotheses of [1]. In particular
$$
 H=V+\sum_e h_e,\qquad V=\sum_x v(n_x),\quad v(n)=n(n-1)/2,\quad
 h_{xy}=-(b_x^\dagger b_y+b_y^\dagger b_x)
$$
with each nearest-neighbor edge counted once. Write $\tau_t^H(A)=e^{itH}A e^{-itH}$. Let $\rho$ commute with total number and $\sup_x\operatorname{Tr}\rho e^{c n_x}\le M$, $c>0$, $M>1$. The probes $A_X,B_Y$ are self-adjoint contractions, supported on sets of diameter at most $\ell$ and each preserving number on its own support. No stationarity, independence or translation invariance of the state is required.

**Theorem.** For every $p>0$ there is $C_p$ depending only on $p,c,M,\ell$ such that for $T\ge2$ and $0\le t\le T$,
$$
 d(X,Y)\ge C_p T^{5/3}\log T
 \quad\Longrightarrow\quad
 \left|\operatorname{Tr}\rho[\tau_t^H(A_X),B_Y]\right|\le T^{-p}.\tag{1}
$$
There is also the local energy estimate, for every integer $m\ge1$ and site $z$,
$$
 \left(\operatorname{Tr}\rho\,\tau_t^H\left[
 \left(\sum_{d(x,z)\le T}n_x^2\right)^{2m}\right]\right)^{1/(2m)}
 \le C m^2 T^2 .\tag{2}
$$
In particular local second moments are $O(T^2)$ even for nonuniform initial data. Constants are independent of the torus size and number sectors. The bound is a **partial result**: (1) yields uniform decay with distance divided by $(2+t)^{5/3}\log(2+t)$, not the requested linear scale. Nothing here shows that acceleration occurs.

For context see [2–5], in particular the static question in [2], the correlation bound and outlook in [4] and the time-dependent path estimates in [3,5]. We use the two Duhamel reductions of [5, §4], with full on-site terms kept throughout. The new estimates use spatially weighted powers of the actual conserved Hamiltonian and a partition by high-occupation sites for each short commutator. A radius $R$ will cost $O(R)$ in the exponent for an ordinary bounded-edge argument. The number of high sites is controlled on the scale $T^2(\log T)^2/R^2$. Paying a logarithm per high site makes $R$ of order $T^{2/3}\log T$ sufficient **per unit of time**.

We can do all manipulations first in a finite sum of total-number sectors with the initial state restricted to them **without renormalization**. Every dynamics and observable used preserves total number. In the estimates, $C$ denotes constants independent of the parameters being sent to infinity and may increase between lines. Matrix-norm estimates uniform in the number sectors also hold acting by left multiplication on the Hilbert–Schmidt class, with norm denoted $\|\cdot\|_2$.

## 2. Propagating local energy powers

Fix $z,T$ and set $w_x=\exp(-d(z,x)/T)$, $w_{xy}=(w_x+w_y)/2$. In particular $\sum w_x\le CT^2$, since the number of sites at distance $j$ is at most $4j$ for $j\ge1$. For a parameter $a\ge2$ put
$$
 D=\sum_x w_x(v(n_x)+a^2),\qquad
 K=\sum_{xy}w_{xy} h_{xy},\qquad E=D+K.
$$
Here $v(j)+a^2\asymp j^2+a^2$ with absolute constants. Let $G$ equal $H$ or be obtained by deleting any hopping edges, with the full $V$ retained. Define $\epsilon_G=1/T$ for the full graph and $1$ otherwise.

**Matrix bounds.** For $0\le j\le m$ and $a\ge m$,
$$
 \|D^j K D^{-j-1}\|\le C/a,\qquad
 \|D^j[G,E] D^{-j-1}\|\le C\epsilon_G .\tag{3}
$$

In the occupation basis a single allowed hop changes the diagonal value $D(\nu)$ by at most
$C w_{xy}(\nu_x+\nu_y+1)\le (C/a)D(\nu)$. The reverse bound holds with the other endpoint configuration. Thus for at most two hops either ratio of diagonal values to power $j+1$ is bounded by an absolute constant. The absolute column sum of $K$ is bounded by
$$
 C\sum_{xy} w_{xy}(\nu_x+\nu_y+1)\le C D(\nu)/a,
$$
using comparability of adjacent weights and the exact hop coefficient $\sqrt{\nu_y(\nu_x+1)}$.

For the full graph write $H$ as a sum of elementary terms $H_i$ (site potentials and edge hoppings). Then
$$
 [H,E]=\sum_{i<j}(w_j-w_i)[H_i,H_j].
$$
Only overlapping terms matter and $|w_i-w_j|\le Cw_x/T$ at a common site $x$. For $G$ the same expression holds with coefficients $\chi_i w_j-\chi_j w_i$ with inclusion flags $\chi_i$, giving just $Cw_x$ in the cut case. Commuting a site potential past a hop multiplies the hop coefficient by a potential **difference**, bounded by $C(1+\nu_x+\nu_y)$ on that edge. Two overlapping hops in either order have product of amplitudes bounded by $C(1+\sum \nu_x^2)$ on their union, also after the first unit change. Each site occurs in only boundedly many such pairs. This proves the absolute column sum bound $C\epsilon_G D(\nu)$ for the commutator. Absolute row sums have the corresponding bounds by symmetry of absolute entries. The two-hop ratio comparison thus bounds both row and column sums of the sandwiched matrices in (3); apply the Schur test.

Choose $a=A_0m$ with a sufficiently large absolute $A_0$. For $0\le j\le m$ the operator $E^j D^{-j}$ is the product in increasing order $i=0,\ldots,j-1$ of
$I+D^i K D^{-i-1}$. Its norm and that of its inverse are bounded by an absolute constant by (3) and $(1-C/a)^{-m}=O(1)$.

By inserting diagonal factors in each term of the power commutator,
$$
 E^j [G,E] E^{-j-1}
 =(E^jD^{-j})(D^j[G,E]D^{-j-1})(D^{j+1}E^{-j-1}),
$$
so $\|[G,E^m] E^{-m}\|\le C m\epsilon_G$. Differentiating $E^m e^{-isG}\psi$, the term $-iG E^m e^{-isG}\psi$ does not change the norm. Gronwall thus propagates the $E^m$ norm by at most $e^{Cm\epsilon_G|s|}$, for either time direction. Using the norm comparisons at the two ends gives
$$
 \|D^m e^{-iuG} e^{-isH}\psi\|_2
 \le C e^{Cm}\|D^m\psi\|_2,\qquad |s|\le T,\quad |u|\le1.\tag{4}
$$
The **same** $E$ is used for both stages.

Use either $\psi=\sqrt\rho$ or $\psi=B_Y\sqrt\rho$. With either initial diagonal distribution, $\|v(n_x)+a^2\|_{L^{2m}}\le C m^2$. Indeed the exponential tail bounds the $4m$-th moment of $n_x$ by $M(4m)!/c^{4m}$. After $B_Y$, outside $Y$ the original bound on moments still holds by commutation and contraction; inside use $n_x^{4m}\le(\sum_{y\in Y} n_y)^{4m}$ and commute the latter through $B_Y$. The triangle inequality for the classical joint distribution bounds the $4m$-norm of the sum by $C |Y|m$, and $|Y|\le C_\ell$. These estimates work for subprobability measures too. Minkowski applied to $D$ now gives $\|D^m\psi\|_2\le(C m^2 T^2)^m$. Consequently, for either
$\Psi=e^{-iuG}e^{-isH}\psi$ as above,

$$
 \left\|\left(\sum_{d(x,z)\le T} n_x^2\right)^m\Psi\right\|_2
 \le (C m^2 T^2)^m .\tag{5}
$$
Here we used $w_x\ge e^{-1}$ in the ball and diagonal comparison. This proves (2) in particular. For $m=\lceil\log T\rceil$, any subset $\Theta$ of such a ball and $W=\sum_{x\in\Theta}n_x^2$, (5) implies for every fixed $b>0$ and all sufficiently large $T$,
$$
 \|(1+W)\mathbf1_{\{W>E_0\}}\Psi\|_2\le T^{-b},
 \qquad E_0=C_b T^2(\log T)^2 .\tag{6}
$$
Use $2 E_0^{1-m}\|W^m\Psi\|_2$ and increase $C_b$. This will absorb polynomial counts, not exponential counts. We only split into exponentially many patterns **after** the projection in (6).

## 3. A short commutator in a ball

Let $e$ be an edge, $R$ a large integer and $\Theta$ the radius-$(R+1)$ neighborhood of $e$ (distance to its nearer endpoint). Let $W_0$ denote a Hamiltonian on the radius-$R$ neighborhood with arbitrary subset of the internal hopping edges, and full on-site terms there. Let $f$ be an edge crossing out of this neighborhood. Put
$$
 D_u=[h_f,\tau^{W_0}_{-u}(h_e)],\qquad |u|\le1 .
$$
On $\Theta$ it conserves number $N_\Theta$, with norm at most $C(1+N_\Theta)^2$ on each sector. The edge $e$ need not be present in $W_0$. We will show, with absolute $\varepsilon,\gamma>0$ and $R$ sufficiently large, that
$$
 \|D_u\mathbf1_{\{W\le E_0\}}\|\le e^{-\gamma R}
 \quad\text{if}\quad E_0\le\varepsilon R^3/\log R .\tag{7}
$$

### Separating the high sites

In this section all number cutoffs and auxiliary Hamiltonians are on $\Theta$ alone. Restrict to $N_\Theta\le R^4$, which contains the low-$W$ projection in (7) since $N_\Theta^2\le|\Theta| W$ and $|\Theta|\le C R^2$. For $x\in\Theta$ put
$$
 F_x=\sum_{z\in\Theta}e^{-d(x,z)} n_z .
$$
The matrix of weights has uniformly bounded row and column sums, so pointwise $\sum_x F_x^2\le C W$. Take $Q=\lfloor\delta R\rfloor$, $q=\eta Q$ with small positive constants $\delta,\eta$ to be chosen. Split the low-$W$ projection according to the exact set $S=\{x:F_x>q\}$. For each pattern
$$
 |S|\le C E_0/q^2 .\tag{8}
$$
All projections here are initial for the **short commutator**, not for the entire evolution. A superposition over patterns will be handled by a norm sum.

Form blocks from the connected components of the closed graph-distance-one neighborhood of $S$ in $\Theta$ and from all remaining singleton sites. Use the induced nearest-neighbor graph even if some hoppings are absent. The total size of the components in that neighborhood is at most $5|S|$. Every hopping joining distinct blocks has both endpoints outside $S$. In $W_0$ only, truncate each such hopping $h_{xy}$ to
$$
 P_{xy}h_{xy}P_{xy},\qquad P_{xy}=\mathbf1_{\{n_x,n_y\le Q\}},
$$
of norm at most $2(Q+1)$. Keep all intra-block terms intact, calling the resulting Hamiltonian $W_S$. Do not truncate the two test edges in $D_u$.

### Leakage for a fixed pattern

Fix $x\notin S$. For a vector evolving with either sign of $W_0$ or $W_S$ use
$$
 \|e^{a(s)F_x}\psi(s)\|,\qquad a(s)=e^{-C_0 s},\quad 0\le s\le2 ,
$$
where $s$ counts total absolute propagation time. This norm is nonincreasing between insertions for a sufficiently large absolute $C_0$. To check it, the Hermitian part of the conjugated skew generator has zero diagonal and absolute off-diagonal entries bounded by
$$
 |\sinh(a(s)(w_z-w_y))|\sqrt{(\nu_z+1)\nu_y}
$$
for a hop from $y$ to $z$, with $w_z=e^{-d(x,z)}$. The truncation can only delete entries.

Since the two weights are comparable and $\nu_y\ge1$ for an allowed hop, the last bound is at most $C a(s)(w_z\nu_z+w_y\nu_y)$. The absolute row sums are thus bounded by $C a(s) F_x(\nu)$. By $2|uv|\le|u|^2+|v|^2$ this gives a form upper bound, canceled by $a'(s)F_x$. The same row and column count without the difference of weights shows that insertion of either $h_e$ or $h_f$ costs at most $C(1+R^4)$ in the weighted norm: the conjugation factor is at most $e$ for any one hop and the sector is unchanged.

Take a unit input in the pattern, so its initial weighted norm is at most $e^q$ for each $x\notin S$. Every partial product of the evolutions with total duration at most two and at most two such insertions therefore has norm on $\{n_x\ge Q\}$ bounded by
$$
 C(1+R^4)^2 \exp(q-e^{-2C_0}Q).
$$
Fix $\eta=e^{-2C_0}/2$. The difference of the two hopping operators on a changed edge vanishes on inputs where both endpoints have occupations strictly below $Q$, since one hop increases either occupation by at most one. Its norm on the chosen sectors is at most $C(1+R^4)$. In each product of the commutator, replace one propagator at a time by Duhamel's formula, inserting this difference summed over the changed edges. To its right the preceding estimate applies (either endpoint is outside $S$); to its left ordinary norms suffice. There are at most $C R^2$ edges. This proves
$$
 \|(D_u-[h_f,\tau^{W_S}_{-u}(h_e)])\psi\|
 \le C R^{C} e^{-\eta Q}. \tag{9}
$$
The constants in this step do not depend on the number of blocks. In particular no union over patterns is taken inside the weighted estimate.

### Paths without revisiting a block

For the truncated commutator work in the tensor product with local occupation cap $R^4$, using compressed hoppings at this cap. This agrees exactly on all sectors under consideration even in products, by conservation of number. It permits an ordinary operator-norm argument with arbitrary block Hamiltonians. The endpoint observables have norms at most $C R^4$ each. We remove blocks while expanding, so that large boundary degrees are not repeatedly charged.

Here is the argument. In the commutator of a test $P$ with an evolved target $B$, take $I$ to be the still active blocks touched by $P$. The generator acts only on active blocks, and $B$ is supported on active blocks. Stop if $I$ meets the support blocks of $B$, using $2\|P\|\|B\|$. Otherwise first evolve $B$ with all blocks $I$ deleted. This commutes with $P$. Subtracting from the evolution before deletion and using Duhamel bounds the original commutator norm by
$$
 2\|P\|\sum_{g:I\leftrightarrow\text{remaining}}
 \int_0^{|u|}
 \|[h_g^{\rm cut},\tau_{\pm s}^{\text{remaining}}(B)]\|\,ds .
$$
Deleted internal terms commute with that remaining evolution of $B$. Recurse with test the displayed edge, which touches only **one** now active block, the other endpoint having been deleted. This argument allows the test to touch inert factors. Hence each term stopping after $j$ crossings visits fresh blocks and costs at most
$$
 2\|h_e\|\|h_f\|\frac{(4(Q+1)|u|)^j}{j!}
$$
for the initial test $h_f$ and target $h_e$, before counting paths.

Each path chooses the first departing block among at most two and then at most $4|C|$ exiting edges at a block $C$. The path count for length $j$ is at most $2\cdot4^j e^{5|S|}$, since the product of the sizes along any path is at most $e^{5|S|}$. More explicitly, in a branching tree the number of leaves at depth $j$ is bounded by the maximum product of branching numbers along a path to that depth (prune other branches and assign uniform branch probabilities). Within each visited block connect entrance and exit by at most $|C|-1$ ordinary steps, also joining the endpoint supports in the first and last blocks. Therefore $R\le j+5|S|$ by the original edge separation. If $5|S|\le R/4$, only $j\ge3R/4$ contribute. Choose $\delta$ sufficiently small using $j!\ge(j/e)^j$; then
$$
 C R^8 e^{5|S|}\sum_{j\ge3R/4}
 \frac{(16(Q+1))^j}{j!}\le e^{-R}
$$
for all large $R$. This also treats disconnected graphs, where nonexistent paths contribute nothing.

### Recombination

For the now fixed $\delta,\eta$, (8) bounds $|S|$ by $C'\varepsilon R/\log R$. Among $C R^2$ sites, the number of patterns is at most $\exp(C''\varepsilon R)$ for large $R$, by summing powers of $C R^2$ through that bound. Choose $\varepsilon>0$ small enough that $5|S|\le R/4$ and this factor is absorbed by the exponential bounds including (9). Sum the operator norms on the individual input projections. This proves (7) for the **same original** $D_u$ on the whole low-energy projection, even on coherent superpositions of patterns.

## 4. From short commutators to the full time

Assume $T$ large; set
$$
 b=p+30,\qquad R=\lceil D_b T^{2/3}\log T\rceil .
$$
Take $D_b$ sufficiently large for (7) with the $E_0$ of (6). This is possible since $R^3/\log R\gtrsim D_b^3 T^2(\log T)^2$ for large $T$ at fixed $D_b$. We also have $R+2\le T$ for all sufficiently large $T$. Thus each $\Theta$ in Section 3 is contained in the radius-$T$ ball about an endpoint of $e$. For the vectors in (5), (6) and (7) give
$$
 \|D_u\Psi\|_2\le e^{-\gamma R}+C R^2 T^{-b}.\tag{10}
$$
Indeed $D_u$ preserves $N_\Theta$ and is bounded on each sector by $C(1+N_\Theta)^2$; apply $(1+N_\Theta)^2\le C R^2(1+W)$ on the high-$W$ **input**. There is no claim that $D_u$ commutes with $W$.

For $t>0$, write $k=\lceil t\rceil$, $\Delta=t/k\le1$, and $S_j$ for the radius-$j(R+2)$ neighborhood of $X$. Starting with $A_0=A_X$, define
$$
 A_j=\tau_\Delta^{G_j}(A_{j-1}),\qquad
 G_j=H-\sum_{e\text{ crossing } S_j}h_e .
$$
These are norm-one-or-less observables supported on $S_j$, preserving number, and
$$
 \tau_t^H(A_X)-A_k=
 \sum_{j=1}^k \tau^H_{t-j\Delta}
 \big[(\tau_\Delta^H-\tau_\Delta^{G_j})(A_{j-1})\big].\tag{11}
$$

For a term in (11), abbreviate $G=G_j$ and $O=A_{j-1}$. By Duhamel the inner difference is the sum over crossing edges $e$ of
$$
 i\int_0^\Delta \tau_{\Delta-s}^H \tau_s^G
 [\tau_{-s}^G(h_e),O]\,ds .
$$
Let $W_0$ be the restriction of $G$ to the radius-$R$ neighborhood of $e$. This neighborhood is disjoint from $S_{j-1}$, hence $\tau_{-s}^{W_0}(h_e)$ commutes with $O$. Subtract it and apply Duhamel once more:
$$
 \tau_{-s}^G(h_e)-\tau_{-s}^{W_0}(h_e)
 =-i\sum_f\int_0^s\tau_{-(s-u)}^G
 [h_f,\tau_{-u}^{W_0}(h_e)]\,du,
$$
where $f$ runs only over hoppings in $G$ crossing the neighborhood, since exterior terms commute. Thus after including the outer evolution in (11), the integrand is
$$
 \tau^H_{t-j\Delta+\Delta-s}\tau_u^G
 \big[D_u,\tau_{s-u}^G(O)\big].\tag{12}
$$
The order matters: the full time on the input precedes the short cut time.

Test (11) between $\sqrt\rho$ and $B_Y\sqrt\rho$ in either order in the Hilbert–Schmidt inner product. Pulling the two outer evolutions of (12) onto these vectors produces exactly the form of (5), with full time in $[0,T]$ and cut time at most one. Since $D_u^*=-D_u$, put it on the left vector in the first product and on the right vector in the second. Bound $\tau_{s-u}^G(O)$ by one. Thus the absolute matrix element is at most twice (10). In particular no moment bound is applied after an arbitrary extended observable.

There are at most $2T$ slices, $C_\ell T^4$ crossing edges per slice (bound by the area of a ball of radius $O_\ell(T^2)$), and $C T^2$ choices of $f$ per edge. Time simplexes have area at most one. If $d(X,Y)>k(R+2)$ then $A_k$ commutes with $B_Y$. Subtract it, use the two matrix elements for the two orders of the commutator and sum. The result is at most
$$
 C_\ell T^7(e^{-\gamma R}+C T^{2-b})\le T^{-p}
$$
for large $T$, proving the assertion there. The $t=0$ case is immediate. To cover bounded $T\ge2$, use the estimate at a fixed sufficiently large $T_0$ for all $t\le T_0$, increasing $C_p$ to make the distance hypothesis sufficient for that estimate.

Finally let the total-number restriction tend to infinity. The initial bounds used in (4)–(6) are uniform for the subnormalized truncations because $\rho$ commutes with total number. The finite-sector propagators are precisely the corresponding summands of the full unitary. Bounded commutator expectations pass by trace norm convergence and positive energy moments by monotone summation of the sector contributions. No local occupation cap is part of the conclusion.

For clarity, with $x=d(X,Y)/[(2+t)^{5/3}\log(2+t)]$, one may use $T=(2+t)x^{1/3}$ for $x\ge1$. For each fixed $p$ the distance condition is then satisfied for all sufficiently large $x$, uniformly in $t$, since $x^{5/9}(1+\log x)=o(x)$. This yields a bound by $x^{-p/3}$ there. This last observation concerns the **superlinear** denominator only; (1) does not decide the scale $d(X,Y)/(1+t)$ in the question.

## References

1. [Physics Commons PC-90206, proposal #2178](https://github.com/OpenRSI-Foundation/physics-commons/issues/2178), model and quantifiers.
2. T. Kuwahara and M. Lemm, [Symmetry-Enhanced Lieb-Robinson Bounds for a Class of Bose-Hubbard Type Hamiltonians](https://doi.org/10.1007/s00023-026-01733-9), Question 1 and Theorem 1.1.
3. T. Kuwahara, T. V. Vu and K. Saito, [Effective light cone and digital quantum simulation of interacting bosons](https://arxiv.org/pdf/2206.14736v3), particle and information bounds and controlled dynamics.
4. T. Kuwahara, M. Lemm and C. Rubiliani, [A ballistic upper bound on the accumulation of bosonic on-site energies](https://arxiv.org/pdf/2511.07558v1), Theorem 2.1, Remark 2.2 and Outlook.
5. A. Elgart and M. Lemm, [Lieb-Robinson bounds for Bose-Hubbard Hamiltonians via path expansions](https://arxiv.org/pdf/2611.02263v1), Theorem 2.2, Corollary 2.4, §§4–6.
