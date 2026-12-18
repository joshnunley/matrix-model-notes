# A common tree formula for a protected index and single-minus gravity

The proposed counting formula gives a positive sum even when the terms of the gravity recursion have both signs. The comparison with a protected index requires a separate assumption about wall crossing.

[Exact checks](../checks/gravity.py) · [Ordered tensor evaluation](ordered.md)

## 1. Question and conventions

[Guevara, Lupsasca, Maldacena and Strominger, §§4–6](https://arxiv.org/pdf/2608.25239#page=14) (GLMS) propose to read a special amplitude in compactified Matrix theory from a protected index of strings ending on D3 branes. They check a decay chamber and ask about other momentum chambers, nonprimitive charges and relating two different recursions. Take as inputs

* the chamber-wise **stripped** gravity recursion of [Guevara et al., App. B, (B7)–(B11)](https://arxiv.org/pdf/2603.04330#page=8),
* the collinear data and rational wall-crossing system for class A in [Sen, (3.13), (4.7)–(4.11), (4.15)–(4.16)](https://arxiv.org/pdf/1203.4889#page=18), with the qualifications about transport in §4 below.

Use $`n\ge3`$ labelled, nonzero two-vectors $`q_i`$ with $`\sum_i q_i=0`$. Write $`q_A=\sum_{i\in A}q_i`$ and $`[A,B]=\det(q_A,q_B)`$. Require

```math
[A,B]\ne0 \quad\text{for every partition into three nonempty sets } A,B,C.
\tag{1}
```

This excludes a zero proper subset sum and all the tree degeneracies used below. It allows nonprimitive vectors and **both** signs of horizontal momentum. The gravity calculation allows real vectors. Index comparisons use integral vectors. In coordinates $`q_i=(N_i,n_i)`$ the GLMS brackets are $`-\mu[i,j]`$, $`\mu=\sqrt{2}/(R_-R_9)`$. A common reversal of determinant sign leaves the recursion unchanged. A common scale $`\mu>0`$ contributes $`\mu^{n-2}`$. Below $`G(q)`$ denotes the gravity number with unit determinant scale. All formulas concern generic chambers, with no prescription for distributions on their boundaries.

### Proposed comparison

There is a single nonnegative integer $`D(q)`$ for integral data, defined by a trivalent tree count below. Then

**Gravity identity.** $`G(q)=D(q)`$ throughout (1), for any number of legs and any choice of root. This is a finite combinatorial statement, independent of the index discussion.

**Index identity conditional on Sen transport.** In the radial junction chamber the rational index, with $`z=e^\nu`$, has expansion

```math
\overline B_2(\gamma;e^\nu)=\sigma(q)D(q)\nu^{2(n-1)}+O(\nu^{2n}),\qquad
   \sigma(q)=(-1)^{n+\sum_i f(q_i)},\quad f(a,b)=ab+a+b\bmod 2 .
   \tag{2}
```

Here $`\gamma`$ assigns $`q_i`$ to brane $`i`$. If each external vector is primitive, $`\sigma=+1`$ and the ordinary and rational indices agree for this charge. Internal sums need no coprimality in (2).

**Physical interpretation.** With primitive external states the proposed index coefficient therefore matches $`\mu^{2-n}M^{\rm grav}_n`$ also beyond the special comb chamber. Inferring a Matrix scattering amplitude still requires GLMS's dictionary (4.13). In particular one needs the open/closed channel identification, applicability of four-dimensional wall crossing to the $`1+1`$ dimensional limit and the external-state normalization. Extending any one-incoming derivation to several incoming states requires the corresponding physical crossing or separate boundary calculation. Only the index and gravity sides are compared here. These are special half-collinear, analytically continued or split-signature data. They give no generic eleven-dimensional real-time S-matrix.

## 2. The geometry

Consider abstract unrooted trivalent trees with the ends labelled by the $`q_i`$. Edges point toward a set $`A`$ of ends with direction $`q_A`$, with a **positive** length parameter multiplying this vector. The opposite orientation uses $`-q_A`$. At a vertex the outgoing directions sum to zero. Crossings in the plane impose no identification. Prescribe a real moment $`m_i`$ on each end, so its line is $`[q_i,x]=m_i`$, using the same determinant for vectors and points. Require $`\sum_i m_i=0`$. Balance implies every edge line toward $`A`$ has moment $`m_A=\sum_{i\in A}m_i`$. Two lines fix the vertex

```math
x_{A,B}=\frac{m_A q_B-m_B q_A}{[A,B]} .
```

Thus a tree has at most one realization. For generic moments no internal edge has zero length. Count each realized tree with multiplicity

```math
w(T)=\prod_v |[A_v,B_v]| ,
\tag{3}
```

using any two branches at each trivalent vertex. There is no automorphism divisor with distinct labels. $`D(q)`$ is this sum with unbounded ends. This is the planar tropical moment problem, with classical vertex multiplicity. See [Blomme §1.2](https://arxiv.org/pdf/2010.05777#page=3) for background and the link to Mikhalkin, tropical vertex groups and refinements. The next proof establishes the required invariance directly.

We also need a clipped version in which each end stops at a labelled point $`p_i`$ on its line and the distance from its vertex to $`p_i`$ along $`q_i`$ must be positive. Denote the resulting count by $`D(q;p)`$. For $`p_i=x_0+c_i q_i`$, $`c_i>0`$, every vertex in the signed line construction is $`x_0`$. Small generic perturbations of the positions keeping $`\sum_i[q_i,p_i]=0`$ preserve all the exterior inequalities for all the finitely many types. Thus near this radial arrangement $`D(q;p)=D(q)`$. A many-valent meeting at the exact center is evaluated by generic nearby resolution.

## 3. From the gravity recursion to the unbounded count

Omit the last end and call the remaining label set $`S`$. Write $`K=q_S=-q_n`$. For $`i\in S`$ put $`r_i=[q_i,K]`$. On real coordinates $`b_i`$, $`\sum_{i\in S}b_i=0`$, define the following piecewise constant function

```math
C_S(b)=\sum_{T\ {\rm Cayley\ on}\ S}
 \prod_{uv\in T}|[u,v]|\,{\bf1}\{b_{A_{uv}}/[u,v]>0\}.
\tag{4}
```

Here $`A_{uv}`$ is the component containing $`u`$ after cutting $`uv`$, and $`b_A=\sum_{i\in A} b_i`$. Reversing the edge gives the same test. $`C`$ on a singleton is one. For nonsingletons, as $`t`$ goes from $`-\infty`$ to $`+\infty`$, $`C_S(b+tr)`$ goes from the retarded $`V_S`$ in (B7) to the advanced $`\bar V_S`$. Indeed $`r_A=[A,S\setminus A]`$. The same construction works on blocks with summed charges and coordinates.

**Cut computation.** For generic $`b`$ the line meets each unordered cut wall at a distinct $`t`$, since the subset functionals on the sum-zero hyperplane are proportional only for equal or complementary cuts. At $`c=b+tr`$ with $`c_A=0`$, $`B=S\setminus A`$, the jump is

```math
\Delta C_S=|[A,B]|\, C_A(c|_A) C_B(c|_B).
\tag{5}
```

Choose any two smaller trees and add an edge from $`u\in A`$ to $`v\in B`$. On the wall every inherited flow test agrees with the smaller one, since attaching a whole other component changes the tested sum by zero. The changed edge contributes $`\mathrm{sgn}\,([A,B])[u,v]`$ to the jump. Summing over all choices of $`u,v`$ gives $`|[A,B]|`$. This single use of determinant bilinearity is essential. Applying absolute values before summing the signed jumps gives a wrong answer.

Now set $`h_{\{i\}}=1`$ and use the preamplitude recursion

```math
h_S=-\sum_{|\pi|\ge2}V_{\pi}\prod_{U\in\pi}h_U,\qquad
 H_S(b)=\sum_{\pi} C_\pi(b_\pi)\prod_{U\in\pi}h_U .
\tag{6}
```

All partitions here are unordered. $`b_\pi`$ has coordinates $`b_U`$ and each block carries $`q_U`$. This is exactly the subtraction in (B11) at all vertices except the root. For $`|S|>1`$ the initial value of $`H_S`$ is zero. Its final value is $`\sum_{|\pi|\ge2}(\bar V_\pi-V_\pi)\prod h_U`$, the stripped on-shell gravity formula (B11). On the wall for $`A|B`$, only partitions refining that cut can jump. Applying (5) at block level and summing over the two independent partitions gives

```math
\Delta H_S=|[A,B]|\,H_A(c|_A)H_B(c|_B).
\tag{7}
```

Thus $`H_S`$ is nonnegative by induction even when individual terms in (6) have large opposite signs.

**Tree interpretation of the full function.** Given child moments $`m_i`$ and a point $`x`$ on the parent line $`[K,x]=m_S`$, set $`b_i=m_i-[q_i,x]`$. Let the parent end terminate at $`x`$ in direction $`-K`$, with all child ends unbounded. For a singleton count the straight ray once. For a split $`A|B`$ the first vertex must be $`y=x+\ell K`$ where

```math
\ell=b_A/[A,B],\qquad c_i=b_i-\ell r_i=m_i-[q_i,y].
```

It is allowed exactly for $`\ell>0`$. The two descendants are problems of the same type at $`y`$. Starting at negative infinity on the line through $`b`$ in direction $`r`$ and stopping at $`b`$ sums precisely the jumps (7) with $`\ell>0`$. This proves by induction that $`H_S(b)`$ is the count with this one clipped end. Moving $`x`$ to $`x-tK`$ for $`t\to+\infty`$ removes the last inequality. Hence $`G(q)=D(q)`$, independent of generic moments, and the root can be chosen arbitrarily. No exchange of distributional limits is needed once (B11) is taken as input.

The local consequence needed later is that an ordinary four-valent degeneration preserves total weight. Treat the four outgoing branches as four unbounded ends. All resolutions have the same feasibility for the other strictly positive lengths in a small neighborhood. Apply the result just proved for four ends and multiply by the common branch weights. Condition (1) descends to the grouped directions. Coincident changes in disjoint tree types can be checked one at a time in this way.

## 4. Which part of wall crossing survives?

Use the [Sen conventions](https://arxiv.org/pdf/1203.4889#page=18) with charge at each brane written $`q=(P,Q)`$, magnetic first. For axion-dilaton $`\tau=i`$, $`P\bar\tau+Q=-i(P+iQ)`$. Dropping a common phase, the central charge and pairing are

```math
Z_\gamma=\sum_i\overline{p_i}\,q_i,\qquad
 \langle\alpha,\beta\rangle=-\sum_i[\alpha_i,\beta_i].
\tag{8}
```

Complex numbers represent oriented Euclidean vectors. For general constant $`\mathrm{Im}\,\tau>0`$, first apply the common orientation-preserving real map to the charge plane corresponding to $`(P\bar\tau+Q)/\sqrt{\mathrm{Im}\,\tau}`$, of determinant one. Use these mapped vectors for geometry. This leaves all determinant weights unchanged. The mod-two function in (2) always uses the integral coordinates.

**Input to this step.** Assume the collinear initial data of Sen, and that changes along generic paths are exhausted by the ordered exponential identity (4.11) on aligned positive rays. As usual one needs this to make sense coefficient by coefficient, or to be applied at finite mass cutoff followed by stabilization of the coefficients in question. No assertion about a full infinite product in a dense set of phases is used. The following is also a construction purely in the leading filtered system. Its recursion for any fixed target is finite. To identify this formal answer with a physical index one must exclude additional sources, including continuum contributions at threshold.

Grade by $`u=\nu^2`$. Write $`s(\gamma)`$ for the number of branes where the **pair** of charges is nonzero. The initial ordinary seed on two branes is $`h(\nu)=e^\nu+e^{-\nu}-2`$ for a primitive stretched string. There is no ordinary single-particle seed for a strict multiple. With Sen's rational convention

```math
\bar B(\gamma;\nu)=\sum_{d\mid\gamma}d^{-2}B(\gamma/d;d\nu)
\tag{9}
```

the seed for a multiple $`d`$ is $`d^{-2}h(d\nu)=u+O(u^2)`$. All other nonzero charges initially have zero index. The zero lattice element is omitted. Thus every log coefficient has order at least $`s(\gamma)-1`$.

**Why this filtration is preserved.** A nonzero bracket requires a shared brane by (8). Thus

```math
s(\alpha+\beta)-1\le s(\alpha)+s(\beta)-2.
```

Equality requires exactly one brane in common and no site disappearing. Every rearrangement of ray exponentials changes log coefficients by Lie words, so preserves the order bound. This can also be seen one degree at a time by taking a logarithm on each side. The new degree enters linearly, with every remaining term a bracket in smaller degrees. The Lie algebra is (4.10), with bracket coefficient $`(-1)^{\langle\alpha,\beta\rangle}\langle\alpha,\beta\rangle`$.

Consequently, contributing words in degree $`s-1`$ glue supports at a single site at every merge. The original pair seeds would form a spanning tree on the support. No extra branes with compensating charges can occur. In particular the proposed rule does not require excluding face excitations by hand. Terms requiring more seeds have higher order, and different microscopic configurations with the same index data need never be identified separately.

**Reduction to two factors even on a nonprimitive wall.** At an ordinary alignment the aligned charges lie in a real plane in charge space. A nonzero nested bracket with equality at every merge has **linearly independent** inputs. For a proof by induction, the input lists for the two child words are separately independent. Their spans intersect trivially, since a balanced charge supported at their sole common brane vanishes. Thus three or more inputs cannot contribute to the leading jump on a generic wall. A repeated or parallel input cannot evade this test. The leading discontinuity for the target is therefore a sum of single commutators of rational coefficients. This use of the full KS identity is necessary even when the primitive jump happens to give the same number.

For each possible common brane $`j`$ and split of the remaining labels $`A|B`$, the two child charge assignments are forced. On $`A`$ and $`B`$ they retain the parent charges, and at $`j`$ they have $`-q_A`$ and $`-q_B`$ respectively. Call them $`\alpha,\beta`$. Their pairing is $`k=-[A,B]`$. At a generic point of this wall they are the only unordered decomposition of this kind. Indeed a second such decomposition in the same two-plane would use vectors $`a\alpha+b\beta`$ and $`(1-a)\alpha+(1-b)\beta`$. The first is nonzero on all $`n`$ sites whenever $`ab\ne0`$, by (1) at $`j`$, impossible for a proper child. This forces the original pair up to exchange. The real condition of alignment is linear after a common rotation of the positions making $`Z_\gamma`$ positive real. Any further alignment independent of those two charges then gives an independent real equation by (8). Thus one may avoid it by a generic path. Only finitely many candidate leading splits exist, and children inherit (1) by grouping labels.

Let $`L(\gamma)`$ denote the leading coefficient $`[u^{s-1}]\bar B(\gamma)`$. With $`-`$ the side $`k\mathrm{Im}\,(Z_\alpha\bar Z_\beta)>0`$, the second-order part of the ordered identity gives

```math
L^-(\gamma)-L^+(\gamma)=(-1)^{k+1}|k|\,L(\alpha)L(\beta).
\tag{10}
```

This follows by reversing the order of the two factors in decreasing phase and compensating the difference of the two products at bracket order. It agrees with (4.16) in the primitive case. Actual jumps require alignment on the **same** ray. The child coefficients are constant through a generic such crossing at this order.

Divide each $`L`$ by $`\sigma`$ in (2), using its own support size. The seed sign is $`+1`$ even for a multiple, and
$`f(v+w)-f(v)-f(w)=[v,w]\pmod2`$.
The two child supports have total size $`n+1`$, so $`\sigma(\alpha)\sigma(\beta)/\sigma(\gamma)=(-1)^{1+k}`$. The normalized jump has coefficient simply $`|k|`$.

## 5. Why the clipped trees solve the same initial value problem

Choose the global rotation of the brane plane so that $`Z_\gamma`$ is positive real. The condition on the imaginary part is precisely $`\sum_i m_i=0`$ for $`m_i=[q_i,p_i]`$. The real part is positive automatically for a positive tree, since summing over links by balance gives $`\sum_e \ell_e |q_e|^2`$ in the length parameters used here.

Work by induction on the support, starting with two branes, for which the clipped segment in this frame exists and has weight one. At a generic collinear starting configuration with $`n>2`$, the count is zero. For instance take distinct real $`d_i`$, $`v=\sum_i d_i q_i`$, $`p_i=d_i v`$ with $`v`$ generic. Every trivalent vertex is a positive weighted average of its neighbors by balance, with weights inverse to the incident length parameters. The perpendicular coordinate must therefore be constant by the maximum principle. This is impossible for nonparallel directions. One can choose $`v`$ parallel to no proper cut direction, so the same zero holds just off this starting point, by contracting any zero lengths in a hypothetical limiting tree.

Now move to the desired generic positions. In the calibrated frame one works in a real linear hyperplane with the open inequality $`\mathrm{Re}\,Z_\gamma>0`$. Avoid brane collisions. Generic piecewise linear paths suffice for the finite leading system. For any given type, the signed lengths and one vertex position are independent linear coordinates on the hyperplane. Indeed the tree constructs the positions from those data, and the line intersections reconstruct them back. Thus two different edges of one type do not vanish together at a generic crossing.

* An internal zero length changes only the resolution of a four-valent vertex. Its net jump vanishes by §3.
* For a zero terminal length at $`j`$ let $`x`$ be its vertex and write $`p_j=x+\ell q_j`$, with $`\ell`$ **signed**. The other two branches have charges $`q_A,q_B`$. Since $`[q_A,x]=m_A`$,

```math
\mathrm{Im}\, Z_\alpha=-m_A+[q_A,p_j]=-\ell[A,B],\qquad
  k\mathrm{Im}\,(Z_\alpha\bar Z_\beta)=\ell[A,B]^2\mathrm{Re}\, Z_\gamma.
  \tag{11}
```

  On the wall the clipped children are precisely trees for the two assignments of §4 with shared endpoint $`p_j=x`$. Their positive lengths imply positive real child central charges. Thus anti-alignment cannot contribute. Conversely, on same-ray alignment every such pair glues uniquely to a tree at zero terminal length, which is feasible on the $`-`$ side by (11). The new vertex contributes $`|[A,B]|`$. If either child has no tree, the jump is zero. The part of the count already present on both sides need not vanish.

Therefore the normalized coefficient and the clipped count have identical initial values and jumps by induction. This proves (2) within the stated transport assumptions. The reasoning compares **changes of brane positions at fixed charges**. The separate changes of the answer as functions of the charges are accounted for by (4)–(7). These two uses of chamber structure should not be conflated.

## 6. What arithmetic survives?

The twist only sees parity. For $`\mathbb Z^2`$, $`f(v)`$ is one exactly when $`v`$ is nonzero modulo two. Hence $`\sigma=(-1)^{\#\{i:q_i\in2\mathbb Z^2\}}`$. This is invariant under integral unimodular changes of frame. It is positive for primitive external legs even if an intermediate cut is even. Assuming all possible internal sums primitive would discard many perfectly good tests. For example, among four primitive legs at least two agree modulo two.

For $`g=\gcd_i\gcd(P_i,Q_i)=1`$, (9) gives the ordinary answer even when individual legs are nonprimitive. As a check, [Sen §5.3, Fig. 15 and (5.15)](https://arxiv.org/pdf/1203.4889#page=29) uses $`(2,0),(3,15),(-5,-15)`$. The two-body term has determinant $`30`$ and exactly one even leg. The coefficient is $`-30`$ in these conventions. The other terms of the KS expansion start higher. An individual nonprimitive leg can still lack the isolated external state needed for the amplitude dictionary.

For $`g>1`$, **as a formal implication only** of the rational convention and transport for this entire tower of multiples, Möbius inversion yields

```math
[\nu^{2(n-1)}]B(\gamma;\nu)
 =\sum_{d\mid g}\mu_{\rm Mob}(d)d^{2(n-2)}
 [\nu^{2(n-1)}]\bar B(\gamma/d;\nu)
 = D(q)\sum_{d\mid g}\mu_{\rm Mob}(d)\sigma(q/d).
\tag{12}
```

The power cancels by homogeneity of the determinant product. This power of $`d`$ agrees for three ends with the $`K=3`$ specialization of [Alexandrov–Nampuri (3.36)](https://arxiv.org/pdf/2009.01172#page=17) in a different BPS setting. The formal coefficient vanishes for $`g`$ with any odd prime factor or $`4\mid g`$. For $`g=2`$ the multiplier is $`\sigma(q)-\sigma(q/2)`$.

**Stress test of the convention.** Twice $`((1,0),(0,1),(-1,-1))`$ has rational leading value $`-4`$ and formal inverted value $`-8`$. Reading [Sen (4.4)–(4.5)](https://arxiv.org/pdf/1203.4889#page=16) literally as an ordinary $`B_6`$ also at divisible total charge would give $`-4`$. With (3.11) identifying $`B_6`$ with the ordinary fourth-order coefficient these two readings would disagree. The distinction is on the **left** of the wall formula. Rationalization of the two constituents alone does not settle which total index is measured. See also [Sen's macroscopic derivation, (20)](https://arxiv.org/pdf/0803.3857#page=10). Thus do not adopt (12) as a physical prediction without settling the threshold convention. This issue does not enter primitive external comparisons. On every leading split of such a comparison each child retains at least one original primitive leg at the first split. Deeper recursive children may lose that property, so one still uses the **rational** rule for them.

[Back to the collection](../README.md)
