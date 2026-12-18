# From bounded matrix energy to an integral cycle

**Proof draft 3 of 4** · [Overview](README.md) · [Previous step](weak-current.md)

## 1. No surface as input

For $`N\to\infty`$ use $`d\ge3`$ fixed, usually nine, and put

```math
 \tau=N^{-1}\mathrm{Tr},\quad C_{ij}=N[X_i,X_j]/i,\qquad
 \mathcal V_N=\frac12\sum_{i \lt j}\tau C_{ij}^2 .
```

Assume

```math
 \sup_N\left(\sum_i\tau X_i^2+\mathcal V_N\right) \lt \infty . \tag{1}
```

In these units $`\mathcal V_N=N V(X)`$ with $`V(X)=\tfrac12\sum_{i \lt j}\mathrm{Tr}\,([X_i,X_j]^*[X_i,X_j])`$. This is a strong bound on the **potential**, independent of whether the full interacting quantum energy is small.

Record the two tensors, using a real wave vector $`k`$,

```math
 m_N(k)=\tau e^{ik\cdot X},\qquad
 t_{N,ij}(k)=2\pi\tau(C_{ij} e^{ik\cdot X}). \tag{2}
```

Both are observable from a tuple up to simultaneous conjugation. The factor $`2\pi`$ matches $`\int_\Sigma\omega=2\pi`$ and $`N[X_i,X_j]/i\sim\{x_i,x_j\}`$. For a finite sum of plane waves, $`W_X`$ is the linear extension of $`e^{ik\cdot x}\mapsto e^{ik\cdot X}`$. This agrees with the Fourier convention in [the weak comparison](weak-current.md) for smooth tests, interpreted by integration. After subsequence extraction the transforms converge locally uniformly to those of a probability measure $`\mu`$ and an alternating tensor-valued finite measure $`T`$. Furthermore

```math
 \partial T=0,\qquad T=v\,\mu,\qquad
 \frac1{8\pi^2}\int\sum_{i \lt j}|v_{ij}|^2\,d\mu
 \le\liminf \mathcal V_N .\tag{3}
```

All lower limits below are taken along the converging subsequence.

**Proof of the measure claims.** The transforms are uniformly bounded. Duhamel's identity gives equicontinuity using the normalized Frobenius norm of $`X`$, also for the second transform by Cauchy–Schwarz. Extract on compact balls. The commutator norms in (1) give the approximate product rule

```math
 \|e^{ik\cdot X}e^{il\cdot X}-e^{i(k+l)\cdot X}\|_2
 \le C |k||l|/N .
```

Indeed differentiate the interpolating product of unitaries and integrate a single commutator. Here and below $`\|\cdot\|_2`$ is normalized Frobenius. For any finite sum of plane waves $`p`$, the limits of $`\tau W_X(p)^* W_X(p)`$ thus agree with the limiting functional on $`|p|^2`$. Positivity and continuity at zero give a probability by Bochner's theorem. Its second moment is bounded by (1), using $`2(1-\cos s)/s^2\le1`$ in each axis and Fatou. Applying Cauchy–Schwarz over all antisymmetric components, with one copy of each increasing pair, gives

```math
 \left|2\pi\sum_{i \lt j}\tau C_{ij}W_X(p_{ij})\right|^2
 \le 8\pi^2\mathcal V_N \sum_{i \lt j}\tau W_X(p_{ij})^*W_X(p_{ij}) .
```

The limit extends to $`L^2(\mu)`$ by density of finite plane sums, since a finite measure vanishing on them has zero Fourier transform. This proves (3) by the Hilbert space representation theorem, with reality by adjunction. The current acts on two-forms by integrating their increasing components against these measures. It has finite mass even before any simplicity of the density, by equivalence of norms in fixed dimension. The exact identity $`\sum_i k_i t_{N,ij}=0`$ follows by commuting $`k\cdot X`$ through the exponential under the trace. Fourier inversion gives the zero boundary, so this is a normal current.

## 2. Project onto any three directions

Choose any ordered orthonormal triple and let $`\pi`$ be projection onto the corresponding three coordinates. Write $`A=\pi X`$. Its matrix area $`\mathcal A`$ in [the volume bound](index-estimate.md) is bounded uniformly by $`\sqrt{2\mathcal V_N}`$ since the projected bivector contraction has norm at most one. In particular $`f^2=\sum_{\rm cyclic}\|[A_i,A_j]\|_F^2=O(1/N)`$ in ordinary Frobenius norm. The three-dimensional indices $`I_A`$ are precompact in $`L^1_{\rm loc}`$.

To prove this last point, approximate them on every bounded region by the functions $`\mathcal P_m`$ of [the volume proof, (8)](index-estimate.md) with error at most $`C(N^{-1/4}+\sqrt m)`$ in $`L^1`$. For each fixed $`m>0`$, those approximants are uniformly bounded and Lipschitz in the center. Explicitly they have the form

```math
 \frac2\pi\int_m^\infty\sum_{\rm cyclic}
 \tau\left[G_t(A_k-a_k I)G_t\ N[A_i,A_j]/i\right]dt .
```

The operator bounds for the kernel and its derivative are $`t^{-3}`$ and $`C t^{-4}`$ respectively, by $`G_t\le t^{-2}I`$, $`\|(A_j-a_j I)G_t\|\le t^{-1}`$ and $`\partial_{a_j}G_t=2G_t(A_j-a_j I)G_t`$. Extract first on compact balls at a sequence $`m\downarrow0`$, then use the error estimate to obtain an $`L^1`$ Cauchy subsequence on each ball. A limit $`w_\pi`$ is integer-valued almost everywhere, and globally integrable by the uniform total volume bound and Fatou.

For any compactly supported smooth vector $`b`$ on three-space, identify it with the two-form $`\iota_b(dy_1\wedge dy_2\wedge dy_3)`$. Then

```math
 (\pi_\#T)(\iota_b\,dy_{123})=\int_{\mathbb R^3} w_\pi\,\mathrm{div}\, b\,d^3y.\tag{4}
```

Indeed [the current comparison (1)](weak-current.md) has error $`O_b(N^{-1/2})`$. Its trace side converges to the left side of (4) by the Fourier convergence in (2) tested on the three-dimensional frequency plane. This avoids any assumption that the ambient projection is proper on an unbounded support. Finite measure and bounded derivative of the linear map also allow this pushforward directly. The integrable solution to (4) is unique since two solutions have zero distributional gradient of their difference, hence differ only by a constant. Thus the entire projected sequence converges locally in $`L^1`$ along the original transform subsequence. There is no uncountable diagonal extraction. The argument applies separately for **every** fixed triple to the same limiting current.

Equation (4) identifies the projected current with the boundary of the integer filling of multiplicity $`w_\pi`$. In particular $`w_\pi`$ has bounded variation since the distributional gradient is a finite vector measure. This is the point where integrality enters. Positivity of the trace alone would not imply it.

## 3. Lift integrality without assuming tangent planes

Fix any projection $`P`$ onto a two-plane, in oriented coordinates $`y_1,y_2`$. Write $`z`$ for the orthogonal complement. Almost all slices $`\nu_y=\langle T,P,y\rangle`$ are finite signed measures on the fiber by the slicing theorem for normal currents. Equivalently these give the disintegration of the component of $`T`$ on $`dy_1\wedge dy_2`$ against Lebesgue $`dy`$. For every unit $`u`$ in the complement take $`\pi=(P,u\cdot z)`$ in (4). Testing against $`b=(0,0,\varphi)`$ gives for almost every $`y`$

```math
 (u\cdot z)_\#\nu_y=-\partial_t w_\pi(y,t) .\tag{5}
```

Here the right side is the distributional derivative in one dimension with the indicated sign. One can first test products of a function of $`y`$ and a countable dense family of tests of $`t`$ to justify the common exceptional set for that direction. The function in $`t`$ is integer-valued almost everywhere and integrable. Its derivative is a finite measure by (5), so it is of bounded variation on the line. Every nonzero change of its integer value costs at least one unit of variation. Taking a right-continuous representative shows it is a step function with finitely many jumps. Thus for each direction the pushed measure is integer atomic for almost all $`y`$.

For completeness, a finite signed measure $`\nu`$ on a Euclidean space whose projections onto almost all lines are integer atomic must itself be integer atomic. Separate the countable atoms from the diffuse part. Almost all lines distinguish all the atoms, by countability. For the total variation $`\lambda`$ of the diffuse part, Fubini gives

```math
 \int\!\iint {\bf1}_{u\cdot z=u\cdot z'}\,d\lambda(z)d\lambda(z')\,du=0 .
```

The diagonal has zero product mass and the orthogonal directions for each other pair are null. Hence the diffuse pushforward is diffuse for almost every direction. It must vanish for those directions, and all original atoms must have integer weights. Continuity of the Fourier transform on a dense union of lines forces the diffuse part to vanish. In a one-dimensional complement no projection argument is necessary.

Apply this observation to the slices by Fubini in $`y,u`$. The property being tested is measurable. For example, the set of sums of at most $`m`$ signed unit atoms on the line is compact in the vague topology by allowing each atom to escape to the one-point compactification and contribute zero there. Take the countable union over $`m`$. The pushed slice is measurable against a countable separating collection of tests by the measurable family of finite measures. Thus almost every slice by the fixed $`P`$ is a finite sum of integer atoms. This holds for each two-plane projection. [The rectifiable slices theorem](https://www.numdam.org/item/ASNSP_2002_5_1_4_905_0/) now proves integer multiplicity rectifiability of $`T`$. With zero boundary and finite mass, $`T`$ is an integral cycle.

## 4. Cost of the recovered object

For a rectifiable current the density is simple at mass-almost every point. Its Euclidean exterior norm therefore equals the mass norm. From (3) and $`\mu(\mathbb R^d)=1`$,

```math
 \boxed{\displaystyle \liminf N V(X)\ \ge\ \frac{\mathbf M(T)^2}{8\pi^2}.} \tag{6}
```

The mass $`\mathbf M`$ counts geometric area with absolute integer multiplicities *after* oriented cancellation. If equality holds for nonzero $`T`$ the trace probability is its normalized mass measure by equality in Cauchy–Schwarz. Commuting diagonal sequences demonstrate the other extreme. They can have an arbitrary bounded-support limiting trace probability with zero current. Direct sums with transpose blocks can carry large cancelling current contributions. Thus this is an oriented description and does not force the trace law alone to live on a surface.

[The recovery construction](recovery.md) addresses sharpness for compactly supported records.
