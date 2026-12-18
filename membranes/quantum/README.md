# Quantum preparation of membrane records

**Proposed upper bound.** Consider a single position measurement in flat $`U(N)`$ BFSS. The measured quantities at $`Y=X/\Lambda`$ are the [scalar trace and oriented Fourier current](../README.md) on a countable list containing all rational wave vectors. The goal is to prepare a specified law of these records by pure gauge singlets. Assume

```math
b_N=N^2/\Lambda^3\to0. \tag{1}
```

For each outcome let $`\mu`$ be a compactly supported probability and $`T`$ a compactly supported closed integral two-current in $`\mathbb R^9`$ with $`\|T\|\ll\mu`$. Assume finite mean second moment and finite mean cost in (2). The proposed preparation converges in law with bounded rescaled second moments and satisfies

```math
\limsup_{N\to\infty}\frac{N\langle H\rangle}{\Lambda^4}
 \le \mathbb E\,\mathcal E(\mu,T),\qquad
 \mathcal E(\mu,T)=\frac1{8\pi^2}
            \int\left(\frac{d\|T\|}{d\mu}\right)^2d\mu . \tag{2}
```

Use the flat [singlet Hamiltonian](../../waves/README.md#4-a-second-derivation-from-the-matrix-square), with kinetic term $`-\Delta_X/2`$, $`V(X)=\frac12\sum_{i \lt j}\mathrm{Tr}([X_i,X_j]/i)^2`$ and the Yukawa term of §4. Thus $`NV(A)`$ is the static cost at a deterministic tuple $`A`$. The trial states below use a spin polarization that varies with position to offset a large part of the kinetic and potential energy.

[The round sphere](sphere.md) gives a simpler calculation and some lemmas used below. Sections 1–5 construct the general trial state. Section 6 first gives a bound with a logarithmic loss. [The paired estimate](paired.md) replaces that step to obtain (1). Section 7 passes to general laws. This draft concerns preparation at growing physical length. It supplies neither a matching quantum lower bound here nor a claim of dynamical stability.

[Rotation checks](../../checks/rotations.py) · [Torus checks](../../checks/torus.py)

## 1. A fixed smooth approximation

First take a finite disjoint union of closed oriented smooth surfaces $`S`$ smoothly embedded as $`x:S\to\mathbb R^9`$, with smooth positive parameter probability $`\alpha`$. Use the [surface quantization and block allocation](../recovery.md#1-smooth-parameterized-surfaces-and-block-allocation) to choose $`A_i`$ quantizing $`x_i`$ at total rank $`N`$. Each component of weight $`p_l`$ receives $`n_l=Np_l+O(1)`$ colors, $`\sum n_l=N`$, and area form $`2\pi\alpha_l/p_l`$. Constants in the proof may depend on this fixed smooth problem. Write $`h=1/N`$.

Use ordinary positive Toeplitz compression on each component. A compatible complex structure, a degree-one positive line with curvature equal to the area form divided by $`i`$, and level $`m_l=n_l+g_l-1`$ for genus $`g_l`$ suffice by Riemann–Roch for large $`n_l`$. Transpose as needed to match the commutator sign. No second-order accuracy of the matrix bracket is required. We use the standard facts below, for example [Ma–Marinescu, Theorems 0.1 and 0.3](https://arxiv.org/pdf/1009.4405#page=3).

* The map $`Q`$ is unital and completely positive (the scalar domain is commutative), with operator norm product error $`O(h)`$ for fixed smooth symbols. Each commutator divided by $`i`$ is the Toeplitz operator of the matched Poisson bracket divided by its own level plus $`O(h^2)`$. These bounds use finitely many symbol derivatives. The density of $`\mathrm{Tr}\, Q`$ is bounded by $`CN`$ with respect to $`\alpha`$, and its normalized measure tends to $`\alpha`$ by the diagonal kernel expansion.
* Thus $`\max_i\|A_i\|\le C`$, $`\max_{ij}\|[A_i,A_j]\|\le Ch`$. The deterministic Fourier records converge to $`\mu=x_\#\alpha`$, $`T=x_\#[S]`$, and $`NV(A)`$ tends to the energy in (2) by the area formula. The sign convention is the one in [the surface construction](../recovery.md).
* For a fixed smooth compact symbol $`f`$ on $`\mathbb R^9`$, its Weyl evaluation on $`A`$ differs from $`Q(f\circ x)`$ by $`O(h)`$ in operator norm. Differentiate the interpolation between $`Q(e^{is\xi\cdot x})`$ and $`e^{is\xi\cdot A}`$, using the product error with one fixed symbol and polynomial dependence on $`\xi`$, then integrate against the rapidly decreasing Fourier transform. The same proof applies on two copies, left and right, by tensoring the two compressions.

## 2. Two endpoints and a positive comparison

Use all Hermitian matrices as a real Hilbert space, including the scalar direction. Its complexification is the space of all matrices with the Frobenius inner product, equivalently $`\mathbb C^N\otimes\overline{\mathbb C^N}`$. Put $`D_i=[A_i,\cdot]/i`$, $`D=(D_i)_{i\le9}`$ as a column, $`L=D^*D`$. Write $`Q_2`$ for the product of the positive compressions $`Q`$ and its conjugate on the second factor. Write $`x,x'`$ for the coordinates of the two points. Left multiplication by $`A_i`$ and right multiplication by $`A_i`$ are the two coordinate compressions. In particular

```math
L=Q_2(|x-x'|^2)+O_{\rm op}(h),\qquad
 B=(L+c h)^{1/2},
```

where a sufficiently large **fixed** $`c`$ gives $`B^2\ge Q_2(|x-x'|^2+h)`$. No distinctness of the $`A_i`$ eigenvalues is required.

Write $`\mathrm{Tr}\,_2`$ for partial trace over the second endpoint and $`\mathrm{tr}\,_c`$ for the full trace on color matrix space. The bounds needed are

```math
\|\mathrm{Tr}\,_2 B^{-1}\|\le C N,\qquad
 \|\mathrm{Tr}\,_2 B^{-2}\|\le C N\log(2+N).
\tag{3}
```

The same holds on exchanging endpoints. Indeed, for $`a=1/2,1`$,

```math
(B^2)^{-a}\le Q_2((|x-x'|^2+h)^{-a}).
```

For $`a=1`$ this follows by inverse order and compression of a positive multiplication operator, using the Schur complement for its inverse. Apply the same argument after adding a positive scalar and integrate the inverse resolvents to get $`a=1/2`$. In particular there is no need for a symbol remainder uniform in derivatives of the singular function. Under the partial trace, the other variable integrates against the kernel density bounded by $`C N`$. On a fixed smooth compact embedded two-surface the $`\alpha`$ measure of a ball of radius $`r\le1`$ is at most $`C r^2`$, uniformly in its center. This follows by finitely many smooth graph charts with bounded densities. Dyadic annuli give (3), including the logarithm at exponent one.

Choose independent centered Gaussian $`\mathfrak u(N)`$ coordinates $`Z_i`$ in Hermitian convention with covariance $`(2\Lambda B)^{-1}`$. For any centered Hermitian Gaussian $`Z`$ of covariance at most $`C\Lambda^{-1}B^{-1}`$, the partial trace of the covariance equals $`\mathbb E Z^2`$ by vectorization. Hence $`\|\mathbb E Z^2\|\le C N/\Lambda`$. The argument of [the sphere proof §2](sphere.md#2-three-elementary-spectra-and-a-gaussian) gives

```math
\mathbb E\mathrm{Tr}\, Z^4\le C N^3/\Lambda^2,\qquad
 \big(\mathbb E\|Z\|_{\rm op}^p\big)^{1/p}\le C_p\sqrt{N\log(2+N)/\Lambda}
\tag{4}
```

for each fixed $`p\ge1`$. In the second bound take an even trace moment at least $`\max(p,2\log(2+N))`$ and use monotonicity of power means. These estimates apply to $`Z_i`$ and to the infinitesimal color rotation in the next step.

## 3. Removing the correct amount of scalar kinetic energy

Let $`\rho`$ be the Haar average of the Gaussian position density centered at $`\Lambda A`$, as in [the sphere proof](sphere.md). In the following formulas $`B`$ on a tuple acts on each component. No commutation of $`D_i`$ with $`B`$ is assumed. Set

```math
g=B^{-2} D^* B Z,\qquad \Pi=D B^{-2}D^* .
```

Subtract the tangent $`([X_i,g]/i)_i`$ to the actual orbit at $`X=\Lambda A+Z`$, transported along with the Gaussian under color rotations. The same orthogonality of the conditional score and vanishing of odd Gaussian moments as in the sphere case give

```math
\tfrac12\int|\nabla\sqrt\rho|^2
 \le \frac{\Lambda}4\mathrm{tr}\,_{9,c}(1-\Pi)^2 B
       +\tfrac12\mathbb E\sum_i\|[Z_i,g]\|_F^2.
\tag{5}
```

The positive contraction $`\Pi`$ may have small eigenvalues, so use $`(1-\Pi)^2\le1-\Pi`$. In a basis diagonalizing $`B`$, $`D_i`$ is real skew. Therefore

```math
\mathrm{tr}\,_{9,c}\Pi B
 = \sum_{i,a,b} |(D_i)_{ab}|^2\, b_a^{-2} b_b
 \ \ge\ \mathrm{tr}\,_c B^{-1} L
 =\mathrm{tr}\,_c B-c h\mathrm{tr}\,_c B^{-1}.
\tag{6}
```

Pair $`a,b`$ with $`b,a`$. The difference has sign $`(b_a^{-2}-b_b^{-2})(b_b-b_a)\ge0`$. The first term of (5) thus costs at most $`2\Lambda\mathrm{tr}\,_c B+C\Lambda N`$ by (3).

**Covariance of $`g`$.** We need $`D^* B D\le C B^3`$. First,

```math
\sum_{i,j}\|D_jD_i v\|^2\le C\|B^2 v\|^2 .
\tag{7}
```

To see this, write the left side as $`\sum_i\langle D_i v,L D_i v\rangle`$ and commute $`L`$ through $`D_i`$. The main term is $`\|Lv\|^2`$. Each $`[D_j,D_i]`$ has norm at most $`C h`$ by the coordinate commutator bound. Expanding $`[L,D_i]`$ gives errors bounded by $`Ch(\sum\|D_j D_i v\|^2)^{1/2}\|v\|+Ch\|Dv\|^2`$ after one integration by parts in the skew matrix. Absorb half the left side and use $`B^2=L+c h`$. This proves (7) and $`D^* B^2 D\le C B^4`$. Put $`U=D B^{-1}`$, a contraction. Then $`(U^* B U)^2\le U^* B^2 U\le C B^2`$. Taking positive square roots gives the required bound. In particular

```math
\mathrm{Cov}\,(g)=\frac1{2\Lambda}B^{-2}D^* B D B^{-2}
     \le C\Lambda^{-1}B^{-1}.
```

Equation (4) and ordinary trace Cauchy–Schwarz give $`O(N^3/\Lambda^2)`$ for the remaining term of (5).

As on the sphere the potential variation has vanishing odd part and zero mean cross term with the pure Gaussian commutator. Its quadratic part is exactly $`2\Lambda\mathrm{tr}\,_c L B^{-1}\le2\Lambda\mathrm{tr}\,_c B`$ and its quartic part is $`O(N^3/\Lambda^2)`$. The scalar kinetic and total potential therefore cost at most

```math
\Lambda^4 V(A)+4\Lambda\mathrm{tr}\,_c B+C(\Lambda N+N^3/\Lambda^2).
\tag{8}
```

## 4. Why a spin rotation is needed

Let $`W(Y)`$ be the full real skew matrix of the physical Yukawa coupling on the color matrix space times the 16-dimensional spin space. With $`Y=X/\Lambda`$ the actual term is $`\Lambda(i/2)\theta^T W(Y)\theta`$. In the endpoint representation

```math
W(Y)=i\sum_i (Y_{i,L}-Y_{i,R})\gamma^i .
```

Indeed $`[Y_i,T_b]/i=f_{abc}Y_i^a T_c`$, and the row $`b`$, column $`c`$ convention in the Yukawa matrix reverses this skew operator. At the noiseless tuple

```math
W(A)^*W(A)=L\otimes I_{16}+O_{\rm op}(h).
```

The error consists of commutators, by Clifford anticommutation. Thus

```math
\mathrm{Tr}\,|W(A)|\ge16\mathrm{tr}\,_c B-C h\mathrm{tr}\,_c B^{-1}
 \ge16\mathrm{tr}\,_c B-C N .
\tag{9}
```

For instance compare ordered eigenvalues in the squared operators. The possible loss from a value $`b>0`$ after decreasing its square by at most $`C h`$ is at most $`C h/b`$, even when the smaller value is zero.

A globally smooth ground line for the ungapped $`W(Y)`$ is not available from this comparison. The sphere construction also used unused spatial axes to supply a mass and a real structure. For a general embedding we can still obtain those advantages **on the two-point space**. A common rotation of all coordinates will not in general put a surface in a five-plane. Instead use a different rotation for each pair of points, then quantize the resulting rotation.

After a fixed spatial rotation let $`y:S\to\mathbb R^5`$ be the projection of $`x`$ on the first five axes, chosen to be an embedding. For existence, project out one axis at a time while the target still has dimension at least five. The forbidden unit directions come from normalized secants of pairs of distinct points and normalized tangent directions. These are smooth images of spaces of dimensions four and three, using countably many charts away from the diagonal, and hence null in the sphere of dimension at least five. A compact injective immersion is an embedding. Extend the other four coordinates as a smooth compactly supported map $`f:\mathbb R^5\to\mathbb R^4`$ from this embedded image. Then

```math
C(y,y')=\int_0^1 df_{y'+s(y-y')}\,ds,\qquad
 x-x'=(d,Cd),\qquad d=y-y'.
```

The matrix $`C`$ is smooth and symmetric under exchange of the two points. Define $`b=(I+C^T C)^{1/2} d`$. A smooth rotation $`O(y,y')`$ sends $`(b,0)`$ to $`(d,Cd)`$. Explicitly use

```math
O=\exp \begin{pmatrix}0&-K^T\\ K&0\end{pmatrix},\qquad
 K=C\,\frac{\arctan\sqrt{C^T C}}{\sqrt{C^T C}} ,
```

with the quotient equal to one at zero. Singular value decomposition verifies it on each principal two-plane. If the skew matrix in the exponential is $`o`$, the skew spin generator $`s=\frac14\sum_{ij}o_{ij}\gamma^i\gamma^j`$ satisfies $`[s,\gamma(v)]=\gamma(ov)`$. Thus $`e^s\gamma(b,0)e^{-s}=\gamma(x-x')`$. The logarithm $`s`$ is symmetric under endpoint exchange and the five-vector $`b`$ is antisymmetric. Multiply both by a smooth symmetric compactly supported cutoff equal to one on a neighborhood of the product of the fixed projected surface with itself.

## 5. Lifting the rotation without losing a power of rank

For a symbol $`a(y,y')`$ use its Fourier integral with kernel

```math
e^{i\xi\cdot Y_{\parallel,L}}e^{i\eta\cdot Y_{\parallel,R}},
```

where $`\parallel`$ denotes the first five spatial axes. Denote this linear evaluation by $`[a]_Y`$, entrywise for the spin generator. Real scalars give self-adjoint operators on the complexified color Hilbert space. Taking the Hermitian adjoint of a color matrix as an antilinear involution interchanges the two actions and conjugates Fourier coefficients. Thus a real symmetric symbol preserves the real color space and a real antisymmetric one becomes real on that space after multiplication by $`i`$. Set

```math
S(Y)=[s]_Y,\quad U(Y)=\exp S(Y),\quad
 W'(Y)=i\sum_{l=1}^5 [b_l]_Y\gamma^l,\quad
 K_0(Y)=W'(Y)+\sqrt h\, J,\quad J=I\otimes\gamma^{789}.
```

These are real skew generators or, for $`U`$, a real orthogonal operator. The mass $`J`$ anticommutes with $`W'`$. At $`A`$ the positive compression calculus on pairs gives

```math
\|U(A)W'(A)U(A)^T-W(A)\|\le C h .
\tag{10}
```

Indeed all factors in the smooth identity have operator norm quantization errors $`O(h)`$ under finite products. For the exponential compare the evolutions for times zero through one by Duhamel with the fixed smooth symbols $`s,e^{ts}`$. The estimates hold across blocks quantized at different levels since all the finitely many levels grow proportionally to $`N`$. One can apply the ordinary single-component product estimate to tensor products of Fourier modes in the two variables, then integrate. There is no approximation of a singular rotation near coincident points.

For the derivatives of these operators the following bounds are global. If $`Y`$ varies by a Hermitian tuple $`T`$ of Frobenius norm one, then

```math
\|dS[T]\|_F+\|dW'[T]\|_F\le C\sqrt N,\qquad
 \sum_\alpha (\partial_\alpha W')^*(\partial_\alpha W')\le C N I.
\tag{11}
```

Here $`\alpha`$ runs over trace-orthonormal position directions, Frobenius norms on the left are on the spin-color space and derivatives are in **rescaled** positions. There is also a uniform Lipschitz bound in the maximum coordinate operator norm. For detail, differentiating either exponential inserts left or right multiplication by one variation between unitaries and costs one Fourier moment. Such a multiplication by $`T_i`$ has Frobenius norm $`\sqrt N\|T_i\|_F`$ on the matrix space. For a fixed insertion the sum of adjoint squares over a trace-orthonormal basis is $`N I`$ by completeness. Apply the triangle inequality to the column of operators acting on a fixed vector, then integrate. The spin dimension is fixed. Duhamel transfers the first bound to $`dU`$, and the operator Lipschitz bounds to the finite products in (10).

Choose the globally real equivariant unit ground vector $`\chi_0(Y)`$ for the bilinear of $`K_0(Y)`$ exactly as in [the sphere construction §4](sphere.md#4-a-genuine-singlet-with-a-varying-spin-state), now using $`\gamma^6`$ for the antiunitary. It anticommutes with $`\gamma^1,\ldots,\gamma^5`$ and $`\gamma^{789}`$. Define

```math
\chi(Y)=\widehat U(Y)\chi_0(Y),\qquad
 \widehat U=\exp\big(\tfrac12\theta^T S(Y)\theta\big).
```

With $`\{\theta_i,\theta_j\}=\delta_{ij}`$ the commutator of the generator with the column $`\theta`$ is $`-S\theta`$. The lifted vector therefore belongs to the ground line for $`K=U K_0 U^T`$. The explicit exponential avoids choosing local signs of the spin lift. Conjugation covariance of the endpoint actions implies equivariance of this entire vector. The state $`\sqrt{\rho(X)}\chi(X/\Lambda)`$ is a pure physical singlet. Even if the lift has a nonzero phase derivative, the scalar kinetic cross term vanishes because $`\mathrm{Re}\,\langle\chi,d\chi\rangle=0`$.

There are **two** costs in differentiating the lift. Write $`A_\alpha=U^T\partial_\alpha U`$, so the corresponding fermion generator is $`\theta^T A_\alpha\theta/2`$ by differentiating the exponential representation.

* Its variance on the vacuum $`\chi_0`$ is bounded by $`C\|A_\alpha\|_F^2`$ by expansion into pair creators, as in the proof of (7) for the sphere but without an energy denominator. The sum is $`O(N^3)`$ by (11) in $`9N^2`$ directions.
* Its mean, including any Berry phase, is a **single covector**. Its squared norm is the supremum of the squared absolute mean on one real unit variation, since each mean is imaginary. This is at most $`C N^2\sup_{\|T\|_F=1}\|U^T dU[T]\|_F^2=O(N^3)`$ by the Clifford bilinear trace-norm bound in dimension $`16N^2`$. Bounding each coordinate separately by the trace norm would lose the result.

Thus the lift costs $`O(N^3/\Lambda^2)`$ in microscopic kinetic energy. For $`\chi_0`$ itself, (7) of the sphere proof and the second inequality of (11) give at most $`C N\Lambda^{-2}\mathbb E\mathrm{Tr}\,|K_0|^{-2}`$.

## 6. Cost of the noisy spin polarization

Evaluate invariant quantities at $`Y=A+Z/\Lambda`$. Put $`\delta=\max_i\|Z_i\|_{\rm op}/\Lambda`$ and $`\beta=1+\delta^2/h`$. For this section alone assume $`b_N\log(2+N)\to0`$. Under this stronger hypothesis, (4) implies uniformly bounded moments of every fixed order of $`\beta`$. From (10) and the Lipschitz bounds,

```math
\|K(Y)-W(Y)\|+\|K(Y)-W(A)\|\le C(\sqrt h+\delta).
```

Since $`K^*K\ge hI`$ and $`W(A)^*W(A)`$ differs from $`B^2\otimes I_{16}`$ by $`O(h)`$, the quadratic form comparison gives

```math
B^2\otimes I_{16}\le C\beta K^* K.
```

Consequently (3) gives

```math
\mathrm{Tr}\,|K|^{-1}\le C\sqrt\beta N^2,\qquad
 \mathrm{Tr}\,|K|^{-2}\le C\beta N^2\log(2+N).
\tag{12}
```

These bounds apply equally to $`K_0`$ by orthogonal conjugacy. The total spin derivative costs $`O(N^3\log(2+N)/\Lambda^2)`$ in expectation.

For invertible real skew $`K`$, let $`P=K|K|^{-1}`$. The expectation of the physical bilinear in the chosen ground line is $`-\Lambda\mathrm{Tr}\,(P^*W(Y))/4`$ by differentiating the ground energy. The exact variational estimate for an arbitrary square matrix $`W`$ here is

```math
\mathrm{Tr}\,|W|-\mathrm{Re}\,\mathrm{Tr}\,(P^*W)
 \le \tfrac12\mathrm{Tr}\,\big((W-K)^*(W-K)|K|^{-1}\big).
\tag{13}
```

Indeed use $`\mathrm{Tr}\,|W|=\max_V\mathrm{Re}\,\mathrm{Tr}\,(V^* W)`$ over unitaries. Apply the Frobenius inequality to $`V|K|^{1/2}`$ and $`W|K|^{-1/2}`$ and expand the square. This is why an $`O(\sqrt h)`$ error in the trial spin generator is affordable. By (12) the expected right side with $`W=W(Y)`$ is at most $`C hN^2\mathbb E\beta^{3/2}=O(N)`$. Convexity gives $`\mathbb E\mathrm{Tr}\,|W(Y)|\ge\mathrm{Tr}\,|W(A)|`$. Equations (8) and (9) now yield

```math
\boxed{\displaystyle
 \langle H\rangle\le\Lambda^4 V(A)+
       C_x\big(N\Lambda+N^3\log(2+N)/\Lambda^2\big).}
\tag{14}
```

The constant depends on the fixed surface, parametrizing probability, projection, graph extension and cutoff. The scaled error is $`O_x(N^2/\Lambda^3+N^4\log(2+N)/\Lambda^6)`$ in the stated regime. The auxiliary mass and rotations have entered the spin vector alone. The actual kinetic, commutator and fermion terms of BFSS are all included.

## 7. From a smooth surface to arbitrary compact records

By (3), $`\mathbb E\|Z/\Lambda\|_F^2\le C N^2/\Lambda^3=o(1)`$, so the [argument for the sphere §5](sphere.md#5-what-the-position-measurement-sees) transfers the Fourier records in probability. The second moment converges, and for the rescaled commutator list $`F`$ the expected squared Frobenius norm is $`O_x(1/N+N^2/\Lambda^3+N^3/\Lambda^6)`$ by the same quadratic and quartic computation. This last bound is on the potential, independently of the signed energy cancellation.

There are three points about the passage to general data.

1. **Smooth maps can be made embeddings.** Use the [polyhedral smoothing and density construction](../recovery.md#2-approximation-of-the-cycle-with-mass-control) at fixed accuracy. For the precise integral approximation statement see [Ibrahim–Krishnamoorthy–Vixie, Theorem 2.5](https://arxiv.org/pdf/1411.0882#page=7). If a common compact support is needed first clamp the approximating chains into a box containing the target, coordinate by coordinate. This map is nonexpanding and piecewise linear so preserves polyhedrality after subdivision and does not increase flat error, mass or boundary mass. Cap the small boundary by a cone. The resulting parametrizations approximate **area** as well as current, including after the subsequent density substitutions. After making the densities smooth and strictly positive, perturb the maps in $`C^1`$ to disjoint smooth embeddings in nine dimensions. For a direct argument, adjoin any auxiliary smooth embedding of the finite source union into a Euclidean space (one can use finitely many compact chart cutoffs and their products with chart coordinates). Perturb each target coordinate by small linear functions of this embedding. For a fixed pair of distinct points coincidence imposes nine independent scalar constraints on the matrix of coefficients. The pairs vary in four dimensions. For failure of immersion the unit tangent directions vary in three dimensions, again with nine constraints. Projection of the resulting smooth lower-dimensional incidence sets has measure zero, using countably many charts. Thus arbitrarily small simultaneous perturbations suffice. With the density fixed positive on each compact piece the area-squared cost is continuous under this perturbation.
2. **Spectator mass can be included without many coincident scalar blocks.** At each finite approximation replace the singular part of the trace probability by a finite positive atomic approximation. Replace each atom of mass $`p`$ by a tiny smooth round sphere with that trace mass, uniformly allocated in area. The oriented current tends to zero and its cost is $`O(r^4/p)`$ at radius $`r`$. Choose all radii after fixing the finite masses and perturb the union as above. This also treats $`T=0`$ and arbitrary compact scalar probabilities. In particular the inverse moments in (3) only need to hold at fixed smooth approximation. No bound uniform in a collapsing spectator sphere has been assumed.
3. **Pure laws.** For one target, choose a sequence of these approximations with record error, moment error and energy excess tending to zero. At each stage [the improved form of (14)](paired.md) and the position bound hold at all sufficiently large ranks. Take a slow diagonal over the full rank sequence, including convergence of $`\mathbb E\|F\|_F^2`$ to zero among the requirements. For a finite list of distinct targets, separate their values by finitely many real scalar or current Fourier coordinates. Multiply the corresponding wavefunctions by smooth invariant cutoffs of these readings, equal to one near their own target values and with disjoint closed supports. The norm loss tends to zero. The rescaled matrix gradient of each cutoff is bounded by $`C(\|F\|_F+N^{-1/2})`$ by [the derivative bound for the Fourier records](sphere.md#5-what-the-position-measurement-sees). Thus its extra squared supercharge term, in scaled energy, is at most

```math
C\,N\Lambda^{-6}\mathbb E(\|F\|_F^2+1/N)=o(1).
```

   Normalize each truncated state. The first-order supercharges preserve the support restriction, so the weighted superposition with coefficients $`\sqrt{p_i}`$ has no cross terms in energy or position law. This uses the full supercharge norm to bound truncation, rather than estimating the two cancelling pieces separately. For an arbitrary law, take empirical measures from an independent sample. The strong law gives convergence of the means of the cost and second moment and of a countable convergence-determining family for the record law. Choose one such sequence, combine duplicate outcomes, then take a slow diagonal over the finite preparations. The limit has the desired law and the stated upper bound.

The finite calculations check specific identities and small-rank examples. The estimates for the varying fermionic state and the limiting argument require independent review.

[Classical records](../README.md) · [Back to the collection](../../README.md)
