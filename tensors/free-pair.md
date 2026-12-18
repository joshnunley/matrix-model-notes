# Can free separation force the supercharge algebra?

**Proof draft** · [Tensor methods](README.md) · [Local calculation](../checks/free_pair.py)

Can a single pair spread over a large empty region at essentially its free localization cost? In the elementary tensor class below, an upper bound and a spread condition on one such state would give the common-square algebra on *every* physical state. The comparison is only in the two-color theory. The internal state can be chosen to make the cost as small as possible. There is a finite margin in the limiting coefficient. The argument also gives a distinction between ordinary escape and recovery of supersymmetry.

The calculation works in the other direction from the free asymptotic Hamiltonian of known supersymmetric theories, as studied by [Halpern and Schwartz](https://arxiv.org/abs/hep-th/9712133) and [Konechny](https://arxiv.org/abs/hep-th/9805046). Two supporting notes give the [tensor argument](rigidity.md) and the [static energy calculation](static-cost.md). The steps to examine are the inference from one region, the compactness of arbitrary low-cost singlets and the lower bound after optimizing the fast state. Those steps matter because a low value on a specially chosen approximate ground state alone would give an upper bound.

## 1. Exactly what is assumed

Use the [color, spin and Gauss conventions](one-charge.md) of the one-charge note. The symbol $`A`$ here denotes the momentum response, and $`B`$ denotes the physical spin coupling. Take $`d=n+1\ge 2`$ and $`s`$ even, with traceless Hermitian coordinates, flat measure, momenta $`P=-i\partial`$, $`s`$ real Majoranas per color, both parities and gauge singlets. Use the Hermitian bracket $`[X,Y]=(XY-YX)/i`$. Real linear maps $`A_x`$ and alternating bilinear maps $`W(x,y)`$ go from a Euclidean row space of dimension $`r`$ to spin flavor space $`S`$ of dimension $`s`$. In orthonormal row coordinates write

```math
 Q_u=\theta^t\left(\sum_i A_i u\otimes P_i-
                   \sum_{i \lt j}W_{ij}u\otimes[X_i,X_j]\right),\qquad
 {\cal C}(\psi)=\sum_{a=1}^r\|Q_{e_a}\psi\|^2 .                       \tag{1}
```

The overall normalization is in the maps. Any strictly positive weighting of the rows is allowed. The sum is a single positive quadratic cost. We do **not** assume a conserved row, common squares, an underlying rotation group or a sign or multiplicity pattern of link masses. If the cost measures energy, this is a physical identification. The implication about row squares also makes sense for this cost alone, without a clock.

* Use the kinetic units $`(A_i,A_j)_F=\delta_{ij}`$, with the unnormalized Frobenius pairing. This assumes independent momentum responses. Require positive cost on each elementary area, $`\|W(x,y)\|_F>0`$ for independent $`x,y`$.
* Impose scalar momentum reversal on singlets as in §2. A linear Gauss multiplier can remain off the physical space.
* Count independent rows after dropping any common kernel of all $`A,W`$. Assume $`r\ge s`$. This is a **count**, without a rank test at any particular impulse. It is significant. A single odd row can be highly restrictive in a different [one-charge problem](one-charge.md), but the argument here does not infer the count from positivity.

The restriction to (1) is substantial. It rules out higher powers, nonlocal probes and independent scalar terms. It is a starting assumption throughout this argument.

## 2. Reversal concerns a scalar observable

On an arbitrary regular patch use a real scalar bump, constant spin components in that frame and opposite scalar phases. Require equal costs after averaging over an orthonormal spin basis. Equivalently the scalar symbol linear in horizontal momentum vanishes. Indeed the derivative of the spin frame contributes zero to this difference after trace since the spin connection is traceless, and the scalar envelope derivative is real. Varying the bump and the phase tests every horizontal covector pointwise. Thus the quadratic vector field with components

```math
 D_k(X)=\sum_{i \lt j}(A_k,W_{ij})_F[X_i,X_j]
```

is vertical. At two colors put $`X_i=p_i U+q_i V`$ for two orthogonal independent colors, with independent $`p,q`$. The tuple is regular. Its vertical variations have spatial support in $`\mathrm{span}\,(p,q)`$. It follows that $`C(p,q)_k=(A_k,W(p,q))_F`$ lies in that plane. Hence

```math
                    C(p,q)=p\,\ell(q)-q\,\ell(p)
```

for a fixed covector $`\ell`$. In a basis, only components $`i,j`$ are allowed in $`C(e_i,e_j)`$, and testing $`C(e_i+e_k,e_j)`$ identifies the $`i`$ and $`k`$ coefficients. Antisymmetry gives the rest, including the immediate two-dimensional case. The converse follows since the field is vertical.

In the sum of squares, the mixed momentum term is $`X(\ell)\cdot G_{\rm orb}`$, with $`X(\ell)=\sum_i\ell_i X_i`$. This follows by contracting $`C`$ with the momentum and the color bracket, whose derivative on a matching color vanishes by antisymmetry. The spin pencil before restricting to singlets comes from differentiating the quadratic coefficient of the charges,

```math
 B^{\rm ext}_x=\sum_i(A_iW(x,e_i)^t+W(x,e_i)A_i^t).
```

On singlets $`G_{\rm orb}=\tfrac i2[\theta,\theta]`$. Thus the physical scalar Hamiltonian has kinetic term $`P^2/2`$ and potential $`\frac12\|\sum_{i \lt j}W_{ij}\otimes[X_i,X_j]\|_F^2`$. Its spin term uses $`Y(X)=-\sum_iB_i\otimes\mathrm{ad}\,X_i`$ in $`\tfrac i2\theta^tY\theta`$, with $`B_x=B^{\rm ext}_x+\ell(x)I`$. The reversal assumption excludes a physical magnetic term in this convention. A charge-dependent change of phase may affect the reversal convention.

## 3. A one-sided threshold

Use $`SU(2)`$, with generators the Pauli matrices divided by $`\sqrt 2`$ and color structure constant $`g=\sqrt2`$. For this calculation subscripts $`1,2,3`$ on $`X`$ denote **color rows** in $`\mathbb R^d`$. On the [largest singular axis slice](static-cost.md) put $`X_3=R x`$ and $`X_1=Y_1,X_2=Y_2`$ transverse to $`x`$. Fix one bounded Lipschitz domain $`D`$ whose closure lies in an open half-space $`a\cdot x>0`$ through the origin. Write $`b=\sup_D|x|`$ and $`\lambda_D`$ for the lowest Dirichlet eigenvalue of $`-\Delta/2`$ on $`D`$. Use physical normalized smooth singlets supported in $`x\in D`$, $`|Y| \lt L`$ for any one fixed $`L>0`$, including the gauge copies. The transverse wall is much further than the eventual oscillator width. The slow probability density $`p_R(x)`$ includes the orbit measure and all internal modes.

Along some $`R\to\infty`$ suppose there are such states with

```math
 \liminf\int_D\sqrt{p_R(x)}\,dx>0,\qquad
 \limsup R^2{\cal C}(\psi_R) \lt \lambda_D+\frac1{8b^2}.                 \tag{2}
```

The first number is a scalar measure of spread. It allows arbitrary shapes, mixed fast and slow wavefunctions, and even a component concentrating on exceptional directions. The second compares to a free particle placed in the same expanding region. The simpler upper bound $`\le\lambda_D`$ suffices. Neither statement refers to a prescribed oscillator, polarization, phase shift, sign of a fermion mass or equality between different probe labels. Ordinary finite energy without the $`R^{-2}`$ precision is insufficient.

**Proposed conclusion.** The nonredundant row dimension is $`r=s=2n`$. In particular $`d=2,3,5,9`$. In a fixed choice of units, for symmetric real Clifford generators $`G_i`$, one invertible $`F`$ and $`\kappa>0`$,

```math
 A_x=G_xF,\quad W_{ij}=\kappa G_iG_jF\ (i\ne j),\quad
 \mathrm{tr}\,F^t F=1,\qquad
 \frac12\{Q_u,Q_v\}=(u^tF^tFv)H_{\rm mat}                           \tag{3}
```

on the singlet core. The metric $`F^tF=A_x^tA_x`$ at **any** one unit impulse is measurable. Equality in an arbitrarily imposed laboratory row metric does not follow. The cost is exactly the form of the ordinary matrix Hamiltonian $`H_{\rm mat}`$ from [the one-charge note](one-charge.md) with spin coupling $`\kappa G`$ and quartic potential $`\kappa^2\mathcal V`$. The only rank tested in (2) is two. Equation (3) at other ranks requires the same response law (1) there. Section 7 gives a version without the first test in (2).

## 4. One spread-out low-cost state forces the tensor equalities everywhere

Fix $`g=\sqrt2`$ and write $`z=\sqrt{gR}\,Y`$, $`\varepsilon=R^{-3/2}`$, $`\rho=|x|`$. Pass to flat slice measure with the positive square root of the Jacobian. The following transverse matrix is homogeneous of degree one for positive dilations,

```math
 (y,\Omega_x^2 z')=(W(x,y),W(x,z'))_F,\qquad \Omega_x\ge0 .
```

It is positive on $`x^\perp`$. Write $`\omega_j,y_j`$ for the positive eigenvalues and transverse orthonormal axes. On the residual circle's neutral space the frozen leading operator is

```math
 H_f(x)=\tfrac g2\sum_{\alpha=1,2}
       \left(-\Delta_{z_\alpha}+|\Omega_x z_\alpha|^2\right)
             +ig\,\theta_1^t B_x\theta_2 .
```

Changing by $`-g\ell(x)`$ times the neutral charge uses $`B^{\rm ext}_x`$ in the spin term and shifts the two circular oscillator frequencies by opposite amounts $`\pm\ell(x)`$. The oscillator shifts are harmless for a lower bound since
$`|\ell(x)|=|(A_{y_j},W(x,y_j))_F|\le\omega_j`$.
Normal ordering therefore bounds $`H_f`$ below by $`g\delta(x)`$, where, for **any** symmetric orthogonal sign $`J`$ of $`B^{\rm ext}_x`$,

```math
 \delta(x)=\mathrm{tr}\,\Omega_x-\tfrac12\mathrm{tr}\,|B^{\rm ext}_x|
  =\tfrac12\sum_j\omega_j^{-1}
     \|W(x,y_j)-\omega_j J A_{y_j}\|_F^2\ge0 .                       \tag{4}
```

The last equality is a direct expansion. No assumption that the minimizing occupations are neutral is needed in this step.

In the scaled energy $`R^2{\cal C}`$ the leading term is $`\varepsilon^{-2}H_f`$, and the transverse spin term is $`\varepsilon^{-1}H_1`$, with $`H_1`$ linear in $`z`$ as in [the slice calculation](static-cost.md). The transverse bracket potential is a nonnegative quartic. Indeed the three color components are the two axial wedges and the one transverse wedge, with no mixed color contractions. The slow and tilt gradient form is positive. The Jacobian potential in these units is uniformly bounded for $`|Y|\le L`$ since $`\rho`$ stays away from zero. Uniformly in $`x`$ the **unshifted** oscillator gives $`|z|^2\le C(1+H_f)`$ in form sense. Hence bounded scaled cost gives

```math
          \langle H_f\rangle=O(\varepsilon),\qquad
               \int_D\delta(x)p_R(x)\,dx\to0.                     \tag{5}
```

Here $`\langle H_f\rangle\le C\varepsilon\sqrt{1+\langle H_f\rangle}+O(\varepsilon^2)`$ suffices. The first condition of (2) forces the zero set of $`\delta`$ to have positive volume. Otherwise Cauchy–Schwarz on $`\{\delta \lt \eta\}`$ and (5) on its complement would make the integral of $`\sqrt{p_R}`$ tend to zero as $`\eta\downarrow0`$.

No analytic continuation of a possibly singular matrix **sign** is valid at this point. Instead set $`V_y=A_{\Omega_x y}`$ and $`W_y=W(x,y)`$ at fixed $`x`$. On the positive-volume set (4) gives $`W_y=J V_y`$, hence

```math
               W_y^tW_z=V_y^tV_z,\qquad V_y^t W_z=W_y^t V_z .        \tag{6}
```

Both identities are analytic for every $`x\ne0`$. Indeed $`\Omega_x`$ is the positive square root after adding the projector onto the radial line to $`\Omega_x^2`$, followed by subtracting that projector. The domain is connected. The zero set of a nonzero real analytic function has measure zero (locally use the first nonzero directional derivative and one-dimensional slicing). Applied entrywise on a finite basis, this extends (6) to **all** nonzero $`x`$.

## 5. Recover a round interaction and identify the remaining ambiguity

For fixed row $`u`$, consider the quadratic form $`v\mapsto |A_vu|^2`$. If its top eigenspace were proper, take a unit $`x`$ perpendicular to it and a top unit vector $`v`$. Choose $`y`$ parallel to $`\Omega_x^{-1} v`$ in $`x^\perp`$. By (6) and exchange of the alternating slots, $`\Omega_y x`$ has the same norm and the same quadratic form value as $`\Omega_x y`$. It too is a top vector, yet has positive inner product with $`x`$. Thus

```math
                A_x^t A_x=|x|^2 T,\qquad \mathrm{tr}\, T=1.
```

A vector in $`\ker T`$ is killed by all $`A`$ and, by (6), all $`W`$. Thus $`T>0`$, so $`r\le s`$. The count assumption gives equality. In particular **every** nonzero momentum now has full rank. For any transverse unit $`y`$, $`J_x=W_y V_y^{-1}`$ is orthogonal, symmetric and independent of $`y`$ by (6). It varies smoothly by local choices of $`y`$.

The [rigidity argument](rigidity.md) differentiates this identity and treats the exceptional four-dimensional trace. It gives $`\Omega_x=\kappa\rho\,P_{x^\perp}`$, $`J_x=G_{x/\rho}`$ and the first two identities of (3) hold. The remaining freedom includes the entire positive weight $`F F^t`$ of trace one. Rescale to coupling $`\kappa=1`$ below. This is a dilation of all positions by a constant with the corresponding change of $`R,L`$ and energy unit, leaving $`R^2{\cal C}`$ unchanged.

The [weight calculation](rigidity.md) now gives $`|\ell| \lt 1`$ and, at unit $`e`$,

```math
 G_e B^{\rm ext}_e>0,\qquad M_e=G_e B_e\le I,\qquad
 \mathrm{tr}\, M_e=2n,\qquad I+M_e\ge (1-|\ell|)I .
```

In particular $`s\ge2n`$. The neutral kernel of $`H_f`$ is the round oscillator Gaussian times the filled negative half of $`B^{\rm ext}_x`$, tensored with the unrestricted slow spin. The spin determinant is neutral because $`G_e`$ has equal half dimensions. The shifted oscillators and all shifted spin changes now have positive gaps uniformly on the compact region. The line of the fast state $`\xi(x)`$ admits a parallel-in-line real choice on the hemisphere, with spin axes fixed. Write $`\Pi`$ for its projection including slow spins. In particular $`\Pi H_1\Pi=0`$.

## 6. The sharp lower bound allows arbitrary optimized singlets

Here is the variational step in detail. Extend functions by zero beyond the transverse wall. After the change to flat measure write them as

```math
             \psi=\xi f_R+\eta_R,\qquad \Pi\eta_R=0 .
```

All fast projections below act on the whole oscillator space. This decomposition is made in integrals after extension, without imposing a boundary condition on the components separately in $`z`$. Set $`q_R=\langle\eta_R,H_f\eta_R\rangle`$. The gap and the unshifted oscillator control the norm, first fast gradient and first $`z`$ moment of $`\eta_R`$ by $`C\sqrt{q_R}`$. The $`H_1`$ cross term is $`O(\sqrt{q_R})`$ and its diagonal on $`\eta_R`$ is $`O(q_R)`$.

Write $`D_x`$ for the slow gradient including transverse-frame transport. In the slow and tilt form the relative matrix error compared with the product metric is $`O(L/R)`$ by the [exact inverse metric](static-cost.md), and the two tilt generators $`G_\alpha^{\rm tilt}`$ are fixed bounded spin matrices. Thus the form is within a relative $`O(L/R)`$ of

```math
 \tfrac12\|D_x\psi\|^2+
          \tfrac12\sum_\alpha\|\rho^{-1}G_\alpha^{\rm tilt}\psi\|^2 .
```

The scalar Jacobian term is $`-n/(2\rho^2)+O(L^2/R^2)`$, uniformly, by the same determinant formula. The quartic is $`\tfrac12|z_1\wedge z_2|^2`$ and is nonnegative. Consequently

```math
 R^2{\cal C}\ \ge\
 c\|D_x\psi\|^2 + \varepsilon^{-2}q_R
                -C\varepsilon^{-1}(\sqrt{q_R}+q_R)-C.
```

For bounded scaled cost, $`q_R=O(\varepsilon^2)`$ and the slow gradient stays bounded. Differentiation against the smooth Gaussian line shows $`f_R`$ bounded in $`H^1_0(D)`$, since the derivative of $`\xi`$ is bounded in fast norm. Pass to a subsequence converging strongly in $`L^2`$ to $`f`$ with $`\|f\|=1`$. Then $`\psi\to\xi f`$ strongly. Distributional differentiation against compact tests gives weak convergence of the covariant gradient along the bounded subsequence.

In the liminf the positive gradient and quartic terms pass by lower semicontinuity, the bounded terms by strong convergence. The $`H_1`$ diagonal on $`\eta_R`$ divided by $`\varepsilon`$ vanishes. For the remaining cross term complete the square against $`H_f`$ on the neutral complement,

```math
 \varepsilon^{-2}q_R+
 2\varepsilon^{-1}{\rm Re}\langle\eta_R,H_1\xi f_R\rangle
 \ \ge\ -\langle H_1\xi f_R,H_f^{-1}H_1\xi f_R\rangle .
```

The right side converges by the uniform gap and Gaussian moment bounds. Hence

```math
 \liminf R^2{\cal C}\ \ge\
 \int_D\left(\tfrac12|\nabla f|^2+
                   \frac{U(e)}{\rho^2}|f|^2\right)\,dx,\qquad e=x/\rho .
                                                                    \tag{7}
```

The static coefficient is exactly the [neutral contraction](static-cost.md)

```math
 4U(e)=\frac{n(n-4)}2+s+\frac{ns}4
       -\sum_{y\perp e}\mathrm{tr}\,\big(B_y^2(I+M_e)^{-1}\big)
```

in any orthonormal tangent frame. In units of $`1/\rho^2`$ the positive Gaussian derivative contributes $`n/8`$, the wedge $`n(n-1)/8`$, the density $`-n/2`$, the tilts $`s/4`$ and the occupied determinant $`ns/16`$. The last subtraction uses one oscillator and one spin change. Its denominators involve the **signed** physical masses, since the state is neutral. All slow spin bilinears in that contraction reduce to scalars by symmetry of their coefficient.

Conversely for compact smooth $`f`$ of norm one use $`\xi f-\varepsilon H_f^{-1}H_1\xi f`$ with a transverse cutoff at $`L`$ and normalize. The correction is a smooth finite oscillator combination on the support. Gaussian tails suppress the cutoff, the square is saturated to leading order and the other terms converge. Approximation by compact smooth $`f`$ gives the corresponding upper bound on the restricted infimum. If the core excludes singular orbits, remove a neighborhood of $`Y=0`$ for each fixed $`R`$ by a cutoff of vanishing gradient cost in $`2n\ge2`$ transverse variables (logarithmic when $`2n=2`$). This preserves equivariance.

By the [complementary projections estimate](static-cost.md),

```math
 \liminf R^2{\cal C}\ \ge\ \lambda_D+\frac{s-2n}{16b^2}.
```

With $`s`$ even, (2) forces $`s=2n`$. Then $`M_e=I`$ by its trace and bound. The [Clifford size condition and charge identity](one-charge.md#7-which-sizes-survive) leave $`n=1,2,4,8`$ and give (3) on singlets, with the prescribed Gauss correction before projection. The converse at these sizes has $`U=0`$ and the free Dirichlet limit, with spread-out trial states by the construction above.

## 7. When only the lowest energy needs to be read

A useful exchange of assumptions is possible. Keep the row count. For each $`x\in\overline D`$ suppose $`\sum_{y\perp x}A_y A_y^t>0`$, summing over any orthonormal transverse frame. This is collective coverage, and holds on a small enough box perpendicular at its center to any one full channel. Then **only the energy inequality** of (2) is needed. One can take the liminf of $`R^2`$ times the Dirichlet infimum and choose approximate minimizers along a subsequence.

To see this, before geometric recovery consider the compact set where $`\delta=0`$. At any such point $`B^{\rm ext}_x`$ is invertible. Otherwise two orthogonal sign choices differing on the kernel must both satisfy (4), so every transverse $`A_y`$ has image orthogonal to the kernel, contradicting coverage. Thus on a neighborhood of this compact set the shifted spin changes have uniformly positive cost. The shifted oscillator changes remain nonnegative. The neutral spectral projection $`P`$ of $`H_f`$ below a sufficiently small fixed positive cutoff therefore has only the single shifted ground **spin occupation**, even if zero-cost charged oscillators occur. Away from that neighborhood (4) makes $`P=0`$ by shrinking the cutoff. Since $`H_1`$ changes one fast spin occupation, $`P H_1 P=0`$. No derivative of $`P`$ is taken.

Writing $`q=\langle H_f\rangle`$, the uniform unshifted oscillator bound and the cutoff give $`\|(1-P)\psi\|+\|\,|z|(1-P)\psi\|\le C\sqrt q`$ and $`\||z|P\psi\|\le C`$. Thus $`|\langle H_1\rangle|\le C(\sqrt q+q)`$. The first estimate of §6 now bounds the slow gradient **before** geometric recovery. Metric compatibility and Cauchy–Schwarz give $`\|\nabla\sqrt{p_R}\|\le\|D_x\psi\|`$. Compactness in $`L^2(D)`$ produces a nonnegative limit of norm one along a subsequence, giving the first inequality of (2). This completes the reduction to one energy comparison.

## 8. Where physical input still enters

* The physical claim in (2) is that a separated pair becomes free to the precision of **its own localization energy**. This goes beyond having a continuum. A repulsive inverse-square interaction goes to zero pointwise but can fail the test. The wall and frame are part of an idealized preparation. The limit gives no error bar at finite $`R`$.
* The box does not give nine directions by itself. A separate low-energy observation could be a state carrying two units of intrinsic rotation in a plane on a single isolated constituent, provided rotations there are the spin lift of the recovered Clifford action, without extra orbital or internal factors. Indeed $`G_iG_j/2`$ has $`s/2`$ real rotation planes of angular speed $`1/2`$. On the Majorana Hilbert space each contributes weights $`\pm1/4`$, giving maximum $`s/8=n/4`$. Among the four sizes only $`n=8`$ reaches two. Identifying this action with physical rotations and requiring such a polarization are extra inputs.
* The substantial remaining choices are the elementary row law, the independent row count, momentum reversal, positive simple areas and interpretation of the sum as energy. The measured impulse metric need not be the laboratory one. A basis change takes the **predicted** common square to standard form. Even a successful result here does not supply a background-independent Hilbert space, prove Lorentz invariance or construct a rank-changing theory.

## 9. Checks and limitations

The [direct oscillator and fermion calculation](../checks/free_pair.py) builds all $`3s`$ Majoranas and keeps the entire slow spin matrix. It differentiates the fast vacuum by the neutral inverse and minimizes over one-quantum states with explicit circular oscillator charges. In twelve checks the scaled leading energy vanished to rounding in every case. The optimized coefficient was zero to rounding for $`(d,s)=(2,2),(3,4)`$. At $`(2,4)`$ a uniform weight gave $`0.70833`$ and a tilted weight with minimum signed mass $`-0.955`$ gave $`0.62933`$, both above the exclusion floor $`0.125`$. At $`(2,6)`$ the corresponding floor was $`0.25`$. Maximum matrix discrepancy from the trace formula was below $`10^{-12}`$ in a test run. These check the local optimization, including the neutral inverse and the competing theories. They do not verify the analytic continuation or the limit on arbitrary sequences of singlets.

[Back to tensor methods](README.md)
