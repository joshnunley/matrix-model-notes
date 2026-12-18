# Recovering supersymmetric pp-waves from a tensor kernel

**Proposed classification in a restricted class.** Consider the transverse Euclidean pp-wave ansatz in eleven-dimensional supergravity with static flux linear in position and metric profile homogeneous of degree four. Fix one real dynamical spinor direction. Its allowed flux gradients form a **189-dimensional real linear space**. The profile is then forced. The same space and the same profile follow independently by asking for a first-order square root of a specified matrix source. Both constructions use the kernel of a trace map on symmetric tensors.

Here the dimension counts tensors in a fixed frame, before quotienting by rotations. The spinor is fixed throughout the count. The word *monogenic* means that the Euclidean Dirac operator annihilates the potential used below. The potential takes values in seven real spinor directions. Neither a complex structure nor a holomorphic superpotential is required.

The starting backgrounds and comparisons are [Kim, Kim, Park and Plefka (KKPP), §§2–4](https://arxiv.org/pdf/0804.3349#page=4) and [Shimada, §§2–3](https://arxiv.org/pdf/0804.3236#page=7). Both already give nonconstant-flux families, preserved supersymmetries, a membrane interpretation and matrix prescriptions. The classification below concerns precisely the ansatz in §1 and the charge restriction in §4. Priority relative to the full literature on supersymmetric null backgrounds is open.

[Kernel checks](../checks/waves.py) · [Two spinors](poisson.md) · [Ordering obstruction](ordering.md) · [Conditional repair](completion.md)

## 1. Data and statement

Take

```math
ds^2=2dx^+dx^- -g^2 P(x)(dx^+)^2+dx\cdot dx,\qquad
 {\cal F}=g\,dx^+\wedge B(x),\qquad B(x)=\sum_{j=1}^9 x_j B_j
```

with $`B_j`$ real constant three-forms and $`P`$ homogeneous quartic. Use $`g\ne0`$. With the norm on increasing indices the bosonic conditions are
$`dB=\delta B=0`$ and $`\Delta P=|B|^2`$. The overall sign of the four-form can be absorbed into $`g`$. For the Killing equation let $`\epsilon`$ be the unit **upper** 16-component spinor of a solution, with the conventions of §3. We call such a solution dynamical. A solution with upper spinor zero is kinematical.

Use the real symmetric Euclidean Clifford matrices. Set

```math
A_i=\gamma_i\epsilon,\qquad n_i=\epsilon^T\gamma_i\epsilon,\qquad
 E=\mathrm{span}\,\{A_i\},\qquad W=E^\perp .
```

The $`A_i`$ are orthonormal, $`|n|=1`$, $`\gamma_n\epsilon=\epsilon`$. In the transverse eight-plane $`U=n^\perp`$, the $`A_u`$ span the negative eigenspace $`S_-`$ of $`\gamma_n`$. The positive eigenspace $`S_+`$ is $`\mathbb R\epsilon\oplus W`$ and $`\dim W=7`$. Here $`S_\pm`$ refer to the Euclidean 16-spinor, separate from the two light-cone components. One can check the assertions at the first basis spinor, where $`n=e_2`$ in [the supplied representation](../checks/_clifford.py). They hold for every unit spinor. Indeed the infinitesimal orbit of that spinor contains the eight $`\gamma_{un}\epsilon`$ and all seven directions in $`W`$ since the transverse $`\gamma_{uv}`$ span the skew endomorphisms on $`S_+`$. The orbit is open and compact in the connected unit sphere. For the spanning assertion the 28 transverse generators restricted to $`S_+`$ have trace Gram matrix $`8I`$ by the Clifford traces, also checked in [the kernel check](../checks/waves.py).

Use a real tensor and the following contractions, extending it by zero in the $`n`$ direction.

```math
\begin{aligned}
 r&\in \mathrm{Sym}\,^2 U^*\otimes W,\qquad
   \sum_i\gamma_i r_{ij}=0\qquad(\text{each }j),\\
 R(x)&=\tfrac12\sum_{ij}r_{ij}x_i x_j,\qquad
 \sigma(v)_{kl}=\epsilon^T\gamma_{kl}v\quad (k \lt l),\\
 B&=d\,\sigma(R),\qquad P=|R|^2 .
 \end{aligned}
 \tag{1}
```

Then (1) generates exactly the solutions admitting the specified upper spinor. In particular the metric has no free harmonic quartic in this supersymmetric problem. The tensor is uniquely reconstructed by

```math
r_{ij}=-\tfrac14\Theta_j A_i,\qquad
 \Theta_j=\Gamma(B_j),\qquad
 \Gamma(e^{abc})=\gamma_a\gamma_b\gamma_c\quad(a \lt b \lt c).
 \tag{2}
```

**Counting by the adjoint.** The free space has dimension $`36\cdot7=252`$. The trace map goes to $`U^*\otimes S_-`$ of dimension 64. An element $`(h_i)`$ in its cokernel satisfies
$`\mathrm{pr}\,_W(\gamma_i h_j+\gamma_j h_i)=0`$
in a transverse orthonormal frame. The diagonal equations force $`h_i=t_i A_i`$. Off the diagonal $`(t_j-t_i)\gamma_{ij}\epsilon=0`$ forces all $`t_i`$ equal, and constant $`t_i`$ work. Thus the rank is 63 and the kernel dimension is 189.

## 2. Pointwise tensor algebra

Write $`v_i=\partial_i R`$. The key skew matrix is

```math
\Theta=4\sum_i (A_i v_i^T-v_i A_i^T).
 \tag{3}
```

This is precisely $`\Gamma(d\sigma(R))`$. To see this, the 36 two-gamma and 84 three-gamma matrices form an orthogonal basis of the real skew matrices, each of squared norm 16. The two-gamma coefficient on a transverse pair is zero by the eigenspaces of $`\gamma_n`$. For a mixed pair it is zero by $`\sum_i\gamma_i v_i=0`$. Conversely the mixed-pair equations for (3) imply this trace equation since the transverse $`A_u`$ span $`S_-`$. On $`k \lt l \lt m`$ the coefficient is

```math
\frac12\sum_i\epsilon^T\gamma_i\gamma_{klm}v_i
 =\epsilon^T\big(\gamma_{lm}v_k-\gamma_{km}v_l+\gamma_{kl}v_m\big),
```

using $`\sum_i\gamma_{klm}\gamma_i v_i=0`$ and the anticommutator. This is the exterior derivative asserted in (1). In particular

```math
\Theta\epsilon=0,\quad \Theta A_i=-4v_i,\quad
 \Theta R=2\sum_i A_i\partial_i P,\quad
 |B|^2=\tfrac1{16}\|\Theta\|_F^2=2\sum_i |v_i|^2 .
 \tag{4}
```

The last equality gives $`\Delta P=|B|^2`$, since squaring the Dirac operator gives $`\Delta R=0`$. Closure holds by construction. The co-differential of $`\sigma(R)`$ vanishes by the same Dirac trace and $`\epsilon^T v_i=0`$. Thus $`d\sigma(R)`$ is co-closed as well.

One inverse observation will be useful. Suppose a pure three-gamma skew matrix annihilates $`\epsilon`$ and its $`E`$ to $`E`$ block vanishes. Its $`S_+`$ to $`S_+`$ block must vanish too. In fact the $`S_-`$ block is already zero, and orthogonality to every transverse two-gamma then kills the $`S_+`$ block by the spanning property in §1. Hence it has precisely the form (3), with $`v_n=0`$, $`v_i\in W`$ and zero Dirac trace.

## 3. Full Killing equation and converse

Normalize the two null Clifford generators by $`\widehat\gamma_+=\sqrt2 E_{12}\otimes I`$ and $`\widehat\gamma_-=\sqrt2 E_{21}\otimes I`$, so their anticommutator is $`2I`$. Use $`\widehat\gamma_i=\mathrm{diag}\,(\gamma_i,-\gamma_i)`$. With $`\widehat\Theta=\mathrm{diag}\,(\Theta,-\Theta)`$ and $`H=-g^2P`$, the flux endomorphisms in $`\nabla_\mu\psi=\Omega_\mu\psi`$ are

```math
\begin{aligned}
 \Omega_+&=-\tfrac g{12}(1+\widehat\gamma_-\widehat\gamma_+)\widehat\Theta,
 &\Omega_-&=0,\\
 \Omega_i&=\tfrac g{24}(3\widehat\Theta\widehat\gamma_i+
              \widehat\gamma_i\widehat\Theta)\widehat\gamma_-,&
 \nabla_+&=\partial_++\tfrac14\widehat\gamma_-\widehat\gamma_i\partial_i H .
 \end{aligned}
 \tag{5}
```

All other derivatives in the frame act by ordinary derivatives on $`x^-`$-independent spinors. For example the covariant flux contraction is $`\widehat\gamma_\mu\widehat\Gamma({\cal F})/12-\widehat\Gamma(\iota_\mu{\cal F})/4`$ where $`\widehat\Gamma`$ denotes Clifford contraction in increasing indices. This follows by expanding the antisymmetric five-gamma in the gravitino equation. Substitution gives (5).

**Convention check.** [KKPP (13)–(16)](https://arxiv.org/pdf/0804.3349#page=5) and [Cvetič, Lü and Pope (8)–(10)](https://arxiv.org/pdf/hep-th/0203229#page=5) give the same covariant operators after moving the latter connection term to the right. In the lower light-cone equation this gives $`+g\Theta/4`$. The printed lower block in KKPP (19) reads $`+g\Theta/12`$. The product $`\widehat\gamma_-\widehat\gamma_+`$ acts on that block as **two**, so (14) itself gives the former value. [The integer check](../checks/waves.py) uses the original form contraction on all 32 components, in the equivalent null frame with upper-right entry 2 and lower-left entry 1. It fails if the lower coefficient is changed to $`1/12`$.

Write $`\psi=(\epsilon,\chi)^T`$. The upper equation makes $`\epsilon`$ independent of $`x^-,x`$, and evaluation at $`x=0`$ makes it independent of $`x^+`$. Thus $`\Theta_j\epsilon=0`$ for all $`j`$. The transverse equations become

```math
\partial_i\chi=\tfrac{\sqrt2 g}{8}\Theta A_i .
```

Compatibility gives $`\Theta_j A_i=\Theta_i A_j`$. Now $`A_k^T\Theta_j A_i`$ is symmetric in $`i,j`$ and antisymmetric in $`i,k`$. Cycling the two relations gives its negative, so this tensor vanishes identically. The inverse observation after (4) applies to each $`\Theta_j`$. Equation (2) gives a symmetric $`r`$ with values in $`W`$, transverse in both slots and with vanishing Dirac trace. Hence

```math
\chi=\zeta-\tfrac{g}{\sqrt2}R(x) .
```

The lower time equation is

```math
\partial_+\chi=\tfrac{\sqrt2 g^2}{4}\sum_i A_i\partial_i P
                  +\tfrac g4\Theta\chi .
```

Its constant term gives constant $`\zeta`$, its linear term gives $`\Theta_j\zeta=0`$, and its cubic term gives $`P=|R|^2`$ by (4), orthonormality of $`A_i`$ and homogeneity. These steps are reversible. Kinematical solutions are exactly $`(0,\zeta)`$ for $`\zeta`$ in the common kernel.

This converse concerns waves with no constant piece in the flux and no lower-degree metric term. It does not cover the mass-deformed plane wave with constant flux. It also does not classify all supersymmetric eleven-dimensional solutions.

## 4. A second derivation from the matrix square

Take a Hermitian basis $`\mathrm{Tr}(T_a T_b)=\delta_{ab}`$ including the identity direction, $`\{\theta_s^a,\theta_t^b\}=\delta^{ab}\delta_{st}`$, $`P_i^a=-i\partial_{X_i^a}`$, $`F_{ij}=[X_i,X_j]/i`$ and $`D_{ij}=-\gamma_{ij}\epsilon`$. Put

```math
q=\sum_a\left(\sum_i A_i P_i^a+\sum_{i \lt j}D_{ij} F_{ij}^a\right)^T\theta^a,\qquad q^2=H_0
```

on physical singlets. With $`X\circ Y=(XY+YX)/2`$ fix the linear source by

```math
{\cal M}_B=\sum_{lijk} B_{l;ijk}\mathrm{Tr}\big((X_l\circ X_i)F_{jk}\big),\qquad
J_B=-\tfrac18{\cal M}_B+
 \tfrac i8\sum_{lab}\mathrm{Tr}\big(X_l(T_a\circ T_b)\big)(\theta^a)^T\Gamma(B_l)\theta^b .
```

Ask for a momentum-independent perturbation, linear in the fermions and quadratic in the matrices, with symmetric single-trace ordering,

```math
{\cal R}=\sum_{a,s}\theta_s^a\mathrm{Tr}\,(T_a R_s(X)),\qquad
 R_s(X)=\tfrac12\sum_{ij}r_{ij,s}(X_i\circ X_j),\qquad
 r_{ij}=r_{ji}\in\mathbb R^{16}.
```

Ask for $`(q+g{\cal R})^2=H_0-gJ_B+g^2 C`$ with the prescribed source above and a contact reducing to $`P/2`$ for one color. Require this also at $`N=1`$. These restrictions exclude commutator corrections, additional fermion terms and derivative couplings in the charge.

Already at one color, absence of the linear momentum term requires $`A_k^T r_{ij}=0`$ for every $`i,j,k`$. Differentiation by $`-i\partial_{X_i}`$ and antisymmetrization of the two real fermions give $`-i/8`$ times the skew matrix (3) in the spin coupling. The scalar contraction is zero. The source requires this matrix to equal $`\Gamma(B(x))`$. Its $`S_-`$ block is zero, hence orthogonality to transverse two-gamma matrices kills the $`S_+`$ block. This forces $`v_n=0`$ in (3). The mixed two-gamma coefficients then give the Dirac trace, as in §2. The scalar square fixes $`P=|R|^2`$. Thus the necessary conditions are precisely (1), even without assuming any spacetime Killing equation.

Conversely use (1) at any finite rank. On the compactly supported physical core the momentum term still vanishes. In the color derivative, $`r_{ij}X_j`$ becomes $`r_{ij}\mathrm{Tr}\,(X_j(T_a\circ T_b))`$, symmetric in the two color labels. This gives the full spin term of $`-J_B`$. The bosonic cross term is

```math
\sum_{k \lt l}\mathrm{Tr}\,\big(\sigma(R(X))_{kl} F_{kl}\big),\qquad F_{kl}=[X_k,X_l]/i .
```

Replace $`\sigma(R)`$ by $`\iota_x B(x)/4`$ before symmetric substitution. These two potentials have the same exterior derivative by homogeneity. Their difference is $`d\lambda`$ with $`\lambda`$ a homogeneous cubic one-form by radial contraction. An exact term gives zero after tracing, since for each $`l`$

```math
\sum_k\mathrm{Tr}\,\big((\partial_k\lambda_l)_{\rm sym}(X)[X_k,X_l]\big)
 =\mathrm{Tr}\,[\lambda_{l,\rm sym}(X),X_l]=0 .
```

The radial expression is $`\mathcal M_B/8`$, including the two orders of the last pair. Finally the CAR give

```math
\boxed{\displaystyle (q+g{\cal R})^2=H_0-gJ_B+
     \frac{g^2}{2}\sum_s\mathrm{Tr}\,(R_s(X)R_s(X)).}
 \tag{6}
```

A kinematical spinor in the common kernel of the $`\Theta_j`$ annihilates the interaction with the corresponding trace fermion. For the undeformed part this is the free trace-fermion symmetry. The one real dynamical square gives positivity on singlets. It does not by itself prove that a collection of different squares gives the same ordered Hamiltonian. See the [ordering analysis](ordering.md).

The single-trace expression in (6) is a **candidate** matrix prescription for the generic profile. Its bosonic continuum expression is the pullback of the pp-wave metric and potential in light-cone gauge, in the chosen normalization. The spin coupling agrees with the prescribed source. No claim is made that quantization of supergravity uniquely imposes the restriction on the charge, or that this specifies an exact M-theory in these backgrounds.

## 5. Small example and comparison

In the conventions of [the kernel check](../checks/waves.py), take $`\epsilon=e_1`$ in the spinor basis, $`n=e_2`$ in space. List the nonzero $`r_{ij,s}`$ as $`(i,j,s,\text{sign})`$, with symmetric copies implicit and all labels one-based.
~~~
(1,3,6,-) (1,4,4,-) (1,5,2,-) (1,6,5,+) (1,7,6,+)
(1,8,4,-) (1,8,6,-) (1,9,7,-) (3,5,2,-) (4,7,7,+)
(5,8,8,+) (5,9,3,+) (6,8,3,+)
~~~
The Dirac trace vanishes. The map $`x\mapsto\Theta(x)`$ has rank eight. Stacking the nine $`\Theta_j`$ gives rank 15 over the rationals. Thus the kinematical space has dimension one and the dynamical space modulo kinematical solutions has dimension one as well. An upper spinor has to lie in the same common kernel. Both ranks are maximal on this fixed-spinor space, so both hold on an open dense subset by the nonzero minors.

A KKPP holomorphic background supported on three complex coordinates has at most six independent transverse derivatives and at least four constant spinors of each type. The example cannot be obtained from it by a transverse rotation. [Shimada's supersymmetric charge-neutral phase deformations, (25)–(28)](https://arxiv.org/pdf/0804.3236#page=7), already use four complex coordinates, with two or more of each type in the supersymmetric cases there. Eight-coordinate dependence by itself would be a weak discriminator. The common-kernel test separates the explicit example from those supersymmetric families.

The test file also solves the 64-by-252 system over the rationals, verifies the exterior and Clifford identities on all 189 basis tensors, checks the field equations on mixed tensors and compares (6) directly with the color derivatives and commutator traces at ranks 1, 2, 3 and 5.

**Related restriction.** [Ohta and Sakaguchi, (2.11)–(2.22) and the footnote on p. 5](https://arxiv.org/pdf/hep-th/0305215#page=5) already derive a transverse Dirac equation for the variable spinor component. They use the opposite labeling of the null directions. Their subsequent restriction sets aside the general harmonic dependence and uses an affine spinor. The quadratic $`R`$ here is harmonic and lies precisely in the part that restriction sets aside. Their reduced equations also display the different $`1/4`$ and $`1/12`$ magnitudes.

For a much broader formulation using null Killing spinors see [Mac Conamhna, The geometry of extended null supersymmetry in M-theory](https://arxiv.org/abs/hep-th/0505230). The fields here have the null solution $`(0,\epsilon)`$ as well. The scope of the present tensor calculation is the stated homogeneous class and the separate connection to the matrix source.

[Back to the collection](../README.md)
