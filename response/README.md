# One spectral measure for a family of tides

**Proposed finite-rank identity.** At any nonzero excitation energy the positive-frequency response of a supersymmetric BFSS singlet to three types of external field factors through the linearized tidal curvature and the time derivative of the electric four-form. The two terms come with their canonical eleven-dimensional kinetic weights. The frequency dependence of the common scalar factor is dynamical.

[Tensor checks](../checks/tidal.py) · [Polarization ratios](breakup.md) · [Outgoing channels](channels.md)

## 1. Sources and statement

Use nine transverse coordinates, time $`t=x^+`$, no dependence on $`x^-`$ and no transfer of longitudinal momentum. Work in canonical units with the [flat charge of §4](../waves/README.md#4-a-second-derivation-from-the-matrix-square) restricted to traceless colors. The perturbations of the flat metric and four-form in the specified sector are

```math
\delta ds^2=h(t,x)\,dt^2+2 A_i(t,x)\,dt\,dx^i,\qquad
 \delta\mathcal F=dt\wedge B(t,x).
```

At fixed frequency $`E>0`$ use $`e^{-iEt}`$. Equivalently insert the Fourier coefficients of a switched source at that frequency. Fix $`l\ge2`$, $`k=l-2`$ and put

```math
h\in V_l,\qquad A\in V_{l-1}\otimes\mathbb C^9,\quad
 \partial_i A_i=0,\qquad
 B\in V_k\otimes\Lambda^3\mathbb C^9,\quad dB=\delta B=0 ,
```

where $`V_j`$ denotes homogeneous harmonic polynomials of degree $`j`$, and $`\delta=\sum\iota_i\partial_i`$ here. These satisfy the linearized flat vacuum equations. An independent transverse metric and spatial three-form are set to zero. The coefficient norm uses all ordered polynomial slots, both orders of symmetric tensor indices and increasing form indices. For example $`h=T_{i_1\cdots i_l}x_{i_1}\cdots x_{i_l}`$ has norm $`\|T\|`$ including all orders, with no Taylor factorial.

In the relative model use traceless Hermitian matrices with orthonormal color generators $`T_c`$, momenta $`P_i^c`$, fermions $`\{\theta_{c\alpha},\theta_{d\beta}\}=\delta_{cd}\delta_{\alpha\beta}`$ and $`F_{ij}=[X_i,X_j]/i`$. Write $`\Gamma(B)=\sum_{i \lt j \lt p}B_{ijp}\gamma^{ijp}`$. Within a trace, substitute matrices in the polynomial slots by symmetric ordering. Extra color factors such as $`T_c,T_d`$ are included as individual slots of the symmetrized trace, $`F_{ij}`$ as one slot. The real charge squares to $`H`$ on physical states. Put

```math
\begin{split}
 L_h &=\mathrm{STr}\, h(X),\\
 P_A &=\sum_{j,c}\tfrac12\{P_j^c,\mathrm{STr}\,(A_j(X)T_c)\}
  -\tfrac i8\sum_{ijcd}\mathrm{STr}\,((\partial_i A_j)(X)T_cT_d)
                     \theta_c^T\gamma^{ij}\theta_d,\\
 J_B &=-\frac1{2(k+3)}\sum_{ijp}\mathrm{STr}\,\big(X_i B_{ijp}(X) F_{jp}\big)
  +\tfrac i8\sum_{cd}\theta_c^T \mathrm{STr}\,\big(\Gamma(B)(X)T_cT_d\big)\theta_d,\\
 \mathcal O&=\tfrac12 L_h+P_A+J_B .
 \end{split}
 \tag{1}
```

Here $`\gamma^{ij}`$ is antisymmetrized, the gamma matrices are real symmetric in degree one, and the momentum anticommutator symmetrizes the two operator orders. In the flux term both orders of $`j,p`$ are included in the bosonic sum. The factor $`1/(k+3)`$ is the radial primitive of a homogeneous closed three-form. Reversing the sign of the entire flux coupling leaves the result unchanged. Use $`-\mathcal O`$ for the perturbation of the Hamiltonian to first order. The statement concerns these operators. Identifying them with every physical quantum vertex of the full theory would require additional input.

Take a normalized rotationally invariant physical state $`\Omega`$ annihilated by the sixteen supercharges. Assume $`\langle R^{2l-2}\rangle \lt \infty`$ at this rank, $`R^2=\mathrm{Tr}\,\sum X_i^2`$. The case $`l=3`$ thus requires only a fourth moment. Higher degrees have stronger hypotheses. On a spectral band compactly contained in $`E>0`$, use the limit with a radial cutoff on the source, as justified below. Denote by $`d\mu_l`$ the spectral norm squared of $`L_h\Omega`$ for **one** unit $`h\in V_l`$. By rotations it is the same for every such $`h`$. For the other sources in (1), the proposed answer is

```math
\boxed{\displaystyle
 d\mu_{\mathcal O}(E)=
 \frac{\|\partial_i\partial_j h+iE(\partial_i A_j+\partial_j A_i)\|^2
                    +2E^2\|B\|^2}
      {4l^2(l-1)^2}\ d\mu_l(E) .}
 \tag{2}
```

Different $`l`$ give orthogonal channels, including between unlike sources. Polarization gives the full cross measures. The first tensor is $`-2 R^{(1)}_{+i+j}`$ with this Fourier sign. The second norm is twice the squared coefficient norm of $`\partial_t\mathcal F_{+ijk}`$. A pure change $`A\mapsto A+\nabla f,\ h\mapsto h+2\partial_t f`$ cancels exactly, as does an infinitesimal rotation of the frame. The squared norm of a pulse's first-order projected amplitude is the integral of (2) with the actual Fourier coefficients, whenever linear response exists. A quadratic contact affects a static energy shift and is outside (2).

For a unit flux alone this gives $`E^2/[2l^2(l-1)^2]`$ relative to the mass moment. At $`l=2`$ it recovers the known three-form response of [Muramatsu §§2–3](https://arxiv.org/pdf/2612.14822#page=6) in the unit tensor convention. At $`l=3`$ the coefficient of $`E^2`$ is $`1/72`$. The proposed additional structure is the common tensor map including shifts and interference, all degrees with adequate domains, and its independent gravitational normalization.

## 2. The tensor left over after supersymmetry

Fix a compact positive band $`I`$, write $`\Pi_I=\mathbf1_I(H)`$, and use $`c_\alpha=Q_\alpha H^{-1/2}`$ on this band. These bounded selfadjoint generators satisfy $`\{c_\alpha,c_\beta\}=2\delta_{\alpha\beta}`$. They commute with every spectral projection. Pair them into eight complex fermionic oscillators. The common oscillator vacuum space labels copies of the full 256-dimensional irreducible module $`\mathcal S`$, so

```math
\Pi_I\mathcal H=\mathcal S\otimes\mathcal K_I,\quad
 H=1\otimes H_I .
```

The action of spatial rotations on the $`c`$'s is the real spinor action. It is implemented on $`\mathcal S`$ by the spin lift, with antihermitian generator $`C(\gamma^{ij})`$ for $`e_i e_j^T-e_j e_i^T`$, where

```math
C(G)=\tfrac18\sum_{\alpha\beta}G_{\alpha\beta}c_\alpha c_\beta .
```

Indeed the commutator with $`c_\alpha`$ is $`-(G c)_\alpha/2`$. After removing this action the residual rotations commute with all $`c`$'s and act only on $`\mathcal K_I`$. The decomposition of the finite module under Spin(9) is

```math
\mathcal S=(V_2\oplus\Lambda^3)\oplus {\rm RS}_{128},
```

using the standard decomposition of the eight-oscillator space. The last term is a gamma-traceless vector-spinor. The parity assignment here is internal to the Clifford factor. This use of the representation is on a **positive band of the relative theory**, distinct from the free trace multiplet.

Let $`u=e_1+i e_2`$, $`Y=u\cdot X`$, and consider $`\psi=\Pi_I\mathrm{Tr}\,Y^l\Omega`$. For every $`\eta`$ with $`\eta^T\gamma_u=0`$, the annihilation identity $`(\eta\cdot c)\psi=0`$ follows from

```math
[Q_\beta,\mathrm{Tr}\,Y^l]=-il(\gamma_u)_{\beta v}
                      \mathrm{Tr}\,(T_cY^{l-1})\theta_{cv}.
 \tag{3}
```

The eight independent conditions define one vacuum line in $`\mathcal S`$. On that line the two-point function of the $`c`$'s is $`1+i\gamma^{12}`$ by pairing in planes of $`\gamma^{12}`$. Hence $`C(\gamma^{12})`$ has eigenvalue $`2i`$. This is the unique weight-two line, spanned by $`u\otimes u`$ in $`V_2`$. Thus $`\psi=u^{\otimes2}\otimes w`$. Its Spin(9) highest weight is $`(l,0,0,0)`$. Since every raising operator also kills $`u^{\otimes2}`$, the vector $`w`$ is a highest vector of weight $`(l-2,0,0,0)`$ or zero. Compact-group decomposition identifies a map $`U_I:V_k\to\mathcal K_I`$ with $`w=U_I u^{\otimes k}`$. One can see this just in the finite span obtained by taking all Clifford components of $`\Pi_I L_h\Omega`$ as $`h`$ varies.

Consequently for all $`h\in V_l`$,

```math
\boxed{\displaystyle
 \Pi_I L_h\Omega = (1\otimes U_I)\,
         \frac{\partial_i\partial_j h}{l(l-1)}
       \quad\text{in } V_2\otimes\mathcal K_I .}
 \tag{4}
```

This is the isometric splitting of two slots of a traceless tensor. Equivariance extends the highest vector identity to the full space. The spectral Gram matrix of $`U_I`$ is $`d\mu_l\,1_{V_k}`$ on $`I`$ by Schur's lemma and this isometry. All degrees now carry a distinct residual representation $`V_{l-2}`$, which proves orthogonality across degrees for every descendant formed on the Clifford factor.

## 3. Two contractions of the same variation

Take real orthonormal $`a,b`$ perpendicular to the 12-plane and put

```math
A=a\, (u\cdot x)^{l-1},\qquad
 B=(u\wedge a\wedge b)(u\cdot x)^k .
```

With $`\mathcal D_{\alpha\beta}=\{Q_\alpha,[Q_\beta,\mathrm{Tr}\,Y^l]\}`$ the core identities are

```math
P_A=\frac{i}{16l}\,\gamma^{a1}:\mathcal D,\qquad
 J_B=-\frac{i}{16l(l-1)}\,\gamma^{1ab}:\mathcal D ,
 \tag{5}
```

where the colon in the displayed mathematics contracts equal ordered spin indices. To verify them, the momentum or commutator terms in $`\mathcal D`$ involve $`\gamma^j\gamma_u`$ and $`\gamma^{jp}\gamma_u`$ respectively. Pairing with $`\gamma^{a1}`$ selects only $`j=a`$ in the first with coefficient 16. Pairing with $`\gamma^{1ab}`$ selects only $`F_{ab}`$ in the second with the same coefficient when $`a,b`$ are coordinate axes in increasing order. For the derivative of the color word let

```math
K_{cd}=\sum_{j=0}^{k}\mathrm{Tr}\,(T_cY^j T_dY^{k-j})
       =(l-1)\mathrm{STr}\,(T_cT_dY^k).
```

The derivative contribution contracted against $`G`$ is $`-l K_{cd}\theta_c^T\gamma_u G\gamma_u\theta_d`$. The two gamma sandwiches are $`2\gamma_u\gamma^a`$ and $`2\gamma_u\gamma^a\gamma^b`$. This gives exactly the two spin terms of (1). The magnetic moment uses

```math
\mathrm{STr}\,(X_a Y^k F_{bu})=
 \frac{1}{k+1}\mathrm{Tr}\,(Y^{k+1} F_{ab}) .
```

Indeed the $`k+1`$ positions of $`X_a`$ telescope against $`[X_b,Y]`$. Its partner with $`X_b`$ has the same value, so the full alternating sum with $`X_i B_{ijp}`$ is $`2(k+3)/(k+1)`$ times this last ordinary trace without the prefactor. Thus the radial primitive gives the factor $`1/(l-1)`$ in (5).

On the band each paired $`\mathcal D`$ on $`\Omega`$ acts by $`8H C(G)`$ on $`\psi`$. The first generator sends $`u^{\otimes2}`$ to $`a\otimes u+u\otimes a`$. The second sends it, up to a fixed phase, to $`\sqrt2(u\wedge a\wedge b)`$. For the latter assertion, the generator has magnetic components of weights $`\pm1`$, and only the final weight one is available in the even factor. Under the transverse Spin(7) the input bivector is in its 21, while the weight-one subspace consists of a vector 7 from $`V_2`$ and a 21 from the three-form. The map therefore has the stated tensor shape. Its norm on the unit vacuum is one, since with $`D=1+i\gamma^{12}`$ the Wick contractions give

```math
\left\|\sum G_{\alpha\beta}c_\alpha c_\beta |0\rangle\right\|^2
 =2\sum G_{\alpha\beta}(DGD^T)_{\alpha\beta}=64 ,
 \qquad G=\gamma^{1ab}.
```

Here $`G`$ anticommutes with $`\gamma^{12}`$ and is orthogonal. With $`\|u^{\otimes2}\|=2`$ and $`\|u\wedge a\wedge b\|=\sqrt2`$ this fixes the coefficient. The phase can be fixed once on the three-form summand of $`\mathcal S`$.

The shift $`A=u(u\cdot x)^{l-1}`$ follows directly from $`P_{\nabla h}=i[H,L_h]`$, including the kinetic symmetrization. In all cases we get the band map

```math
\boxed{\displaystyle
 \Pi_I\mathcal O\Omega=
 \frac{1\otimes U_I}{2l(l-1)}
 \left[
 \big(\partial_i\partial_j h+iE(\partial_i A_j+\partial_j A_i)\big)
 \oplus \big(\sqrt2 E B\big)
 \right] .}
 \tag{6}
```

The notation $`E`$ on the right means spectral multiplication **after** $`U_I`$, and the common phase in the second summand is absorbed. Taking norms proves (2). The cross term between the mass and shift is required even in linear response.

## 4. Why the null frames span

The short argument uses the Koszul identity on polynomial forms. Put $`w=x^\flat\wedge`$, $`j=\iota_x`$ and let $`D_0=9`$. Use $`wj+jw=|x|^2`$ as a bilinear polynomial identity over the complex numbers. The norm on coefficient space remains Hermitian. All nonzero complex null vectors are real rotations and complex rescalings of $`e_1+i e_2`$. Orthogonality against all such frames can equivalently be checked by bilinear contraction since the frames include their conjugates. A polynomial vanishing on the null cone is divisible by $`|x|^2`$ by irreducibility and the complex Nullstellensatz. A homogeneous harmonic polynomial so divisible is zero by trace orthogonality.

If a harmonic co-closed vector $`A`$ of degree $`m=l-1`$ annihilates the frames, its value on a null $`u`$ is orthogonal to $`u^\perp`$ including $`u`$. Thus $`wA`$ vanishes on the cone. Since $`\Delta(wA)=2dA`$, with $`dA`$ harmonic, trace subtraction gives

```math
wA=|x|^2 dA/(2m+D_0-2).
```

Apply $`\delta`$ to both sides. We have $`\delta dA=0`$ and $`\delta w A=(D_0+m-1)A`$, hence
$`(D_0+m-1)(2m+D_0-2)A=2j dA`$. Applying $`j`$ implies $`jA=0`$, whence $`jdA=(m+1)A`$. These constants are unequal, so $`A=0`$.

For a closed co-closed degree $`k`$ polynomial three-form $`B`$, the frame contractions test $`jB`$ on the two transverse slots. Insertion of $`u`$ again gives zero, so $`jB`$ vanishes on the whole $`u^\perp`$ at null $`u`$ in the sense of restriction of a two-form. Thus $`wjB`$ vanishes there. Now $`\Delta(wjB)=2d jB+2w\delta B=2(k+3)B`$. As before,

```math
wjB=\frac{k+3}{2k+D_0}|x|^2 B .
```

But $`(wj)^2=|x|^2 wj`$, and the displayed coefficient lies strictly between zero and one. This forces $`B=0`$. This proves completeness of the tested polarizations without a branching assumption on higher tensor powers.

## 5. Domain of the calculation

Use the selfadjoint singlet realization with common square and strongly commuting energy projections as a hypothesis. Choose smooth invariant cutoffs $`\chi_R`$ at radius $`R`$ with first derivative bounded by $`C/R`$. For $`L=L_h`$ the vectors $`Q_\beta\chi_R L\Omega`$ converge to $`[Q_\beta,L]\Omega`$ in norm since the cutoff derivative costs at most a constant times the $`(l-1)`$st power of position on the receding shell. Hence $`H^{1/2}\chi_R L\Omega`$ is Cauchy. This defines $`\Pi_I L\Omega`$ for any compact positive band and gives the annihilator identity even if $`L\Omega`$ has infinite norm. Multiplying the second variation acting on $`\Omega`$ by $`\chi_R`$ on the left instead gives

```math
Q_\alpha\chi_R[Q_\beta,L]\Omega
    -[Q_\alpha,\chi_R][Q_\beta,L]\Omega .
```

After band projection the first term converges by boundedness of $`\Pi_I Q_\alpha`$, the second tends to zero by the $`(l-2)`$nd power bound. Products on compact sets are legitimate by local ellipticity of the zero-energy equation. Symmetric placement of the cutoff in the shift adds only a term with the same vanishing derivative bound. Use the same argument on the summed diagonal variation for $`[H,L]`$. Exhausting the positive axis gives the stated equality of locally finite measures. This procedure leaves zero-frequency contact terms undetermined.

For a finite sum of degrees only the highest moment assumption is needed. No summability in $`l`$ is presumed. In particular, a formal plane wave with complex null transverse momentum is generally unbounded and has not been applied to the state. The identity uses polynomial coefficients. At rank two odd single-trace null powers vanish identically. Equation (6) then makes all these odd-$`l`$ sources silent on positive bands.

[Back to the collection](../README.md)
