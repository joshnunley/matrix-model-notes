# When does one conserved odd charge force the full family?

**Proof draft** · [Tensor methods](README.md) · [Finite certificates](../checks/charges.py)

Take matrix mechanics with an ordinary kinetic term, the squared commutator potential and arbitrary symmetric matrices in the linear fermion coupling. Ask for one nonzero conserved odd observable in the graded class below. At one nonzero separation, also require a unique lowest state of the neutral connecting modes, after removing the constituent spins.

The proposed converse gives $`s=2(d-1)`$ and $`d=2,3,5,9`$, with all $`s`$ dynamical charges. It is a restriction on coefficients inside a specific Hamiltonian class. It neither explains why there is an odd conserved observable nor selects nine from those four sizes.

The dimensions and supersymmetries themselves are familiar. See [Fröhlich, Graf, Hasler, Hoppe and Yau](https://arxiv.org/abs/hep-th/9904182) and [Baez and Huerta](https://arxiv.org/abs/0909.0551). The question here runs from a single conservation law to the possible interactions.

## 1. The search space

Take $`N\ge2`$, $`d\ge2`$, $`V=\mathbb R^d`$ and an even-dimensional real Euclidean spin flavor space $`S`$ of dimension $`s`$. Each $`X_i`$ is a traceless Hermitian matrix. Choose a real trace-orthonormal color basis $`T_a`$ with Hermitian bracket $`[T_b,T_c]=(T_bT_c-T_cT_b)/\mathrm i=f_{abc}T_a`$. Use this bracket on color matrices and ordinary commutators between operators. Write $`\mathrm{ad}\,X`$ for the bracket with $`X`$ on the left. The momenta are $`P_i^a=-\mathrm i\,\partial/\partial X_i^a`$, and $`\{\theta_{au},\theta_{bv}\}=\delta_{ab}\delta_{uv}`$. Use the full irreducible complex Clifford module, including both parities, and smooth compact gauge singlets. For any symmetric $`A_i:S\to S`$ write $`A(x)=\sum_i x_i A_i`$ and set

```math
 F_{ij}=[X_i,X_j],\quad
 \mathcal V=\tfrac12\sum_{i \lt j}|F_{ij}|^2,\quad
 Y(X)=-\sum_i A_i\otimes\mathrm{ad}\,X_i,\quad
 H=\tfrac12 P^2+\mathcal V+\tfrac i2\theta^tY(X)\theta.
```

Repeated color indices use the trace pairing. Write $`G=G_{\rm orb}-\tfrac i2[\theta,\theta]`$, where $`G_{\rm orb}=\sum_i[X_i,P_i]`$ and $`[\theta,\theta]^a=f_{abc}\theta_b^t\theta_c`$. The physical core satisfies $`G\psi=0`$, or equivalently equivariance of spin-valued functions under simultaneous color rotations.

Take a real odd gauge-invariant symbol smooth at the origin of weight $`7/2`$ in the grades $`1,2,3/2`$ on $`X,P,\theta`$. This is the lowest weight at which momentum times an odd field can occur. Quantize with no other terms. The general possibility is

```math
       Q=\theta^t(a(P)+W(X)),\qquad
       a(P)=\sum_i a_i\otimes P_i ,
```

where $`a_i\in S`$ and $`W`$ is quadratic, equivariant and otherwise unspecified. The momentum coefficient uses only the identity in color, by simplicity of the complexified adjoint. The weights exclude higher odd degrees. The hypothesis is $`[H,Q]=0`$ on singlets with $`Q\ne0`$ there.

## 2. Two derivative tests determine the entire quadratic term

On tuples whose common commutant is scalar, arbitrary normal first derivatives of singlet sections with zero value are available, by a transverse disk and equivariant extension. Such tuples are open dense, as witnessed by one diagonal matrix of simple spectrum and a second with nonzero entries off the diagonal. The minor certifying the dimension of the common commutant stays nonzero on an open dense set. The first derivative in the commutator is $`i\theta^t(Y(X)a(P)-dW_X(P))`$. Thus

```math
       dW_X(P)=Y(X)a(P)\quad\text{if}\quad \sum_i[X_i,P_i]=0.      \tag{1}
```

We only use polynomially specified horizontal fields, so their identities extend by continuity to singular tuples.

First take $`P=X`$. This determines $`2W=Y(X)a(X)`$, so $`a\ne0`$. For any symmetric matrix $`M`$ take $`P=MX`$. Differentiating the radial formula in (1) gives $`Y(P)a(X)=Y(X)a(P)`$. For a diagonal projection on one coordinate, the coefficients of $`[X_i,X_j]`$ give $`A_i a_j=-A_j a_i`$ for $`i\ne j`$. This holds in any orthonormal basis, so a rotation by $`\pi/4`$ in each coordinate plane gives a single vector $`\lambda=A_i a_i`$ independent of $`i`$. Thus for a linear $`a:V\to S`$ and an alternating $`h:\Lambda^2V\to S`$,

```math
   A(x)a(y)=\langle x,y\rangle\lambda+h(x,y),\qquad
                    W=-\sum_{i \lt j}h_{ij}\otimes F_{ij}.             \tag{2}
```

In particular $`Y(X)a(P)-dW_X(P)=-\lambda\otimes G_{\rm orb}`$. Keeping this vertical derivative is important for the next test.

## 3. Two multiplication tests

Move $`G`$ to the right in $`[H,Q]`$. After adding $`i\theta^t(\lambda\otimes G)`$ the remaining operator is multiplication by

```math
 i\theta^t\big(a(\nabla\mathcal V)+Y W\big)
 +\tfrac12 f_{abc}\left[
     (\lambda^t\theta_a)\theta_b^t\theta_c
      -\sum_i(a_i^t\theta_a)\theta_b^t A_i\theta_c\right].         \tag{3}
```

Indeed $`[i\theta^tY\theta/2,\theta]= -iY\theta`$ in column notation. Commuting the Yukawa term through the momentum contributes the negative cubic in (3). The other cubic is from the spin part of Gauss. There is no Laplacian of $`W`$ by (2). At regular tuples all fermion values can occur as values of physical sections. Thus (3) vanishes as a full matrix, and its homogeneous parts vanish separately.

Three different colors with a nonzero structure constant test the completely symmetric spin coefficient in the cubic term. Equivalently

```math
   \sum_i (a_i^t u)(u^t A_i u)=(\lambda^tu)|u|^2
                               \quad\text{for every }u\in S .     \tag{4}
```

In the first term of (3) use only two orthonormal directions $`x,y`$ with matrices $`B,C`$. The coefficient of $`[B,[B,C]]`$ is $`A(x)^2a(y)-a(y)`$, since $`\nabla_C\mathcal V=-[B,[B,C]]`$. Take noncommuting matrices and compare powers of their sizes. Therefore

```math
             A(x)^2a(y)=a(y)\quad (|x|=1,\ y\perp x).              \tag{5}
```

Now $`|a(y)|=|h(x,y)|=|a(x)|`$ for any orthonormal pair. Restricting to any two-plane and rotating the basis proves $`a^ta`$ is a positive scalar identity. Normalize $`Q`$ to make $`a`$ an isometry. By alternation and (5),

```math
                       |h(x,y)|^2=|x\wedge y|^2 .                 \tag{6}
```

This equality is only on simple bivectors. Its distinction from an isometry on all bivectors is what leaves room for the smaller spin spaces.

## 4. The complete area prescription

Put $`S=a(V)\oplus Z`$, and identify $`a(V)`$ with $`V`$. Evaluating (4) on $`Z`$ gives $`\lambda=a(l)`$ for some $`l\in V`$. Symmetry of $`A(x)`$ in (2) fixes the component of $`h`$ in $`a(V)`$,

```math
       h(x,y)=a(x)\langle l,y\rangle-a(y)\langle l,x\rangle+c(x,y),
                      \qquad c(x,y)\in Z.                          \tag{7}
```

To see uniqueness subtract this formula and pair with $`a(z)`$. The difference would be alternating in the first two and symmetric in the last two slots, hence zero by the two braid words for the same interchange. Next insert $`u=a(y)+rz`$ in (4), $`z\in Z`$, and compare $`r^2`$. The $`Z,Z`$ block of $`A(y)`$ must be $`\langle l,y\rangle I_Z`$. All entries of the interaction are now determined. With $`h_x y=h(x,y)`$ and $`t=\langle l,x\rangle`$,

```math
 \boxed{\quad A(x)=a h_x^t+h_x a^t+tI_S
       =\begin{pmatrix}x l^t+l x^t-tI_V & c_x^t\\ c_x&tI_Z\end{pmatrix} .\quad} \tag{8}
```

Equations (6) and (7) suffice, as the following square calculation shows. In particular $`|l|\le1`$ by using a plane through $`l`$.

**Sufficiency and the square.** Conversely start with an isometry $`a`$, a vector $`l`$ and an alternating $`h`$ as in (6), (7), and set $`A`$ by (8). Take $`Q`$ as in (2). On the entire core, before taking singlets,

```math
                            Q^2=H+\langle X(l),G\rangle ,
           \qquad X(l)=\sum_i l_i X_i .                            \tag{9}
```

Here are the details.

* The momentum square gives $`P^2/2`$. The mixed scalar from $`-\sum_{i \lt j}h_{ij}F_{ij}`$ and $`a(P)`$ is $`\sum_{ij}l_i\langle [X_i,X_j],P_j\rangle`$ by (7). Moving derivatives past this contraction gives no scalar divergence since the structure constants are alternating.
* Keep the output color of the bracket first when differentiating the quadratic term. Differentiating $`F_{ij}^c`$ in $`X_i^b`$ gives $`f_{cbe}X_j^e`$. Thus the term is $`i\sum_{ij} f_{cbe} X_j^e (a_i^t\theta_b)(h_{ij}^t\theta_c)`$, or $`i\sum_{ij}f_{ebc} X_j^e (a_i^t\theta_b)(h_{ji}^t\theta_c)`$. Symmetrizing the spin indices gives $`A_j-l_j I`$ by (8). This is exactly the Yukawa term and the spin part of the stated Gauss term.
* The square of the multiplication term is $`\tfrac12\|\sum_{i \lt j}h_{ij}\otimes F_{ij}\|^2`$. The symmetric form $`h^th-I`$ on $`\Lambda^2V`$ is a four-form. Indeed it vanishes on squares of simple bivectors by (6). Polarize first in the second vector to kill pairs with the first vector repeated, then polarize in the first vector to get alternation in positions one and three. Along with alternation within each pair this suffices. Its contraction with $`\langle F_{ij},F_{kl}\rangle`$ vanishes by Jacobi and the invariant color metric. This leaves exactly $`\mathcal V`$.

The four-form freedom is the elementary linear algebra behind [modifications of curvature operators that preserve sectional curvatures](https://arxiv.org/pdf/1403.2117#page=2). Here Jacobi makes it invisible to the full potential, while the interaction with the real fermions can still see it. Since $`Q`$ preserves singlets, (9) proves conservation there. This completes the converse, including the gapless cases. Nothing about the higher supercharges was used in this part.

## 5. The entire mass spectrum from one conserved observable

For unit $`x`$ let $`U=a(x^\perp)`$, $`n=d-1`$, $`t=l^tx`$. The compression of $`A(x)`$ to $`U`$ is $`-tI`$, and the compression to $`U^\perp`$ is $`tI`$ since $`c_x x=0`$. In this decomposition,

```math
     A(x)=\begin{pmatrix}-tI&D^t\\D&tI\end{pmatrix},
              \qquad D^tD=(1-t^2)I_U .
```

The last assertion follows from (6) on $`x\wedge x^\perp`$. Choose $`x`$ perpendicular to $`l`$ to get $`s\ge2n`$. Singular vectors, then continuity, give the exact multiset

```math
          \mathrm{spec}\, A(x)=
              \{(-1)^{[n]},(+1)^{[n]},(l^tx)^{[s-2n]}\}.           \tag{10}
```

Thus the extra modes all have the same signed mass, a linear function of separation. They cannot be both massive and neutral in their ground filling even at one separation. In the oscillator realization each occupied complex root fermion contributes one unit of charge relative to the subtraction $`s/2`$ for the link. A gapped neutral ground state has exactly $`s/2`$ negative eigenvalues. Alternatively, a gap on the full sphere forces this by continuity and antipodal symmetry. Either hypothesis sets $`s=2n`$.

## 6. Reading uniqueness on the neutral space

One can impose the link condition entirely on physical states. Freeze a nonzero separation along $`x`$ and omit the diagonal slow fermion factor. The residual color circle acts on the connecting degrees of freedom. Use units of the boson frequency.

Write $`e=s-2n`$. This is even. In units of the link frequency the $`2n`$ real transverse oscillators have ground energy $`n`$ and exciting net charge $`k`$ costs at least $`|k|`$. Each real two-plane is a pair of complex circular excitations with opposite charges. The fermion energy at occupation numbers $`m_j\in\{0,1\}`$ is $`\sum_j\lambda_j(m_j-1/2)`$ with the eigenvalues (10). The fermion charge is $`\sum_j m_j-s/2`$, with sign depending on root orientation. In the neutral sector the following states have energy zero. Leave the oscillators in their ground state, occupy the designated $`n`$ levels at $`-1`$ and choose any $`e/2`$ of the extra $`e`$ levels at $`l^t x`$. These are the lowest fermion energies at half filling since $`|l^tx|\le1`$. Changing the filling by $`k`$ can lower the fermion energy by at most $`|k|`$, so the neutral energy cannot be negative even using the oscillators.

Consequently there are at least $`\binom e{e/2}`$ orthogonal neutral ground states, exactly this many if $`|l^t x| \lt 1`$. For $`e=0`$ the sole fermion minimum on the **entire** Fock space has half filling and the oscillator ground is unique. Thus one neutral fast line at even a single direction forces $`e=0`$ and conversely. A neutral lowest energy of zero by itself does not. This concerns the frozen link only. It says nothing about a normalizable ground state of the full matrix dynamics.

## 7. Which sizes survive?

For $`s=2n`$, (10) implies $`A(x)^2=|x|^2 I`$. Polarization gives a symmetric Clifford system. On complexification, the commuting involutions $`\mathrm i A_{2k-1} A_{2k}`$, $`1\le k\le\lfloor d/2\rfloor`$, have simultaneous eigenspaces of equal dimension because $`A_{2k-1}`$ flips just the corresponding sign. Thus $`2^{\lfloor d/2\rfloor}`$ divides $`2(d-1)`$. Direct inspection through $`d=9`$ leaves $`2,3,5,9`$. At $`d=10,11`$ the divisor already exceeds the dimension and doubles every two steps thereafter. [Explicit real generators](../checks/_clifford.py) exist in each surviving case.

Here is a direct verification of the full family using (6)–(9). For $`u\in S`$ write $`p_i(u)=u^t A_i u`$. In a basis diagonalizing $`A_d`$, the two halves both have dimension $`n`$. The other $`n`$ matrices have off-diagonal blocks $`L_i,L_i^t`$. For each $`b\in\mathbb R^n`$, the $`L_i b`$ are orthogonal of length $`|b|`$ by Clifford anticommutation. Thus for $`u=(a_+,b)`$,

```math
 |p(u)|^2=(|a_+|^2-|b|^2)^2+4\sum_i(a_+^t L_i b)^2=|u|^4 ,
```

where the sum runs over $`i \lt d`$. For unit $`u`$ let $`a(x)=A(x)u`$. It is isometric. Taking $`l=p(u)`$ gives $`a(l)=u`$ by orthogonal projection. Define $`h(x,y)=(A(x)A(y)-(x,y)I)u`$. It obeys (6) by the Clifford law, and the component (7) follows from the symmetry argument there. For $`z\perp a(V)`$, comparison of the quadratic coefficient in $`|p(u+t z)|^2=|u+t z|^4`$ gives $`l\cdot p(z)=|z|^2`$. Since $`|p(z)|=|z|^2`$, this implies $`p(z)=l|z|^2`$. Polarizing gives exactly the missing $`Z,Z`$ block in (8).

Hence (9) applies to every unit $`u`$. Extending linearly and polarizing gives

```math
 \tfrac12\{Q_u,Q_v\}=(u,v)H
```

on the gauge singlets. Conversely, (2) implies $`a_i=A_i\lambda`$ for the original normalized charge since $`A_i^2=I`$. This exhausts charges in the stated class. Multiplying the commutator part of each charge by a constant coupling rescales the quartic term by its square and the Yukawa term by the coupling.

## 8. Finite checks and a control

[The certificate script](../checks/charges.py) uses (2), the fully symmetrized coefficients of (4) and the coordinate-plane instances of (5). This is a necessary linear system for the $`ds+s`$ unknown entries of $`a,\lambda`$. It tests integer columns in its kernel and obtains a rank lower bound by reduction modulo 1009. A nonzero minor modulo the prime is nonzero over the reals. The explicit kernel columns give the matching upper bound. The script also normal-orders the square of one charge in each case with three colors and unit structure constant.

| $`(d,s)`$ | Equations by variables | Certified rank | Kernel dimension |
| --- | ---: | ---: | ---: |
| $`(2,2)`$ | $`14\times6`$ | 4 | 2 |
| $`(3,4)`$ | $`68\times16`$ | 12 | 4 |
| $`(5,8)`$ | $`400\times48`$ | 40 | 8 |
| $`(9,16)`$ | $`2688\times160`$ | 144 | 16 |
| $`(4,10)`$ | $`440\times50`$ | 49 | 1 |

For the last row take $`l=(3/5)e_1`$ and let $`Z`$ have six orthonormal directions indexed by coordinate pairs. Send each $`e_i\wedge e_j`$ by $`c`$ to its direction, scaled by $`4/5`$ when the pair contains 1 and by one otherwise. The omitted squared length is supplied by the first two terms of (7), so (6) holds. There are **four** extra masses $`3x_1/5`$ and six neutral choices at half filling. The rank certificate and explicit square give one conserved row. This isolates the role of uniqueness in the proposed converse.

[Back to tensor methods](README.md)
