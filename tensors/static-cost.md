# The static cost of a separated pair

**Supporting calculation for [free separation](free-pair.md), §§4–6.** We first compute the measure on the physical slice. Then we evaluate the coefficient of the inverse-square potential after optimization of the connecting modes. For $`n=d-1`$ and $`s`$ real spin labels per color, the proposed estimate is

```math
             U(e)\ge \frac{s-2n}{16}\ge0
```

at every unit direction $`e`$. This is a local coefficient. The argument passing to the lower bound for general sequences of states is in §6 of the main note.

## 1. Slice and scaling

View the $`SU(2)`$ coordinates as a real $`3\times d`$ matrix. On the open set where the largest singular value $`r`$ is simple, rotate the corresponding left singular axis to the third color. Write $`X_3=r e=Rx`$ for the spatial vector in this row. Choose its sign on the open hemisphere of the box. The two other rows $`Y_1,Y_2`$ lie in $`e^\perp`$ and have residual simultaneous color rotation. Use a local orthonormal tangent frame to write these as a $`2\times n`$ matrix $`Y`$. On a bounded transverse tube at large $`R`$ one has $`\|Y\| \lt r`$.

The differential has horizontal parts $`dr,dY`$ with ordinary squares in a parallel frame at the point. Its remaining squared length is

```math
                    |r\zeta-Y\,de|^2+|r\,de-Y^t\zeta|^2 ,
```

where $`\zeta`$ are the two color tilts. Relative to $`d^d X_3\,d^{2n}Y`$ and the invariant axis measure the Jacobian is $`j=r^2\det(1-YY^t/r^2)`$. In the angular and tilt coordinates the inverse metric is

```math
 r^{-2}\begin{pmatrix}
 L(Y^tY/r^2)&2(Y^t/r)(1-YY^t/r^2)^{-2}\\
 2(Y/r)(1-Y^tY/r^2)^{-2}& L(YY^t/r^2)
 \end{pmatrix},\qquad L(Z)=(1+Z)(1-Z)^{-2}.
```

This follows by inverting two by two on singular vectors. In the equivariant quadratic form, the orbit derivatives are skew spin generators $`G_\alpha^{\rm tilt}=\pm\sum_j\theta_{\alpha j}\theta_{3j}`$ with signs matching the tilt convention. A frame rotation in $`e^\perp`$ uses the corresponding horizontal boson derivative. These replacements follow by differentiating the equivariance rule. The residual circle is already included in the transverse rows. Using the gradient form first avoids choosing an ordering of noncommuting frame derivatives.

Conjugate by $`j^{1/2}`$ to flat slice measure. The extra potential is $`\Delta\log j/4+|\nabla\log j|^2/8`$ in the radial and transverse variables, with radial Laplacian $`\partial_r^2+n r^{-1}\partial_r`$. Angular and tilt derivatives of $`j`$ are zero in the horizontal frame. To leading order the fast Laplacian of $`-\|Y\|^2/r^2`$ gives $`-n/r^2`$ after division by four. The radial terms from $`2\log r`$ give $`n/(2r^2)`$. Thus for $`r=R\rho`$ and $`|Y|\le L`$ this potential multiplied by $`R^2`$ is $`-n/(2\rho^2)+O(L^2/R^2)`$. The scaled angular and tilt block differs relatively from its value at $`Y=0`$ by $`O(L/R)`$.

Set $`g=\sqrt 2`$, $`z=\sqrt{gR}\,Y`$, $`\varepsilon=R^{-3/2}`$. Denote tangent directions by $`y_i`$. The scalar terms with a transverse derivative and an axial commutator, together with the axial spin term, give $`\varepsilon^{-2} H_f`$ in the scaled form of the main note. This follows from $`-\Delta_Y=-gR\Delta_z`$ and $`\|W(Rx,Y_\alpha)\|_F^2=R|\Omega_x z_\alpha|^2/g`$. The transverse spin coupling is exactly $`\varepsilon^{-1}H_1`$, where

```math
 H_1=i\sqrt g\sum_i
    \left(z_{1i}\theta_2^t B_{y_i}\theta_3
             +z_{2i}\theta_3^t B_{y_i}\theta_1\right).
```

The transverse bracket contributes $`\|W(z_1,z_2)\|_F^2/2`$. These formulas require no Clifford hypothesis.

## 2. Optimize the fast state

Now impose the conclusion of [the rigidity argument](rigidity.md) at coupling one. Here $`\Omega_x=\rho\,P_{x^\perp}`$ and $`M_e=G_e B_e`$. The spin state fills the negative half for $`B_e^{\rm ext}`$, whose sign is $`G_e`$. Subtracting $`g\ell(x)`$ times the total fast charge leaves the neutral spectrum unchanged and gives positive toggle energies and oscillator energies bounded away from zero on the chosen compact set. In the original physical representative the oscillator energy is $`g\rho`$. A change in filling has signed cost $`g\rho m`$ for an eigenvalue $`m`$ of $`M_e`$.

Measure all terms below in units of $`1/\rho^2`$.

* The Gaussian has variance $`1/(2\rho)`$ in each of $`2n`$ variables. Hence the transverse wedge contributes $`n(n-1)/8`$. The radial Gaussian derivative has squared norm $`n/(4\rho^2)`$ by the variance of $`|z|^2/2`$, giving $`n/8`$. The density term gives $`-n/2`$.
* The covariance within each fast spin row is $`\langle\theta_{\alpha i}\theta_{\alpha j}\rangle=\delta_{ij}/2`$, since the real symmetric mass couples the two rows. Thus the mean square norm of each tilt is $`s/4`$. With the kinetic factor of one half and two tilts the contribution is $`s/4`$.
* The occupied projector is $`(I-G_e)/2`$. Its derivative along a unit tangent $`y`$ is $`-G_y/2`$. The squared norm of the determinant derivative equals the squared Frobenius norm of the block mapping the occupied to the unoccupied space, since one-particle replacements are orthogonal. This is $`s/8`$ per angle, giving $`ns/16`$ after the kinetic factor.

The subtraction from optimizing the fast state is the expectation of $`H_1 H_f^{-1}H_1`$ on the neutral ground line tensored with slow spin. For each summand $`H_1`$ creates one transverse quantum and changes one occupation. The physical denominator is $`g\rho(1+m)`$, strictly positive even if $`m \lt 0`$. The combined state is neutral. Distinct oscillator coordinates are orthogonal and the inverse on this combination can be taken on the unshifted oscillator and occupation basis since the neutral projection commutes with $`H_f`$.

The squared oscillator element is $`1/(2\rho)`$, the squared fast fermion element is $`1/2`$ and the squared coupling is $`g`$. The slow bilinear has symmetric matrix $`B_y(I+M_e)^{-1}B_y`$, so it contributes half the trace by anticommutation. Including both oscillator rows gives the following net coefficient.

```math
 4U(e)=\frac{n(n-4)}2+s+\frac{ns}{4}
       -\sum_{y\perp e}\mathrm{tr}\,\big(B_y^2(I+M_e)^{-1}\big).
```

The sum uses any orthonormal tangent frame. Setting $`M_e=I`$ and $`s=2n`$ gives $`U=0`$. Below write $`x`$ for the **unit** direction and $`\rho=F F^t`$ for the row weight.

The argument identifies a geometric cost. Clifford multiplication places the $`n`$ tangent directions isometrically in each of two spin spaces of dimension $`s/2`$. The part left over in one such embedding has a compulsory overlap with the parts left over in other embeddings. A pure label tending to align the two spin spaces cannot remove both terms of this cost.

## 3. Overlaps of complementary subspaces

Write $`s=2m`$, $`k=m-n`$ and $`h=s-2n=2k`$. By the [signed mass bound](rigidity.md) we have $`k\ge0`$. Fix the spatial frame. Both $`B_y`$ and $`M_x`$ are linear functions of $`\rho`$. The contraction above makes $`U(x)`$ concave in $`\rho`$ wherever $`I+M_x>0`$, since

```math
        \mathrm{tr}\,B^2 H^{-1}
            =\sup_Z\big(2\mathrm{tr}\,(Z^tB)
                                     -\mathrm{tr}\,(Z^t H Z)\big)
```

for symmetric $`B`$ and positive $`H`$. It suffices to bound $`U`$ on unit pure rows $`\rho=uu^t`$ with $`|u^tG_x u| \lt 1`$. A full rank density is a convex combination of such rows at the chosen $`x`$. Take the columns of $`\rho^{1/2}`$ times a generic orthogonal matrix, normalize each and weight by its squared length. Almost surely none is in either proper eigenspace of $`G_x`$.

Put $`t=u^t G_x u`$. Use the two signs of $`G_x`$ and an orthonormal tangent frame to write

```math
  G_x=\begin{pmatrix}I&0\\0&-I\end{pmatrix},\qquad
  G_j=\begin{pmatrix}0&L_j\\L_j^t&0\end{pmatrix},\qquad
  u=\begin{pmatrix}\sqrt{(1+t)/2}\,a\\ \sqrt{(1-t)/2}\,b\end{pmatrix},
                     \quad |a|=|b|=1 .
```

Each $`L_j`$ is orthogonal. For every unit vector $`b`$ the $`L_j b`$ form an orthonormal list. This follows by squaring a linear combination of the $`G_j`$. The same statement holds for the transposes.

In the positive spin space put

```math
  P=\mathrm{proj}\,\mathrm{span}\,\{L_j b\}_j,\qquad
  Q_i=\mathrm{proj}\,\mathrm{span}\,\{L_j L_i^t a\}_j,\qquad
  r=|P a|^2,\qquad Z=\sum_i\mathrm{tr}\,(I-P)(I-Q_i).
```

The products inside the trace measure sums of squared overlaps between orthonormal bases. Both $`r`$ and $`Z`$ are independent of tangent frame. For $`Z`$ this follows by writing the projections as sums of outer products and making the orthogonal change of basis in each contracted index. We will prove the exact formula

```math
                 \boxed{\ 4U=h(1-r)+\tfrac12 Z.\ }                 \tag{B}
```

To see its strength, choose the first tangent direction so that $`a^t L_1 b=\sqrt r`$, by rotating the vector of components $`a^tL_j b`$. Write $`L(c)=\sum_j c_j L_j`$ for a unit tangent $`c`$. Then

```math
    (L(c)b,L(c)L_1^t a)=\sqrt r.
```

Consequently every unit vector of $`Q_1`$ has projection onto $`P`$ of norm at least $`\sqrt r`$. In operator norm $`\|(I-P)Q_1\|\le\sqrt{1-r}`$. Its transpose has the same bound. Every unit vector in the $`k`$-dimensional complement of $`P`$ therefore has squared projection of at least $`r`$ onto the complement of $`Q_1`$. Summing gives $`Z\ge kr`$. Now

```math
            4U\ge h(1-3r/4)\ge h/4,
```

which proves the lower bound after averaging the pure rows. The uniform constant is sharp. For $`n=1`$ and $`r=1`$, $`P=Q_1`$ and $`Z=k`$. Approximate the pure label by positive definite densities in a direction with $`|t| \lt 1`$. The denominator in the static term stays invertible, so the corresponding coefficients converge to $`h/16`$.

## 4. Direct proof of the identity

This derivation works with the response matrices themselves, avoiding enumeration of Clifford words. Denote $`t_y=u^tG_y u`$. For any unit $`y`$ let $`D_y`$ project onto the span of the vectors $`G_j u,G_yG_j u`$ with $`j`$ in a perpendicular orthonormal frame. These vectors come in mutually orthogonal pairs, with inner product $`-t_y`$ within each pair. The signed mass $`M_y`$ is the sum of their outer products plus $`t_yG_y`$. It is the identity on this span and $`t_yG_y`$ on its complement. Thus

```math
 B_y^2=M_y^2=t_y^2 I+(1-t_y^2)D_y,\quad
 N=(I+M_x)^{-1}=\tfrac12 I+R,\quad
 \mathrm{tr}\,N=n+\frac h{1-t^2}.
```

At $`x`$ the projection $`D_x`$ is the direct sum of $`P`$ and the corresponding $`P'`$ onto $`\{L_j^t a\}_j`$. On their complements $`R`$ acts in sign $`\sigma`$ by $`(1-\sigma t)/(2(1+\sigma t))`$, with zero action on the spans themselves.

For a tangent basis vector $`y`$, use the perpendicular frame consisting of $`x`$ and all other tangent vectors $`z`$. Expand $`(1-t_y^2)D_y`$ with the inverse two-vector Gram matrix. One member of each pair is killed by $`R`$, since it belongs to $`D_x`$. The possible survivors are $`G_x u`$ and $`G_yG_z u`$. Hence

```math
  \mathrm{tr}\, B_y^2 N=
       n+\frac{h\, t_y^2}{1-t^2}
       +(G_x u)^t R(G_x u)
       +\sum_{z\ne y}(G_yG_z u)^t R(G_yG_z u).    \tag{C}
```

The weighted projection expansion extends continuously through $`|t_y|=1`$. Since $`G_x`$ commutes with $`R`$, replace $`G_x u`$ by $`u=G_yG_y u`$. This fills in the diagonal of the ordered sum.

For all $`y,z`$ the two halves of $`G_yG_z u`$ are the scaled unit vectors $`L_y L_z^t a`$ and $`L_y^t L_z b`$. The positive halves contribute

```math
    \frac{1-t}{4}\sum_{y,z}|(I-P)L_yL_z^t a|^2
       =\frac{1-t}{4}\sum_z\mathrm{tr}\,(I-P)Q_z
       =\frac{1-t}{4}(nk-Z).
```

For the negative halves the coefficient is $`(1+t)/4`$ and the sum of squares is the same. Indeed projecting first onto the spans gives the sum of $`(a^t L_z L_y^t L_j b)^2`$ over $`y,z,j`$ in the first computation and the same sum with $`z,j`$ interchanged in the second. Thus the last two terms of (C) summed over $`y`$ contribute $`(nk-Z)/2`$. Also $`\sum_y t_y^2=(1-t^2)r`$. Insert into the neutral static expression

```math
       4U=\frac{n(n-4)}2+s+\frac{ns}4
            -n^2-hr-\frac{nk-Z}2=h(1-r)+Z/2.
```

This proves (B).

[Oscillator calculation](../checks/free_pair.py) · [Projection check](../checks/overlaps.py) · [Back to free separation](free-pair.md)
