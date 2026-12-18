# When the two area slots can be exchanged

**Supporting argument for [free separation](free-pair.md), §5.** A row space $`U`$ and a spin space $`S`$ now have the same dimension $`s`$. They need no prior identification. The cost data at this stage give

```math
 A_x^t A_x=|x|^2 T,\qquad T>0,\qquad\mathrm{tr}\,T=1,\qquad
 W(x,y)=J_x A_{\Omega_x y}.
```

Here $`W`$ is alternating bilinear, $`J_x`$ is a smooth symmetric involution for $`x\ne0`$, and $`\Omega_x`$ is symmetric positive on $`x^\perp`$ with kernel $`\mathbb R x`$. It is homogeneous of degree one for positive dilations. We derive a round area norm, a symmetric Clifford action and bounds on the remaining spin coupling.

## 1. Differentiate at fixed area

Put $`O_x=A_x T^{-1/2}`$. This is linear in $`x`$ and orthogonal for unit $`x`$, so polarizing on both sides gives

```math
 O_xO_y^t+O_yO_x^t=2(x,y)I_S,\qquad
 O_x^tO_y+O_y^tO_x=2(x,y)I_U .
```

For unit $`x`$ and nonzero $`z\perp x`$, put $`u=\Omega_x z`$, $`v=\partial_t|_{t=0}\Omega_{x+tz}z`$ and $`J'_z=(dJ)_x(z)`$. Since $`W(x+tz,z)`$ is constant, differentiation gives

```math
 J_xJ'_z=-O_vO_u^t/|u|^2,\qquad (v,u)=0,\qquad (v,x)=-(z,u).
```

The last two identities follow respectively from constant length and the moving kernel. Write $`L_{ab}=O_aO_b^t`$. For the normalized trace $`\tau`$ specified in §2 we have

```math
 \tau(L_{ab}L_{cd})=(a,b)(c,d)-(a,c)(b,d)+(a,d)(b,c).
```

Thus for $`w\perp x`$,

```math
 \tau\big((O_xO_w^t)^t J_xJ'_z\big)
      =\frac{(z,\Omega_x z)}{|\Omega_x z|^2}(w,\Omega_x z).
      \tag{A}
```

As a function of $`z`$ the left side is linear. The vector on the right paired with $`w`$ therefore depends linearly on $`z`$. On an eigenbasis of $`\Omega_x`$ in $`x^\perp`$ that vector equals $`z`$, so it equals $`z`$ everywhere. Every transverse vector is an eigenvector. The scalar eigenvalue is the same at any two unit axes because an orthonormal pair in their common plane has the same $`W`$ up to sign. It follows that $`\Omega_x=\kappa |x|P_{x^\perp}`$ with $`\kappa>0`$.

## 2. Why a four-form cannot spoil the calculation

The symmetric matrices on $`S\oplus U`$ with off-diagonal blocks $`O_x,O_x^t`$ satisfy the Clifford relations. Write $`L_{ab}=O_a O_b^t`$ on $`S`$. For $`d\ne4`$ the four-factor contraction on $`S`$ agrees with the Clifford formula in §1. It suffices to check orthonormal basis entries. Repeated indices reduce to scalar or skew terms. For four different indices, conjugating by $`L_{ab}`$ with one of the four indices and one outside the set changes the sign, giving zero trace. This uses only even Clifford operations, so it respects $`S`$.

In dimension four take the product of the four different Clifford generators on $`S\oplus U`$ and restrict to $`S`$. It is a symmetric involution commuting with every $`L_{ab}`$. If both signs occur, use the mean of the two separately normalized traces on its two eigenspaces. The four-distinct trace is then zero. This weighted contraction suffices for (A), which is an auxiliary linear test independent of the trace used in the Hamiltonian.

If only one sign occurs, the span of $`L_{ab}`$ for distinct basis directions is three-dimensional. In fact each such matrix equals up to sign the matrix for the complementary pair. The three $`L_{1j}`$, $`j=2,3,4`$, are mutually anticommuting complex structures, and the product of two different ones is up to sign the third. At a fixed $`x`$, the linear map $`z\mapsto J_x J'_z`$ on $`x^\perp`$ takes values in this span since $`(v,u)=0`$ by constant length of $`W(x+t z,z)`$. It is injective, because $`(x,v)=-(z,\Omega_x z) \lt 0`$ and $`O_v O_u^t`$ is invertible for $`z\ne0`$. Thus its image is the entire span. But conjugation by $`J_x`$ negates this image by differentiation of $`J_x^2=I`$. It must fix the product of any two negated matrices, a contradiction. This rules out the single-sign exception.

## 3. Identify the two spaces

On perpendicular unit directions $`x,y`$, alternation gives $`J_xO_y=-J_yO_x`$. Right multiplication by $`O_y^t O_x`$ yields $`J_xO_x=J_yO_y`$. This also propagates to any unit direction $`a`$ in this plane. Take the positively rotated pair $`(a,b)`$ from $`(x,y)`$. Then $`W(a,b)=W(x,y)`$, so $`J_aO_b=J_xO_y`$, and $`O_b^t O_a=O_y^t O_x`$ by the polarized identity. Multiplying gives $`J_a O_a=J_x O_x`$.

Thus $`K=J_xO_x`$ is one fixed orthogonal map $`U\to S`$. The linear map $`G_x=O_x K^t`$ equals $`J_x`$ on unit directions and so is symmetric Clifford. With $`F=KT^{1/2}`$,

```math
 A_x=G_x F,\qquad
 W(x,y)=\tfrac{\kappa}{2}(G_xG_y-G_yG_x)F,\qquad
 \rho=FF^t>0,\qquad \mathrm{tr}\,\rho=1 .
```

Here $`\rho`$ denotes the row weight, unrelated to the radial variable of the separation calculation. Nothing forces it to commute with $`G`$.

## 4. Bound the signed masses

Set $`\kappa=1`$ by dilation. The mixed coefficient computed in §2 of the main note gives $`\ell_i=\mathrm{tr}\,(\rho G_i)`$, using skew symmetry of products of three distinct generators. For unit $`x`$, the eigenvalues of $`G_x`$ come in opposite pairs since a perpendicular generator exchanges its sign spaces. Therefore $`|\ell| \lt 1`$. In a perpendicular orthonormal frame $`\{y_j\}_{j=1}^n`$ set

```math
 P=\sum_jG_{y_j}\rho G_{y_j},\qquad B_x^{\rm ext}=PG_x+G_xP,\qquad
 M_x=G_x B_x=P+G_x P G_x+\ell(x)G_x .
```

The middle expression follows by inserting the recovered $`A,W`$ into the spin pencil. The proposed upper bound is $`M_x\le I`$.

To prove the upper bound first replace $`\rho`$ by $`u u^t`$ for a unit $`u`$ without imposing its first moments. Then $`P`$ projects onto the orthonormal list $`a_j=G_{y_j}u`$. Direct anticommutation gives

```math
                  (a_i,G_x a_j)=-t\delta_{ij},\qquad
                            t=u^t G_x u .
```

The product of three different symmetric Clifford matrices is skew. On the two sign spaces of $`G_x`$ the matrix $`P+G_xPG_x`$ is twice the compression of $`P`$. The projected vectors have Gram matrices $`(1\mp t)I/2`$. The upper bound there is therefore $`1\mp t`$, including when one projection vanishes. In operator form $`P+G_xPG_x\le I-tG_x`$. Averaging the bound in a spectral decomposition of $`\rho`$ gives

```math
 0 \lt G_x B_x^{\rm ext}\le I-\ell(x)G_x,\qquad
 M_x\le I,\qquad \mathrm{tr}\,M_x=2n,\qquad
 I+M_x\ge(1-|\ell|)I.
```

Strict positivity of $`P`$ gives the first strict inequality. The trace uses $`\mathrm{tr}\,P=n`$ and $`\mathrm{tr}\,G_x=0`$. Thus $`s\ge2n`$, and at equality every $`M_x`$ is the identity. Away from equality a negative eigenvalue of $`M_x`$ is allowed.

[Static cost](static-cost.md) · [Back to free separation](free-pair.md)
