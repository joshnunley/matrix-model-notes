# What the variational numbers mean

[Observable](README.md) · [Polynomial evaluator](evaluate.py) · [Spin columns](spin/contact_static.hpp)

The logical gap is the identification of a subtracted stationary form with a term of the physical scattering operator. This note specifies the inputs to the numerical argument so that the arithmetic and the interpretation can be challenged separately.

## Angular normalization

Put $`d=9`$, $`t=n^tXn`$, $`A=nn^t t`$ and $`D=n(Xn)^t+(Xn)n^t`$. On the unit sphere, conjugation by $`M=I-2nn^t`$ takes $`X`$ to $`X-2D+4A`$. The fourth harmonic of this field is

```math
 \varphi=4(A+aIt+bD+cX),\qquad
 a=-\frac1{d+4},\quad b=-\frac2{d+4},\quad c=\frac2{(d+4)(d+2)} .
```

Indeed, to homogenize the right side insert $`|n|^2`$ on the degree-two terms and $`|n|^4`$ on the constant. Its Laplacian vanishes. The three coefficients to cancel are $`2+2(d+4)a`$, $`4+2(d+4)b`$, $`4b+4(d+2)c`$. Subtracting the projection leaves only angular degrees zero and two.

Conjugate again. The tensors $`A,It`$ are fixed, while $`D`$ goes to $`-D+4A`$. The fourth harmonic of $`M\varphi M`$ is therefore $`q\varphi`$ with $`q=1+4b+4c`$. Its mean is $`\alpha X`$, where the second and fourth spherical moments give

```math
 \alpha=4\left(\frac{2q}{d(d+2)}+\frac{2(-b-2c)}d+c\right).
```

Taking the inner product with the unit $`X`$ shows $`\alpha=\|\varphi\|^2=d_0`$, since conjugation is self-adjoint and $`\varphi`$ is an orthogonal projection. The probabilities for the normalized transported packet are thus $`(\alpha,1-\alpha-q^2,q^2)`$ at degrees $`(0,2,4)`$. [The short script](../../checks/contact.py) computes them with rational arithmetic.

## Variational inputs

Let $`H`$ be the relative Hamiltonian, $`H[Z]`$ its energy form and $`\rho`$ the Frobenius length of the three-by-nine relative position matrix. Let $`r`$ be its largest singular value, $`z=1-r^2/\rho^2`$, and $`v=\rho^2/r^2-1`$. Work in the total Spin(9) representation of dimension 44. The two inputs used here are as follows.

**First input.** For any admissible comparison field $`\Psi`$ with the prescribed exterior terms through order seven, there is a finite part $`b(\Psi)`$ with the surface subtraction below, and

```math
 (43200/11)^2 c=\sup_Z\big(2\mathrm{Re}\,\langle Z,H\Psi\rangle-H[Z]\big)-b(\Psi).
```

The supremum is over compact smooth tests of that type. This assumption includes the identification of $`c`$ in the [packet expansion](README.md) and its independence of the interior trial.
**Second input.** The weighted Hardy bound in this sector is assumed to take the form

```math
 H[Z]\ge c_{\rm H}\int (1+2z/3)\rho^{-2}|Z|^2,\qquad c_{\rm H}=\tfrac12(2\sqrt{91/46}-1)^2.
```

The first assumption would require control of the incoming and outgoing waves at threshold, elimination of the fast complement through the needed orders, matching of the exterior solution and a limit in the energy norm. The second requires a lower bound on the full spin sector. Neither follows from the finite spin Gram calculation.

Taking $`Z=0`$ gives the lower bound. Completing the square in the dual weight gives the upper bound. Since $`0\le z\le2/3`$, the chord bound $`(1+2z/3)^{-1}\le1-6z/13`$ implies

```math
 -b(\Psi)\ \le\ (43200/11)^2 c\ \le\
 c_{\rm H}^{-1}\int r^2(1+7v/13)|H\Psi|^2-b(\Psi).
```

Use different admissible trials for the two sides. The local forms and residual norms in the files are divided by $`U_* = |S^8|d_0/(256\sqrt2)`$, where $`|S^8|=32\pi^4/105`$ and $`d_0=320/1573`$. For each displayed trial, each line of its `.value` file is a pair of rationals $`a,b`$ representing $`a+\pi b`$. The first line gives the local form, the second a residual integral. The lower witness uses the simpler residual weight $`\rho^2`$ and its residual is unused. The upper witness uses the shape weight in the displayed bound.

| Quantity after division by $`U_*`$ | Approximate value |
| --- | ---: |
| Local form on the lower trial | $`-12\,995\,770.5724`$ |
| Local form on the upper trial | $`73\,413\,354.0059`$ |
| Weighted residual on the upper trial | $`15\,054\,069\,528.7658`$ |

These values explain why the lower estimate gives a sign while the upper estimate remains loose. [The interval script](../../checks/contact.py) uses the rational pairs directly and rounds the final inequalities outwards.

## Trial representation

Use the largest-axis coordinates with two transverse rows $`Y`$ of length eight, $`w=\sqrt2\,r`$, $`\tau=w^{-3/2}`$ and $`x_1,x_2`$ the singular values of $`\sqrt w\,Y`$. Write $`v_i=2\tau^2 x_i^2`$, $`v=v_1+v_2`$, and $`\Delta=(1-v_1)(1-v_2)`$. The physical field on this chart is proportional to

```math
 r^3 (w/\pi)^4 e^{-(x_1^2+x_2^2)/2}\Delta^2
 \sum_{j,d}\tau^j Q_{jd}\,f_{jd}.
```

The columns $`Q_{jd}`$ are the terms of order $`j\le7`$ and transverse polynomial degree $`d`$ obtained by multiplying the order-seven half-density series by $`\Delta^{-5/2}`$ and truncating. The vacuum means through those orders are specified in [contact_static.hpp](spin/contact_static.hpp). These means are analytic inputs to the recurrence. The Gram generator groups the resulting spin and differentiated columns into four parity classes.

For each column the initial $`f_{jd}`$ is $`(1-v^4)^2`$ for $`v \lt 1`$ and zero elsewhere. A witness row has fields `region index m n k coefficient`. The zero-based index selects $`(j,d)`$ in sorted order of the undifferentiated columns. Add the coefficient times $`\tau^{2m}v^n(v_1v_2)^k`$. Region 1 uses the whole chart. Region 0 multiplies this addition by $`(1-v)^2`$ and restricts it to $`v \lt 1`$. Each file contains 1,420 variations. They are supplied as trial functions. Their optimality is immaterial to the inequality.

[The evaluator](evaluate.py) applies the differential expression to the full polynomial in each region, using exact rational polynomial operations. It integrates the finite part and weighted square after reducing the two transverse singular values. In particular the Euler derivative at fixed physical transverse position acts on a term of degree $`d`$, including the Gaussian and prefactor, by

```math
 7-\tfrac32j+\tfrac12d-\tfrac12(X_1+X_2)
 -3T\partial_T+X_1\partial_{X_1}+X_2\partial_{X_2},
 \quad X_i=x_i^2,\quad T=\tau^2 .
```

## Why the boundary matters

The field grows at infinity. The ordinary quadratic energy integral diverges. The proposed reduction retains a constant term in the largest-radius cutoff and two extra terms. In the half-density convention write $`V`$ for the comparison map, $`\varphi`$ for the degree-four input, and

```math
 V(r^\beta\varphi)=r^\beta\sum_i\tau^i P_i(\beta),\qquad
 H\Psi=w r^4\sum_{j\ge8}\tau^j R_j .
```

Let $`(\cdot,\cdot)_0`$ be the spin and transverse contraction normalized by $`|S^8|d_0`$. Let $`m_j`$ be the normalized vacuum mean at order $`2j`$ of the actual trial. The convention used in the code is

```math
 \begin{aligned}
 d_{10} &=m_5-25165600027/832+3(m_4+2800560715/2288),\\
 \frac{b(\Psi)}{|S^8|d_0}
 &=\frac{\mathrm{FP}_{M\to\infty}\int_{r \lt M}\langle\Psi,H\Psi\rangle}
          {|S^8|d_0}\\
 &\quad+2^{-17/2}\left[-\sum_{i=0}^{4}(P_i'(4),R_{12-i})_0-15d_{10}\right].
 \end{aligned}
```

The prime differentiates the incoming radial degree. At total order twelve, $`r^{16}w\tau^{12}dr=2^{-17/2}dr/r`$. Moving radial derivatives onto a smooth outer cutoff can leave a constant from one Euler derivative, whose logarithmic integral is $`-1`$. The scalar indicial polynomial $`44-\beta(\beta+7)`$ has derivative $`-15`$ at $`\beta=4`$. These facts motivate the subtraction. Verifying the full prescription, including the two rational vacuum offsets and cancellation of the logarithmic term, is essential for a physical claim. The numerical comparison by itself cannot establish that prescription.
