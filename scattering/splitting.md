# The finite-rank breaking of the continuum partial-wave degeneracy

**A consequence at the level of the first soft coefficient.** On the sphere in [the continuum kernel](sphere.md), each even degree $`j`$ splits into $`S^8`$ degrees $`0\le l\le j`$ when the continuous latitude is replaced by integer ranks. The relative eigenvalue shifts decay with different powers in different parts of the same multiplet. The endpoints of the rank interval are only one source of error. There is also a universal diagonal term that survives when the endpoints are suppressed. We derive both terms without a fit. The connection to the dynamical problem inherits the assumptions of the fixed-rank calculation.

## 1. Prediction

Drop the common factor $`P^9/210`$. Write $`m=x(1-x), h=m^{7/4}, B=35\pi/32768`$. Fix an even $`j`$ and a transverse harmonic of degree $`l\le j`$ with probability-area norm one. Its continuum rank function in the $`dx`$ norm is proportional to $`h F`$, where

```math
  F(x)=(4m)^{l/2} C_{j-l}^{4+l}(2x-1),\quad
  I=\int_0^1 m^{7/2} F^2\,dx,\quad
  I_N=\frac1N\sum_{a=1}^{N-1}(m^{7/2} F^2)(a/N) .
```

This follows by separating the spherical Laplacian in the last nine coordinates, or by harmonic extension of the transverse tensor with traces removed. The rank parity is $`(-1)^l`$. Let $`b_{jl,N}`$ denote the finite-rank eigenvalue near $`b_j=(8B/7)/\binom{j+7}{7}`$ in this sector. It is isolated and simple for all sufficiently large $`N`$ on one fixed transverse harmonic, by [operator norm convergence](sphere.md) and the continuum spectrum.

The proposed asymptotic formula is

```math
 \boxed{\displaystyle
 \frac{b_{jl,N}}{b_j}-1
    =\frac{I_N-I}{I}
       +\frac{d_*}{N^7 b_j I}\int_0^1 F(x)^2\,dx
       +o(N^{-7}),\qquad
 d_*=\frac{35}{4096}\frac{720\,\zeta(7)}{(2\pi)^6}.}             \tag{1}
```

It also holds for the Rayleigh quotient on the sampled continuum mode. All asymptotics here are for fixed $`j,l`$. The first term has leading power $`q+1=9/2+l`$ with coefficient

```math
          2\zeta(-q)\,4^l C_{j-l}^{4+l}(1)^2/I,\qquad q=7/2+l.
```

Indeed the integrand of $`I`$ is $`m^q`$ times a polynomial, and both ends give the same contribution. For a cutoff monomial $`x^q\psi(x)`$ with $`\psi=1`$ near zero and smooth compact support on the half-line, the grid error is $`\zeta(-q)N^{-q-1}`$ up to arbitrary inverse powers. This follows by Mellin inversion of $`\psi`$, moving the contour through the zeta pole giving the integral, and the cutoff pole at zero giving the stated error. Equivalently apply Poisson summation to a localized even power and use the zeta functional equation. Higher endpoint coefficients are obtained one power at a time from Taylor expansion.

For $`l=0,1,2`$ the endpoint contribution dominates asymptotically. For $`l\ge3`$ the diagonal term dominates. In particular the three parts of $`j=2`$, of transverse dimensions $`1,9,44`$, approach the same eigenvalue with powers $`9/2,11/2,13/2`$ respectively. The endpoint coefficient at $`(2,0)`$ equals **54** times that at $`(0,0)`$ by the addition formula. Consequently, even the ratio of these two eigenvalues has a rank-grid correction of order $`N^{-9/2}`$. It must be accounted for before interpreting small deviations from the continuum ratio as evidence about the dynamics.

## 2. Angular reduction and the diagonal

On even inputs replace $`1/(1-z^2)`$ by $`1/(1-z)`$ under the sum or the integral. Let $`P_l(t)=C_l^{7/2}(t)/C_l^{7/2}(1)`$, $`m_y=y(1-y)`$ and

```math
 a=1-(2x-1)(2y-1),\quad b=4\sqrt{mm_y},\qquad
 K_l(x,y)=\frac{35}{32}\int_{-1}^1\frac{(1-t^2)^3 P_l(t)}{a-bt}\,dt .
```

The symmetric rank kernel is $`h(x)h(y)K_l(x,y)`$ on rank parity $`(-1)^l`$. In its Rayleigh numerator on $`hF`$ the integrand is

```math
         T(x,y)=m^{7/2}m_y^{7/2} F(x)F(y) K_l(x,y).
```

In the interior $`T`$ is smooth except for a smooth multiple of $`(x-y)^6\log|x-y|`$. That multiplier on the diagonal is exactly $`35 F(x)^2/4096`$. To see this, set $`A=a/b`$. Polynomial division gives a polynomial in $`A`$ plus

```math
           (1-A^2)^3 P_l(A)\log\frac{A+1}{A-1}
```

inside the common factor $`35/(32b)`$. Since $`a^2-b^2=4(x-y)^2`$ and $`b(x,x)=4m`$, the logarithm has coefficient $`-2`$ at $`\log|x-y|`$, giving the stated cancellation of **all** powers of $`m`$ on the diagonal. The highest singular coefficient is independent of the transverse degree before multiplication by $`F^2`$.

Write $`D`$ for the grid rule minus the continuum integral in one variable. The key two-variable estimate is

```math
                 D_xD_y T=d_* N^{-7}\int F^2 + o(N^{-7}).           \tag{2}
```

First localize by smooth cutoffs away from the endpoints. Subtracting the continuous $`y`$ integral gives an arbitrarily small inverse power after applying $`D_x`$, because integration in $`y-x`$ makes that integral smooth. In the grid sum over $`y`$, the singularity always lies on the $`x`$ grid. For smooth compactly supported $`g`$ the local grid error on $`u^6\log|u|\,g(u)`$ with spacing $`\Delta`$ is

```math
   \Delta^7\,\frac{720\zeta(7)}{(2\pi)^7}\,2\pi\,g(0)+O(\Delta^{15/2}).
```

Indeed, with Fourier phase $`-i\xi u`$, the transform at large frequency has leading term $`720\pi |\xi|^{-7}g(0)`$. Differentiate the localized transform of $`\log|u|`$ six times, or differentiate the power law in its exponent. The error from $`g-g(0)`$ with a cutoff is $`O(|\xi|^{-8}(1+\log|\xi|))`$ by separating $`|u|\le |\xi|^{-1}`$ and integrating by parts eight times on the complement. The leading logarithm transform follows also from the principal-value derivative $`1/u`$. Sum the nonzero frequencies by Poisson summation. The bounds are uniform on bounded smooth cutoff families. Applying this at $`u=x-y`$ and then summing over $`y`$ proves the interior version of (2).

### Uniformity at the corners

Here are details for extending the computation over the full square. At a single endpoint away from a same-end corner, expand the angular resolvent in $`b/a`$. By parity and orthogonality the first surviving power is $`l`$, followed by increments of two. Thus $`T=x^q`$ times a smooth function at $`x=0`$ for interior $`y`$. Near an opposite-end corner the two endpoint factors multiply. Smooth localization therefore gives a negligible double discrepancy by high-order summation in the smooth variable or two factors $`O(N^{-q-1})`$.

Near $`x=y=0`$ use a dyadic partition in $`\max(x,y)`$ implemented with smooth cutoffs on a square, and analogously at $`(1,1)`$. On a piece of size $`\rho`$ write $`x=\rho X,y=\rho Y`$. Then $`T`$ equals $`\rho^{6+l}`$ times a family uniform in the following sense.

* With $`X,Y`$ both bounded below, the rescaled $`a/\rho,b/\rho`$ are smooth and $`b/\rho`$ stays positive. The division just used gives smooth functions plus a smooth multiple of $`(X-Y)^6\log|X-Y|`$, with uniform bounds on the smooth factors. There is no $`\log\rho`$ in the ratio defining the logarithm.
* If $`X`$ is sufficiently small compared with $`Y`$, the $`b/a`$ expansion converges on a fixed larger patch. The rescaled expression is $`X^q`$ times a uniformly smooth family, with $`Y`$ bounded away from zero. Interchange $`X,Y`$ for the other region.

For $`\rho\ge N^{-1}`$ use the previous grid calculation with spacing $`(N\rho)^{-1}`$. The leading term on this patch is exactly the corresponding part of (2), and the residual is bounded by $`C\rho^{8+l}(N\rho)^{-15/2}`$. For the second type of patch the smooth-variable discrepancy gives this bound directly. The errors sum to $`O(N^{-15/2})`$. On smaller patches the discrepancies are bounded by $`C\rho^{8+l}`$, since the quadrature is empty for sufficiently small patches and all integrals are bounded on the scaled domain. The omitted leading terms sum to $`O(N^{-8-l})`$ as well. This proves (2).

## 3. Passage to eigenvalues

The numerator of the sampled Rayleigh quotient is exactly

```math
              b_j I+2b_j(I_N-I)+D_xD_y T
```

by the continuum eigenfunction equation. Divide by $`I_N`$. The products of two endpoint discrepancies are $`O(N^{-9-2l})`$, giving (1) for this quotient.

The residual of the sampled mode at $`b_j`$ has norm $`O(N^{-4})`$. In fact the one-variable quadrature error in $`m^{7/2} F(x)h(y) K_l(x,y)`$ is $`O(N^{-4})`$ uniformly at each grid $`y`$. Here is one proof using a fourth derivative in $`x`$. In the interior its absolute integral is bounded by the local logarithm representation. At a corner of size $`\rho`$ the rescaled row has prefactor $`\rho^{17/4+l/2}`$, from the two weights, $`F(x)`$ and the inverse denominator. With both rescaled variables bounded below, four $`X`$ derivatives are integrable uniformly. At $`X`$ small the behavior is $`X^q`$, still integrable after four derivatives. At $`Y`$ small the expansion gives a bounded factor $`Y^{7/4+l/2}`$, smooth in the other variable. Hence the $`L^1_x`$ derivative contributions are bounded by $`C\rho^{5/4+l/2}`$ and sum uniformly. At isolated endpoints and opposite corners the previous expansion suffices. The row and its first three derivatives vanish at both endpoints for each fixed interior $`y`$. Four integrations by parts and Poisson summation give the bound.

For a normalized trial vector the squared orthogonal leakage out of the isolated eigenspace is bounded by the squared residual divided by a fixed gap squared. The sampled norms stay positive and the spectral norms are bounded. The Rayleigh quotient therefore differs from the isolated eigenvalue by $`O(N^{-8})`$, sufficient for (1). This argument does not assert a gap uniform in the partial-wave degree.

## 4. Numerical check

[The splitting calculation](../checks/splitting.py) uses direct finite-rank matrices, evaluating the degree-zero angular integral by polynomial division and generating higher degrees by the three-term recursion. The small deviations, sampled norms and Rayleigh residuals use 184-bit Arb ball arithmetic. Double-precision diagonalization is used for a separate check on the isolated sector and its gap. At $`(j,l)=(2,2)`$ the first endpoint power alone gave a poor prediction at $`N=128`$. The actual shift was about 52 percent of it. After subtracting the independent grid normalization, the remaining double discrepancy divided by the prediction in (2) was 0.999704. At $`N=256`$ this ratio was 0.999926. This is the opposite-sign cancellation expected from the two terms. These tests probe the kernel in [the angular calculation](sphere.md). The code computes the ratios from Rayleigh quotients. It also compares double-precision eigenvalues and residuals. It does not simulate matrix dynamics.

[Scattering notes](README.md)
