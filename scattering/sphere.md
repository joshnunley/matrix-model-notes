# A continuum limit for the proposed angular kernel

**Conditional on the kernel** · [Channel calculation](transfer.md) · [Check](../checks/sphere.py)

Take the calibrated two-pole formula of [the preceding note](transfer.md) as an input, extended also to identical unordered splits. In the latter case the input includes a direct and an exchange pole. This note concerns the resulting family of angular operators. For a physical interpretation the leading low-energy coefficient must first exist at each fixed rank. The argument supplies no uniformity for exchanging that limit with $`N\to\infty`$.

## 1. Units, polarization and exchange

Let $`H`$ denote the relative free energy. For fixed integer $`N`$, set

```math
         L=\sqrt N/\lambda,\qquad NH=\lambda^2 E,\quad E=P^2/2
```

on dilated free states. Thus the invariant mass squared is $`\lambda^2 P^2`$. At rank split $`a+b=N`$ take $`x=a/N,\ m=x(1-x),\ h=m^{7/4}`$. The physical transverse momentum of particle one is $`\lambda\sqrt m\,P n`$, $`n\in S^8`$. Define

```math
 v(x,n)=(2x-1,\,2\sqrt m\, n)\in S^9,\qquad z=v(x,n)\cdot v(x',n').
```

Use one polarization copy in the transported spin frame, assuming the kernel there is scalar on spin. Choose exchange phases so that $`F(1-x,-n)=F(x,n)`$.

Work fiberwise at fixed $`P>0`$. The coefficient of interest in $`-\mathrm i(S-I)`$ is the one multiplying $`\lambda^9`$, with $`\lambda\downarrow0`$ first. On a compact positive $`P`$ band this only inserts a bounded scalar weight in the angular calculation.

With $`c+d=N`$, $`x'=c/N`$, the two denominators in [the transfer formula](transfer.md) satisfy $`D_{1,2}=N^2(1\pm z)/2`$. The radial energy delta contributes $`2\pi |S^8|P^7/(2\pi)^9=P^7/(840\pi^4)`$ in probability-area convention. The additional factor from changing $`L^9`$ to $`\lambda^{-9}`$ is $`N^{-9/2}`$. Thus in the unordered direct sum with full exchange covers the entry is

```math
 \frac{P^9}{105 N\sqrt{\sigma_{ab}\sigma_{cd}}}\,
              \frac{h(x')h(x)}{1-z^2},\qquad \sigma_{ab}=1+\delta_{ab}.
```

Here both the direct and exchange terms on the same channel are included. To use the full grid $`x=a/N`$, $`1\le a \lt N`$, put $`F(x,n)=\sqrt{N\sigma_{ab}/2}\,u_{ab}(n)`$ for $`a\le b`$ and extend by exchange. This map is isometric for measure $`N^{-1}\sum_x d\nu(n)`$ with $`d\nu`$ probability on $`S^8`$. There are $`2/\sigma_{ab}`$ copies of a column. The resulting kernel is

```math
          A_N(x',n';x,n)=\frac{P^9}{210}\,
                    \frac{h(x')h(x)}{1-z^2}.                       \tag{1}
```

The expression applies also when one or both pairs have equal ranks. Reversal invariance of the kernel projects automatically onto exchange-even functions. This computation assumes a consistent phase choice across ranks. Arbitrary independent phase conventions must be undone for coherent rank tests.

## 2. A quantitative continuum limit

Embed grid functions isometrically in $`dx\,d\nu`$ by taking them constant on the intervals of length $`1/N`$ centered at the grid points and zero on the omitted ends. Extend operators by zero on the orthogonal complement. Strip the factor $`P^9/210`$ and write $`G(x',x)`$ for the angular kernel $`h(x')h(x)/(1-z^2)`$ with values in $`L^2(d\nu'\,d\nu)`$. Then the extended grid coefficients satisfy

```math
 \begin{split}
  \|G_N-G\|_{\rm HS}&=O(N^{-1}),\\
  \lim_{N\to\infty} N^2\|G_N-G\|_{\rm HS}^2
     &=\tfrac1{12}\big(\|\partial_1G\|_2^2+\|\partial_2G\|_2^2\big)>0 .
 \end{split}                                                       \tag{2}
```

These norms agree on the full and exchange-even spaces because the kernels kill odd inputs and have even outputs.

Indeed write the scalar pole as half the sum of $`1/(1\pm z)`$. For $`t=n\cdot n'`$ we have $`1\pm z\ge4\sqrt{mm'}(1\pm t)`$ and $`|\partial_x z|\le m^{-1/2}\sqrt{1-z^2}`$. Thus

```math
 |\partial_x G|\ \lesssim\
   \big(m^{1/4}(m')^{5/4} + m^{1/2}m'\big)
           \sum_{\pm}(1\pm t)^{-3/2} .
```

The square of the last factor is integrable against $`(35/32)(1-t^2)^3dt`$. Dominated convergence gives a continuously differentiable Hilbert-space-valued kernel up to both edges where $`G`$ vanishes. The grid rule is nearest-point interpolation including zero values at both endpoints. Uniform first-order Taylor expansion and the centered second moment of each cell prove (2), with negligible contribution from half cells. The constant is positive by nonconstancy. Same-rank and reversed-rank blocks alone cost $`O(N^{-1})`$ in operator norm by the row and column bound, and $`O(N^{-1/2})`$ in Hilbert–Schmidt norm, despite their singular angular kernels.

The unitary map from $`dx\,d\nu`$ to probability area $`d\mu`$ on $`S^9`$ is multiplication by $`\sqrt B/h`$, where

```math
    B=\int_0^1 h(x)^2dx=35\pi/32768,\qquad
    d\mu(v)=B^{-1} h(x)^2 dx\,d\nu(n).
```

Consequently the continuum coefficient is the operator

```math
   \boxed{\displaystyle
     (A_\infty f)(v')=\frac{\pi P^9}{196608}\!
           \int_{S^9}\frac{f(v)}{1-(v'\cdot v)^2}\,d\mu(v) .}       \tag{3}
```

The estimate (2) concerns the coefficient at each radial momentum and one polarization. Its operator-norm consequence extends to a radial $`L^2`$ band with bounded $`P`$. It gives no bound on the remainder of a microscopic scattering experiment.

## 3. The inverse and its degeneracy

On even spherical harmonics of degree $`j`$, (3) has eigenvalue

```math
     a_j(P)=\frac{\pi P^9}{172032}\binom{j+7}{7}^{-1}.             \tag{4}
```

For a direct calculation use $`C_j^4(z)/C_j^4(1)`$ and probability weight proportional to $`(1-z^2)^{7/2}`$. On even tests the pole can be replaced by $`1/(1-z)`$. Put $`\alpha=7/2`$. The normalized Rodrigues formula moves $`j`$ derivatives onto the pole with multiplier $`1/[2^j(\alpha+1)_j]`$. The boundary terms vanish, and the integral left has weight $`(1-z)^{\alpha-1}(1+z)^{\alpha+j}`$. Taking the ratio to the $`j=0`$ integral gives $`j!/(2\alpha+1)_j`$ and the mean is $`8/7`$. This is consistent with the graviton partial waves in [Guerrieri, Murali, Penedones and Vieira, (C2)](https://arxiv.org/pdf/2212.00151#page=10), including the coupling $`8\pi G_{11}=16\pi^5`$ in the present units.

In particular the inverse of $`A_\infty/a_0`$ on even smooth functions is

```math
          \frac1{7!}\prod_{k=-3}^3\left(\sqrt{-\Delta_{S^9}+16}+k\right).
```

The operator $`A_\infty`$ gains exactly seven angular derivatives, with a positive eigenvalue in every even degree. Its square has finite trace since the multiplicity grows as $`j^8`$, while its own trace diverges. The reduced rotation symmetry includes directions mixing rank fraction with transverse momentum. Its derivation uses neither a continuum ansatz for the measure nor an assumed interpolation of an unscaled matrix amplitude. A proof of full Lorentz covariance would also have to handle boost generators, other processes, and finite energies. No such assertion or rank-uniform soft remainder follows here.

## 4. A normalization check on the full angular norm

The relative constant in (2) can also be evaluated in closed form,

```math
 \lim_{N\to\infty} N\|G_N-G\|_{\rm HS}/\|G\|_{\rm HS}
            =\sqrt{\frac16\left(\frac{56}{5}+\frac{128}{189}\right)} .
```

For $`k(z)=1/(1-z^2)`$, $`\|G\|^2=B^2\,\mathbb E k^2=B^2(48/35)`$. At fixed $`v,z`$, the transverse component of $`v'`$ has zero mean and covariance $`(1-z^2)/9`$ times the transverse projection. Hence the cross term in the derivative square vanishes. The two contributions to $`\|\partial_x G\|^2/\|G\|^2`$ are

```math
  \mathbb E(h'/h)^2=56/5,\qquad
  \mathbb E(1/m)\frac{\mathbb E[(1-z^2)(k')^2]}{9\,\mathbb E k^2}
     =\frac{32}{7}\frac4{27},
```

with $`x`$ distributed as $`h^2/B`$. Each follows by a beta integral. [The numerical check](../checks/sphere.py) computes the interpolation error by direct quadrature, tests the harmonic eigenvalues and compares ordered with unordered normalization on 574 pairs of splits. The quadrature is numerical, with no interval control over the angular singularities.

[Finite-rank splitting](splitting.md) · [Scattering notes](README.md)
