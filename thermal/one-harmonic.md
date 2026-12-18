# One harmonic suffices for a nonreal thermal Pfaffian

**Proposed refinement of the [nine-pulse example](README.md).** For the ungauged continuum BFSS conventions there, the very first bosonic harmonic together with the zero modes already gives a complex thermal Pfaffian at every $`N\ge2`$. In two colors the leading phase on this family is an explicit constant times a nine-dimensional determinant.

This tests the statement following [Batra, Lin and Tang v2 (2.32)](https://arxiv.org/pdf/2606.18396v2#page=8). Their conjugation under time reflection still reverses the nonconstant modes at zero gauge field. The computations below do not challenge the leading static **gauged** operator. The normalized thermal **ungauged** Pfaffian for a static history is positive in the Hermitian continuum convention of [the monodromy calculation](README.md). Identifying the source of any reported static negative values would require the corresponding implementation and sign convention.

## 1. Degree nine

Use a circle of length $`2\pi`$ and set $`M=\partial_t-\mathrm{ad}\,(X_i)\gamma_i`$, with the free Pfaffian divided out. Let $`K=\partial_t^{-1}(M-\partial_t)`$. In Fourier components $`r,s\in\mathbb Z+1/2`$, its entries are $`i\mathrm{ad}\,(X_{i,r-s})\gamma_i/r`$. Write $`F(X)`$ for the normalized Pfaffian and take its logarithm near zero. The [continuum justification](README.md#3-continuum-and-regulator-check) gives

```math
[\lambda^9]\log F(\lambda X)=\tfrac1{18}\mathrm{Tr}\, K^9.
```

Conjugation sends $`X`$ to $`-X`$. All smaller odd coefficients vanish by spin trace. For the ninth, the spin trace on the ordered product is $`-16\epsilon_{i_1\ldots i_9}`$ with the chosen gamma orientation. This makes the imaginary coefficient a signed volume in the spatial data. If the entire history uses fewer than nine independent spatial directions the Pfaffian is real at **all** strengths, since inversion on its span can be extended by a complementary reflection if needed to produce an element of $`SO(9)`$.

## 2. Two colors

Label the nine spatial axes in consecutive triples by $`(a,f)`$ with $`a=1,2,3`$ and $`f=0,c,s`$. Set $`X_{a,f}=\sigma_a h_f/2`$ with $`h=(1,\cos t,\sin t)`$. Then

```math
c_2=[\lambda^9]\mathrm{Im}\,\log F(\lambda X)
 =16\pi^6-\tfrac{200}{3}\pi^4-\tfrac{35035}{18}\pi^2
 \simeq -10321.80064907. \tag{1}
```

More generally let $`X_i=\sum_{a,f} Z_{(a,f),i}\sigma_a h_f/2`$. The answer is $`c_2\det Z`$ by multilinearity and the alternating spin trace. Thus within the first-harmonic family maximal spatial rank is necessary and sufficient for a nonreal Pfaffian at all sufficiently small nonzero strengths. No claim of a constant phase at large fields follows.

Here are details for reproducing the exact number. Replace $`(1,\cos t,\sin t)`$ temporarily by $`(1,e^{it},e^{-it})`$. The determinant of the change back per color is $`i/2`$. The three determinants together, the spin factor $`-16`$, the $`1/18`$ and the nine cyclic choices of a starting letter multiply to $`i`$. Use the first constant letter as anchor, leaving $`8!`$ orders. For an order $`w`$ let $`f_j`$ be its frequencies and $`a_j`$ its colors, and put $`b_j=\sum_{k \lt j} f_k`$. Write $`(J_a)_{bc}=\epsilon_{abc}`$. The real coefficient is

```math
c_2=\sum_{w}\mathrm{sgn}\,(w)\mathrm{tr}\,_3(J_{a_1}\cdots J_{a_9})
 \sum_{r\in\mathbb Z+1/2}\prod_{j=1}^9(r-b_j)^{-1}.
```

For a specified offset list let $`m_l`$ be the multiplicity of $`l`$. At pole $`l`$, take the coefficient of $`t^{m_l-h}`$ in $`\prod_{k\ne l}(l-k+t)^{-m_k}`$ for the order-$`h`$ partial fraction. Sum over offsets and signed orders. The total coefficients of poles of orders $`2,4,6,8`$ are $`-35035/18,-200,120,0`$. Odd orders contribute zero by symmetric summation, including the principal values of the simple poles. Even half-integer sums give $`2(2^h-1)\zeta(h)`$. This proves (1) using the finite integer and rational enumeration in [the checker](../checks/harmonic.py).

An independent check rotates all three $`(c,s)`$ planes. The spin transformation $`R(t)=\exp(t\sum_a\gamma_{a,s}\gamma_{a,c}/2)`$ conjugates the constant cosine gamma into the rotating combination. Since $`R(2\pi)=-I`$, the transformed fermions are **periodic** with the added constant connection $`R^{-1}\dot R`$. Summing the degree-nine trace on its integer modes agrees to better than $`10^{-7}`$ at cutoff 18. A separate direct Fourier check with only the two antiperiodic modes $`\pm1/2`$ gives the nonzero coefficient $`-61440`$ exactly, which converges toward (1) as more modes are included. These are two different truncations.

## 3. An order with only two moving factors for every $`N\ge3`$

Embed the traceless three-color matrices

```math
H_1,\ldots,H_6=(E_{ab}+E_{ba},\,i(E_{ab}-E_{ba}))_{1\le a \lt b\le3},
 \quad H_7=E_{11}-E_{22},\quad H_8=E_{11}-E_{33}
```

in $`N`$ colors, using lexicographic pair order. Take the nine spatial entries

```math
(H_7\cos t,\ H_8\sin t,\ H_1,\ldots,H_7).
```

In this normalization the degree-nine imaginary coefficient is

```math
\begin{aligned}
 c_N={}&(988416+16128(N-3))\pi^2
 +(84096-384(N-3))\pi^4\\
 &+\tfrac{48384-768(N-3)}5\pi^6+\tfrac{39168}{35}\pi^8 .
 \end{aligned}\tag{2}
```

This is nonzero at every integer $`N\ge3`$ by transcendence of $`\pi`$ and the nonvanishing top coefficient. Changing the gamma orientation reverses both (1) and (2).

For verification put $`J_a=i\mathrm{ad}\, H_a`$. Anchor the cosine and put the sine $`j`$ places later, $`1\le j\le8`$. Sum the color trace over signed orders of the seven intervening and remaining static labels, with the sign of the **static permutation**. These numbers $`T_j`$ are symmetric under $`j\leftrightarrow9-j`$ and the first four are

```math
(2592,2592,144(12-N),144(12+N)).
```

The calculation only needs $`N=3,4`$. Products of adjoint actions of the embedded matrices act on the upper square block as at $`N=3`$, vanish on the complementary square block, and give $`N-3`$ repetitions on each rectangular side. The traces are therefore affine in $`N`$. The finite checker antisymmetrizes over subsets of static labels on either side of the sine and traces the two products. The remaining sign is $`(-1)^{j-1}`$. The cosine frequency $`+1`$ and sine frequency $`-1`$ contribute $`i/4`$, and reversing both frequencies doubles the result after $`r\mapsto-r`$. Hence

```math
c_N=-4\sum_{j=1}^8(-1)^{j-1}T_j
 \sum_{r\in\mathbb Z+1/2} r^{-(9-j)}(r-1)^{-j}.
```

The same rational partial fractions give (2). Direct matrices at $`N=3`$ and four positive and four negative thermal modes give $`37868640.203`$ compared with the continuum $`37868640.281`$.

[Back to the collection](../README.md)
