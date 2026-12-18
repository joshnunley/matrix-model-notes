# Bounding the volume of a three-matrix index

**Proof draft 1 of 4** · [Overview](README.md) · [Next step](weak-current.md)

The [index of Berenstein and Dzienkowski](https://arxiv.org/abs/1204.2788) records orientation by a signature. Related matrix invariants appear in [Hastings and Loring](https://arxiv.org/abs/0910.5490). Here the goal is to control its integral and approximate it by a resolvent expression even when there is no uniform spectral gap. In this note traces are unnormalized unless marked $`\tau`$. Write $`C`$ for positive numerical constants that can change from line to line.

## 1. Statements

For any three Hermitian $`N`$ by $`N`$ matrices $`A`$, write

```math
 H=H_A(a)=\sigma\cdot(A-aI),\quad
 R=\sum_i(A_i-a_i I)^2,\quad
 F_k=[A_i,A_j]/i\quad ((i,j,k)\text{ cyclic}),\quad
 B=\sigma\cdot F .
```

Then $`H^2=R-B`$, suppressing the spin identity. Set

```math
 I_A(a)=\tfrac12\mathrm{Tr}\,\mathrm{sgn}\,H_A(a),\qquad
 \mathcal A=\sqrt{N\sum_k\mathrm{Tr}\, F_k^2}.
```

The index is integer except on a null set. Indeed $`\det H`$ is a polynomial with nonzero highest homogeneous part, and the spin-color dimension is even. Give the index value zero at singular points. The matrix area $`\mathcal A`$ has units of length squared. For a regular quantization it tends to the root mean square of the three projected Poisson brackets. For any measurable region $`K\subset\mathbb R^3`$ of finite volume $`V`$,

```math
 \boxed{\displaystyle
 \int_K |I_A(a)|\,da\le C\,\mathcal A\,V^{1/3},\qquad
 |\{|I_A|\ge q\}|\le C (\mathcal A/q)^{3/2}\quad(q>0).} \tag{1}
```

Consequently $`\int_{\mathbb R^3}|I_A|\le C\mathcal A^{3/2}`$ by integrality, and the matrix potential from those three directions satisfies

```math
 \tfrac12\sum_k\mathrm{Tr}\,F_k^2
 \ \ge\ \frac{c}{N}\left(\int |I_A|\right)^{4/3}. \tag{2}
```

No additive commutator offset or position bound appears. The exponents are forced by rescaling the tuple and by stacking identical fuzzy spheres, which multiplies both the index and $`\mathcal A`$ by the stack size. The constants are not optimized. This is an inequality on functions of the matrices. Fermion energy need not be positive separately.

## 2. Color heat bound and a count near zero

For all $`u>0`$ the following inequality holds in operator order on color space.

```math
 \int_{\mathbb R^3} e^{-uR(a)}\,da\ \le (\pi/u)^{3/2}I .\tag{3}
```

One direct proof uses the Fourier multiplier of the constant-connection Laplacian $`\sum_i(-i\partial_i-A_i)^2`$ on $`\mathbb R^3`$. Split the exponential into the three one-dimensional heat operators in a product with $`m`$ slices. Each individual coordinate heat kernel is a scalar Gaussian times the unitary $`\exp(i(x_i-y_i)A_i)`$ on displacements in that coordinate. Taking the norm of the composite kernel is bounded by the scalar heat convolution, by the triangle inequality. On the diagonal this is $`(4\pi u)^{-3/2}`$. Fourier inversion multiplies the estimate by $`(2\pi)^3`$ for the integral of the symbol. Trotter convergence for the finite matrices under the integral follows from the integrable majorant $`\exp(-u\sum_i\mathrm{dist}\,(a_i,\mathrm{spec}\, A_i)^2)`$ at fixed tuple. This proves (3) without simultaneous diagonalization or an operator monotonicity assertion about exponentials.

Let $`G_t=(R+t^2)^{-1}`$ and allow a spectator spin factor. Laplace transformation of (3) and the bound $`e^{-uR}\le I`$ give

```math
 \left\|\int_K G_t\,da\right\|\le C V^{1/3},\qquad
 \left\|\int_{\mathbb R^3}G_t^2\,da\right\|\le C/t. \tag{4}
```

For the first integrate $`\min(V,(\pi/u)^{3/2})`$, splitting at $`u\asymp V^{2/3}`$. For the second integrate $`C u^{-1/2} e^{-ut^2}`$.

For $`s>0`$ define the counting function $`n_s(a)=\mathrm{Tr}\,\mathbf1_{\{|H|\le s\}}`$. Then

```math
 \int n_s(a)\,da\le C(Ns^3+\mathrm{Tr}\,B^2/s) . \tag{5}
```

First discard the $`R\le 4s^2`$ subspace at cost $`C Ns^3`$ by (3). More precisely intersect its orthogonal complement with the spectral space where $`|H|\le s`$. The codimension incurred is at most the discarded count. On that intersection

```math
 \langle B\rangle\ge\langle R-s^2\rangle\ge(3/5)\langle R+s^2\rangle .
```

Map the intersection by $`(R+s^2)^{1/2}`$ and use the min-max principle on $`G_s^{1/2} B G_s^{1/2}`$. Its number of eigenvalues at least $`3/5`$ is bounded by a constant times $`\mathrm{Tr}\,(B G_s B G_s)\le\mathrm{Tr}\,(B^2 G_s^2)`$ by Hilbert–Schmidt Cauchy–Schwarz. Integration and (4) prove (5). The matrix $`B`$ is independent of $`a`$.

## 3. Resolvent decomposition with a quantitative error

At a nonsingular point

```math
 I_A(a)=\frac1\pi\int_0^\infty J_t(a)\,dt,\qquad
 J_t=\mathrm{Tr}\,H(H^2+t^2)^{-1}.
```

Write $`L_t=(H^2+t^2)^{-1}`$. The exact two-step identity $`L_t=G_t+G_t B G_t+L_t B G_t B G_t`$ gives

```math
 J_t=P_t+E_t,\qquad
 P_t=\mathrm{Tr}\,H G_t B G_t,\qquad E_t=\mathrm{Tr}\,H L_t B G_t B G_t.
```

The omitted term is exactly zero by the spin trace of one Pauli matrix. These terms satisfy

```math
 \begin{aligned}
 \int_K |P_t| &\le C\mathrm{Tr}\,|B|\min(V^{1/6}t^{-1/2},V t^{-3}),\\
 \int_{\mathbb R^3}|E_t| &\le C\mathrm{Tr}\,B^2/t^2 .
 \end{aligned} \tag{6}
```

Indeed $`\|H L_t\|\le1/(2t)`$, so $`|E_t|\le(2t)^{-1}\|B G_t\|_F^2`$, giving the second estimate. For the first diagonalize $`B`$. For a unit eigenvector $`v`$ its term before multiplication by the eigenvalue is bounded by

```math
 |\langle G_t v,H G_t v\rangle|
 \le\sqrt3\langle v,G_t^2v\rangle^{1/2}\langle v,G_t v\rangle^{1/2},
```

since $`H^2\le3R`$ by the elementary three-term norm bound. Integrate by Cauchy–Schwarz and (4), or use the individual operator bounds. This is where the **operator** version of (3) avoids a lost color dimension.

The remainder bound is singular at the bottom. Use the combination

```math
 I^{[s]}=\frac1\pi\sum_{d=1,2,4} c_d \int_{ds}^\infty J_t\,dt,\qquad
 (c_1,c_2,c_4)=(16,-10,1)/7 .
```

The weights sum to one, with first and third moments zero. For an eigenvalue $`\lambda`$ the removed part has size at most $`C\min(1,(s/|\lambda|)^5)`$ by expansion of $`\sum c_d\arctan(ds/\lambda)`$. Group eigenvalues in the dyadic sets up to $`s`$ and $`(2^k s,2^{k+1}s]`$ in absolute value. The fifth power beats the volume exponent three in (5), so

```math
 \int |I_A-I^{[s]}|\le C(Ns^3+\mathrm{Tr}\,B^2/s).
```

The same bound controls the contribution from $`E_t`$ above the cuts. Define the approximation depending only on scalar color resolvents

```math
 \mathcal P_m(A;a)=\frac1\pi\int_m^\infty P_t(a)\,dt .
```

By (6), restoring the removed low part of the first-order term, then possibly discarding $`0 \lt t \lt m`$ at cost $`C\mathrm{Tr}\,|B| V^{1/6}\sqrt m`$, yields

```math
 \int_K |I_A-\mathcal P_m|
 \le C\left(Ns^3+\mathrm{Tr}\,B^2/s+
 \mathrm{Tr}\,|B| V^{1/6}(\sqrt s+\sqrt m)\right). \tag{7}
```

This holds for any $`s>0,\ m\ge0`$ in the almost-everywhere sense. No uniform lower bound on $`|H_A(a)|`$ is used.

## 4. Volume bound

Use $`\mathrm{Tr}\,B^2=2\mathcal A^2/N`$, $`\mathrm{Tr}\,|B|\le 2\mathcal A`$. The commuting case $`\mathcal A=0`$ is immediate. Otherwise take $`s=\sqrt{\mathcal A/N}`$. The first two terms of (7) are bounded by $`C N s^3=C\mathcal A s`$. If $`V\ge s^3`$, take $`m=0`$ and use (6) to integrate $`P_t`$, splitting at $`t=V^{1/3}`$. This gives $`\int_K|\mathcal P_0|\le C\mathcal A V^{1/3}`$ and the error from (7) has the same bound. If $`V \lt s^3`$ simply use $`\int_K |I_A|\le NV\le\mathcal A V^{1/3}`$. This proves the first inequality of (1). Apply it to bounded subsets of the level set and increase the spatial cutoff to get the second. The global integral bound follows also by taking the support set, whose volume is at most $`C\mathcal A^{3/2}`$.

As a useful separate consequence, (7) with $`s=1/\sqrt N`$ gives, at fixed $`V`$,

```math
 \int_K |I_A-\mathcal P_m|
 \le C_V(1+\mathcal A^2)(N^{-1/4}+\sqrt m).\tag{8}
```

The matrix area enters **quadratically** in this family bound, so a single physical mean-potential estimate suffices for that step.

## 5. A global comparison with an inverse-distance kernel

Recall that $`F_1=[A_2,A_3]/i`$ cyclically and $`\mathcal A^2=N\sum_i\mathrm{Tr}\, F_i^2`$. The proposed bound is

```math
 \boxed{\displaystyle
 \int_{\mathbb R^3}
 \left| I_A(a) -\tfrac12\sum_k\partial_{a_k}
 \mathrm{Tr}\,\left(F_k R(a)^{-1/2}\right)\right| da
 \le C\,\frac{\mathcal A^{3/2}}{\sqrt N}.} \tag{9}
```

This bound gives a controlled version of interpreting the integer index as the potential of a source. For a classical oriented surface the same divergence of an inverse-distance kernel gives the usual solid-angle count. The unnormalized matrix trace and the half are important.

**Proof.** The first-order integrand in §3 has the exact representation

```math
 P_t=\sum_k\partial_{a_k}\mathrm{Tr}\,(F_k G_t),\qquad
 G_t=(R+t^2)^{-1},
```

because $`\partial_{a_k}R=-2(A_k-a_k I)`$ and the spin trace of two Pauli matrices is twice the Euclidean metric. On integrating $`P_t/\pi`$ for $`0 \lt t \lt \infty`$, this yields the divergence above wherever $`R`$ is invertible. Its only possible singularities are actual simultaneous eigenvectors. Split off those joint scalar summands, which reduce each Hermitian matrix, have zero $`F`$ and contribute zero index away from their centers. The remaining $`R`$ is positive definite everywhere for each fixed tuple. There is no hidden point source at a removed summand.

In (7) with $`m=0`$ the only spatial volume factor in comparing $`I`$ to $`\mathcal P_0`$ in the prior proof came from the discarded small $`t`$ part of $`P_t`$. Its signed combination uses $`\sum c_d d=0`$ with $`d=1,2,4`$, hence

```math
 \sum_d c_d\int_0^{ds}P_t\,dt
    =\sum_d c_d d\int_0^s(P_{dt}-P_t)\,dt.
```

The difference satisfies

```math
 \int_{\mathbb R^3}|P_{dt}-P_t|\,da\le C_d\mathrm{Tr}\,|B| . \tag{10}
```

To see this, diagonalize $`B`$ as before. Each term before the eigenvalue is the difference of the quadratic forms of $`H`$ on $`G_{dt}v,G_t v`$. Subtract on one leg at a time, putting $`H`$ on the **difference** leg by self-adjointness. The squared norm of the other leg integrates to $`O(1/t)`$ by the color heat estimate. On the difference leg,

```math
 \int \|H(G_{dt}-G_t)v\|^2\,da
 \le C_d t^4\int\langle v,G_t^3v\rangle\,da\le C_d' t .
```

Here $`G_{dt}-G_t=(1-d^2)t^2G_{dt}G_t`$, $`H^2\le 3R`$ and $`G_t^3\le G_t^2/t^2`$. Cauchy–Schwarz gives (10).

All remaining previous errors were global. This gives the left side of (9) bounded by a constant times

```math
 Ns^3+\mathrm{Tr}\,B^2/s+s\mathrm{Tr}\,|B|.
```

Use $`s=\sqrt{\mathcal A/N}`$, or the trivial commuting case. The estimate is indifferent to distant outliers, and in particular proves global absolute integrability of the potential divergence.

[Next, test the index against a divergence](weak-current.md).
