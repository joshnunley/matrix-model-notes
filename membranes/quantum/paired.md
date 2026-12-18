# The two excitation energies in the spin derivative

**Proposed strengthening of the general upper estimate.** Retain the definitions and smooth embedded approximation of [the general construction](README.md). The same physical singlets give

```math
\langle H\rangle\le\Lambda^4 V(A)+ C_x(N\Lambda+N^3/\Lambda^2)
 \quad\text{if}\quad b_N=N^2/\Lambda^3\le1 .
\tag{1}
```

Thus $`b_N\to0`$ suffices for preparation. This removes a logarithm from the sufficient condition. The noiseless gauge and spin comparisons and the lift derivative of the general construction remain unchanged. Here we only need the first bound of (3) there and we replace the noisy estimates in §6. The reason is that a derivative couples **two** fermion modes. It is wasteful to charge the square of an inverse frequency to just one of them.

## 1. A noise bound in expectation

Write $`Y=A+\xi`$ where $`\xi=Z/\Lambda`$, $`h=1/N`$, and $`W_0=W'(A)`$, on the spin space tensored with the two color endpoints. Denote by $`B`$ also its extension by the spin identity. Work in the rotated frame and put

```math
M=|K_0(Y)|^{-1},\quad
 D=K_0(Y)-W_0,\quad
 E=U(Y)^T W(Y) U(Y)-K_0(Y).
```

Then $`M\le h^{-1/2}I`$. Both differences are real skew. We claim

```math
\mathbb E D^*D\le C h I,\qquad
 \mathbb E (E^*E)^2\le C h^2 I.
 \tag{2}
```

These are bounds on positive operators **after** averaging. The operator norm of an individual noise sample need not obey the same scale.

Here are details of (2). Put $`\delta=\max_i\|\xi_i\|`$. The Gaussian estimates give

```math
\mathbb E\xi_i^2\le C N/\Lambda^3\, I\le C h I,\qquad
 \mathbb E\delta^p\le C_p(h\log(2+N))^{p/2}
```

for fixed positive integers $`p`$. Expand either skew difference at $`Y=A`$ into its constant value, linear derivative on $`\xi`$, and remainder. The first part is $`O(\sqrt h)`$ in operator norm by the deterministic spin comparison. The remainder is $`O(\delta^2(1+\delta))`$ in operator norm by differentiating the Fourier integrals and exponentials twice. Their derivatives on fixed operator-norm directions are bounded by Fourier moments, and only the unrotated $`W(Y)`$ can grow linearly. These bounds suffice for the first part of (2) once the linear term has second moment $`O(h)`$ in operator order.

For the linear term $`L`$ of either difference,

```math
\mathbb E L^*L\le Ch I,\qquad \mathbb E( L^*L)^2\le C h^2 I.
```

The first follows from the single insertion formula in the general construction §5. Each insertion is left or right multiplication by a $`\xi_i`$ between fixed bounded factors, hence the mean squared norm on any fixed unit vector is at most $`Ch`$. Sum and integrate using the $`L^2`$ triangle inequality. For the second, $`iL=\sum g_j H_j`$ for independent real standard Gaussians and Hermitian matrices, with $`\sum H_j^2\le Ch I`$. The three Wick pairings in the fourth moment are bounded by $`C h^2 I`$ each. For the crossed term use

```math
|\sum_{jk}\langle H_j H_k v,H_k H_j v\rangle|
 \le\sum_{jk}\|H_j H_k v\|^2\le C h^2\|v\|^2 .
```

To transfer this to $`E^*E`$, on each fixed unit vector take the $`L^2`$ norm of each of the nine products of the constant, linear and remainder parts. The linear square has norm $`O(h)`$ by the fourth-moment calculation. A constant with a linear factor costs $`O(h)`$ in either order by the second-moment calculation. Every product involving a remainder costs $`O(h)`$ even by the operator-norm moment estimates since $`\|L\|\le C\delta`$ and $`(h\log(2+N))^{3/2}=O(h)`$. The constant square costs $`O(h)`$. This proves (2).

## 2. A weighted inverse estimate

In operator order,

```math
\mathbb E M^2\le C B^{-2},\qquad
 \mathbb E\mathrm{Tr}\,(B M^2)\le C N^2.
 \tag{3}
```

Indeed $`K_0`$ is normal, so $`\|Mv\|=\|K_0^{-1}v\|`$. For fixed $`v`$,

```math
\mathbb E\|M W_0 v\|^2
 =\mathbb E\|v-K_0^{-1}Dv\|^2\le C\|v\|^2
```

by (2) and the gap. Also $`\|\sqrt h M\|\le1`$. Thus the row $`[W_0,\sqrt h I]`$ followed by the map from $`v`$ to the random vector $`Mv`$ has bounded norm. The row times its adjoint is $`C_0=W_0 W_0^*+hI`$. Precompose with the row's adjoint times $`C_0^{-1/2}`$, an isometry, to find $`C_0^{1/2}\mathbb E M^2 C_0^{1/2}\le C I`$.

For the comparison $`B^2\le C C_0`$ one must account for the spin rotation. At the smooth tuple, $`U(A)`$ commutes with $`L_{\rm col}=\sum_i\mathrm{ad}\,_{A_i}^2`$ up to $`O(h)`$ in operator norm, by the smooth product calculus on the endpoint pair with scalar symbol $`|x-x'|^2`$. Here $`\mathrm{ad}\,_{A_i}=[A_i,\cdot]`$ in complex convention. Thus $`W_0W_0^*=L_{\rm col}+O(h)`$ by (9)–(10) of the general construction and the **squared** comparison preceding (9). Since $`C_0\ge hI`$, the comparison follows. Inverse order gives (3) using $`\mathrm{Tr}\,B^{-1}\le C N^2`$.

For the physical spin cost, apply the weighted trace inequality (13) of the general construction in this same rotated frame. Its right side in expectation is at most

```math
\tfrac12\mathbb E\mathrm{Tr}\,(E^*E M)
 \le\tfrac12\sqrt{\mathbb E\mathrm{Tr}\,(B M^2)\,
                \mathbb E\mathrm{Tr}\,\big(B^{-1}(E^*E)^2\big)}
 \le C h N^2 = C N .
 \tag{4}
```

This is Hilbert–Schmidt Cauchy–Schwarz with $`B^{1/2}`$ on one side and $`B^{-1/2}`$ on the other. It avoids estimating the gap relative to the largest noise eigenvalue.

## 3. Splitting the denominator over the endpoints

Before the spin lift the vacuum derivative has only pair terms in the real phase convention. For each skew variation $`V=dW'`$ its squared norm is bounded by

```math
C\mathrm{Tr}\,(M V^* M V).
 \tag{5}
```

In the positive two-dimensional blocks this is the pair estimate of [sphere.md §4](sphere.md#4-a-genuine-singlet-with-a-varying-spin-state) with $`(\lambda_p+\lambda_q)^{-2}\le (4\lambda_p\lambda_q)^{-1}`$.

We need a partial-trace inequality. For either endpoint, temporarily trace out that endpoint alone and leave spin with the other one. If $`A`$ denotes the traced factor and $`M`$ is positive, then

```math
\|\mathrm{Tr}\,_A M\|_F^2
 \le \|\mathrm{Tr}\,_A B^{-1}\|_{\rm op}\ \mathrm{Tr}\,(B M^2).
 \tag{6}
```

Test against any matrix $`Q`$ on the factors left over, $`\|Q\|_F=1`$. Pair $`B^{-1/2}(I_A\otimes Q)`$ with $`B^{1/2} M`$ in Frobenius norm. The first square is at most the partial trace norm on the right. The second is the remaining trace. By (3) the expectation of (6) is $`O(N^3)`$.

For a single insertion $`V_a=C_1(T_a\otimes I) C_2`$, where $`T_a`$ ranges through a trace-orthonormal Hermitian basis on the first endpoint, one has exactly

```math
\sum_a\mathrm{Tr}\,(M V_a^* M V_a)
 =\mathrm{Tr}\,\left[
     \mathrm{Tr}\,_1(C_1^* M C_1)\,
     \mathrm{Tr}\,_1(C_2 M C_2^*)\right].
```

This is completeness of the basis. In the derivative of the Fourier expression for $`W'`$ each individual $`C_i`$ is a tensor product of two endpoint unitaries and a spin identity or gamma, with scalar weights taken outside. Thus each partial-trace Hilbert–Schmidt norm equals $`\|\mathrm{Tr}\,_1 M\|_F`$, including at the random $`Y`$. The second endpoint obeys the analogous identity with conjugate basis. Apply the triangle inequality in the sum of squared norms of $`M^{1/2} V_a M^{1/2}`$ over $`a`$ before integrating the Fourier weights. Their first absolute moments are finite. There are only five spatial columns and fixed spin dimension. Consequently (5) summed over all position variations in scaled coordinates has expectation $`O(N^3)`$, by (6).

The derivative of the spin lift still has the separate phase and variance bounds of the general construction §5. Transform to the microscopic derivative using $`1/\Lambda`$, apply (4) for the spin mismatch, and add the scalar estimates given there. This proves (1). It yields scaled excess at most $`C_x(b_N+b_N^2)`$. Pure-state recovery and convergence of the scalar and current Fourier records follow for $`b_N\to0`$ as in the general construction §7.

**Interpretation.** The logarithm from tracing the inverse square on a two-surface is real for that trace. The wavefunction gradient uses a different contraction, with the color variation shared between the two modes. It only needs the first inverse moment on each endpoint. This improvement does not alter the microscopic law or assert optimality of the residual powers.

## 4. A nonplanar torus control

There is a second, concrete way to check the inverse-moment argument. Let $`U,V`$ be a clock and cyclic shift of size $`N`$, with primitive phase $`e^{2\pi i/N}`$. Use the real and imaginary parts of $`U`$ and $`V`$ for the first four Hermitian coordinates. Add $`0.18(X_1 X_3+X_3 X_1)`$ as a fifth graph coordinate and the four extra quadratic graph coordinates of [the rotation test](../../checks/rotations.py). In the commutative symbols this is a smooth embedded torus. The finite matrix test uses Weyl clock and shift matrices for the base.

The first four coordinates give the squared color frequencies

```math
\lambda_{ab}=4\sin^2(\pi a/N)+4\sin^2(\pi b/N),\qquad
 0\le a,b \lt N .
```

Indeed, the pair for $`U`$ contributes $`2-\mathrm{Ad}\,_U-\mathrm{Ad}\,_{U^*}`$, diagonal on the orthonormal Weyl basis $`U^a V^b/\sqrt N`$, and similarly for $`V`$. Each normalized basis element has partial density $`I/N`$ at either end. Adding the other five squares only increases the positive operator $`L`$. Inverse order and square root monotonicity thus give the explicit bound

```math
\frac1N\|\mathrm{Tr}\,_2(L+1/N)^{-1/2}\|
 \le \frac1{N^2}\sum_{a,b}(\lambda_{ab}+1/N)^{-1/2}\le C .
```

To see uniformity group indices by the larger distance from zero modulo $`N`$. At distance $`m>0`$ there are at most $`8m`$ points and $`\lambda_{ab}\ge16m^2/N^2`$. The zero term contributes $`N^{-3/2}`$ after normalization. This check does not need a positive Toeplitz representation of the clock and shift, and does not imply the same estimate for a general unrelated tuple.

[The torus calculation](../../checks/torus.py) compares the exact partial trace with this bound through rank 14. At rank 14 the dimensionless norm was $`0.5761`$ against $`0.6011`$ for the base. Direct finite spin rotation checks at ranks 3–5 also evaluate the weighted defect comparison and a directional phase derivative. In the explicit lift the imaginary generator mean divided by $`i`$ is $`\mathrm{Tr}\,(P^T U^T dU)/4`$ for the auxiliary polar matrix $`P`$, by differentiating the vacuum energy with respect to the skew generator. The observed magnitudes were nonzero, up to $`0.00523`$ on the chosen directions. This illustrates why imposing zero phase derivative after the lift would be an unjustified simplification. The result is phase-convention dependent, not a Berry curvature measurement. The large-rank control uses only the flat spectrum.

[Classical records](../README.md) · [Back to the collection](../../README.md)
