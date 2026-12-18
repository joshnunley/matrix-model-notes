# Comparing the index with the trace current

**Proof draft 2 of 4** · [Overview](README.md) · [Previous step](index-estimate.md)

Keep the notation of [the volume derivation](index-estimate.md). Set $`f^2=\sum_k\mathrm{Tr}\, F_k^2`$, so $`\mathcal A=\sqrt N f`$. For any fixed real Schwartz vector test $`b`$ on three-space, let

```math
 W_A(b)=\int\widehat b(k)e^{ik\cdot A}d^3k
```

with the inverse Fourier constant absorbed in the transform. Then

```math
 \boxed{\displaystyle
 \left|\int I_A(a)\mathrm{div}\, b(a)\,da
       -2\pi\sum_k \mathrm{Tr}\, F_k W_A(b_k)\right|
 \le C_b N^{1/4} f^{3/2}.} \tag{1}
```

The test constant is independent of matrix size, separation and outliers. The left side uses only one signed projection index, even though the current has three components. The key reason is an exact cyclic identity. The result here is bosonic and at a single time.

## 1. Compare two inverse-distance operators

Put $`R(a)=\sum(A_i-a_i I)^2`$, $`G(x)=1/|x|`$. For a scalar Schwartz test $`g`$ and any fixed matrix $`M`$ with $`\|M\|_F\le f`$, the technical estimate needed is

```math
 \left|\mathrm{Tr}\,M\left(\int g(a)R(a)^{-1/2}\,da-W_A(G*g)\right)\right|
 \le C_g N^{1/4} f^{3/2}. \tag{2}
```

The inverse is understood under the spatial integral. Scalar summands present no problem by local integrability. The Fourier product for $`G*g`$ is integrable at zero and rapidly decreasing at infinity. This lemma is stated in fixed test units. It uses no singular operator estimate at a prescribed spatial point.

Write both kernels by the heat integral $`r^{-1}=\pi^{-1/2}\int_0^\infty t^{-1/2}e^{-t r^2}dt`$. For $`t\ge1`$ both spatially tested heat operators have norm at most $`C_g t^{-3/2}`$. On the matrix side this follows by the color heat inequality [(3)](index-estimate.md) and domination by $`\|g\|_\infty`$ for real $`g`$. On the scalar-then-Weyl side use the Fourier $`L^1`$ bound of $`\widehat g(k)(\pi/t)^{3/2} e^{-k^2/(4t)}`$ in the convolution convention. At smaller $`t`$ both norms are bounded, using $`\|g\|_1`$ or the uniform Fourier integral of the Gaussian. In particular the integrated error above $`T\ge1`$ is at most $`C_g\sqrt N f/T`$ by the trace norm of $`M`$. If $`f\ge\sqrt N`$ the bound on the entire integral is already at most $`C_g N^{1/4} f^{3/2}`$.

For the lower part of the heat integral one needs to keep a power of $`f`$. At a fixed $`a`$ put $`X_i=A_i-a_iI`$. For any Schwartz symbol $`p`$ the left multiplication error satisfies

```math
 E_i(p)=X_i W_X(p)-W_X(x_i p),\qquad
 \|E_i(p)\|_F\le C f\int |k|\,|\widehat p(k)|\,d^3k .\tag{3}
```

Indeed differentiating the matrix exponential places $`X_i`$ at a uniformly integrated position. To move it to the left commute it through a unitary interval by Duhamel, at cost $`\sum_j |k_j|\|[A_i,A_j]\|_F`$. For $`p_u(x)=e^{-u|x|^2}`$, the bound is $`C f\sqrt u`$, and for $`x_i p_u`$ it is $`C f`$. Both follow by Fourier scaling. The $`u=0`$ endpoints can equivalently be read as limits.

Differentiate $`e^{-sR}W_X(p_{t-s})`$ on $`[0,t]`$. Apart from an overall sign the residual is

```math
 \sum_i e^{-sR}\left(X_i E_i(p_{t-s})+E_i(x_i p_{t-s})\right).
```

This decomposition places the potentially unbounded matrix next to the heat operator. In the trace against $`M`$, Cauchy–Schwarz and (3) reduce the spatial integral to estimates of $`\|M e^{-sR}X_i\|_F`$ and $`\|M e^{-sR}\|_F`$. Integrated against $`|g|`$, they are bounded respectively by

```math
 C_g f\min(s^{-1/2},s^{-5/4}),\qquad
 C_g f\min(1,s^{-3/4}).
```

For instance the first squared norm is bounded by $`\mathrm{Tr}\,M e^{-sR} R e^{-sR}M^*\le C s^{-1}\mathrm{Tr}\,M e^{-sR}M^*`$ since $`X_i^2\le R`$. Use Cauchy–Schwarz in $`a`$ and either the tested color heat bound or the trivial bound. This step keeps the Frobenius norm of $`M`$ rather than paying for its trace norm.

It follows that the error in the spatially tested trace at heat time $`t`$, before multiplying by $`t^{-1/2}`$, is at most

```math
 C_g f^2\int_0^t\left[\sqrt{t-s}\min(s^{-1/2},s^{-5/4})
                        +\min(1,s^{-3/4})\right]ds
 \le C'_g f^2\sqrt t .
```

The first kernel is integrable on the half-line. The second integrates to $`O(\min(t,t^{1/4}))`$. The lower heat integral costs $`C_g f^2 T`$. For $`0 \lt f\le\sqrt N`$ take $`T=N^{1/4}/\sqrt f`$ and combine with the upper bound. The case $`f=0`$ is immediate. This proves (2).

## 2. From a divergence to the whole current

Multiply [the global index approximation (9)](index-estimate.md) by $`\mathrm{div}\, b`$, integrate by parts, and apply (2) with $`g=\partial_k\mathrm{div}\,b`$ and $`M=F_k`$. The result up to an error $`C_b N^{1/4} f^{3/2}`$ is

```math
 -\tfrac12\sum_k\mathrm{Tr}\, F_k W_A\!\left(G*\partial_k\mathrm{div}\, b\right)
 =2\pi\sum_k\mathrm{Tr}\, F_k W_A((\Pi b)_k),
```

where $`\Pi`$ multiplies the Fourier transform by $`k k^T/|k|^2`$ for nonzero $`k`$. This uses $`-\Delta G=4\pi\delta_0`$. Integration by parts can be performed after splitting off any joint scalar summands, which carry zero $`F`$. For a fixed tuple the remaining kernel is smooth with polynomial bounds at infinity.

The vector $`v_i(k)=\mathrm{Tr}\, F_i e^{ik\cdot A}`$ obeys $`k\times v=0`$ exactly. For example put $`k`$ along axis three. The first two entries vanish because $`A_3`$ commutes with its exponential and the trace is cyclic. Orthogonal covariance under proper rotations gives every other direction. Thus $`\Pi`$ can be dropped under the trace, proving (1). This is the orbital current conservation law within the projected three-space.

Thus if $`\mathcal A`$ stays bounded, $`f=O(N^{-1/2})`$ and the error in (1) is $`O_b(N^{-1/2})`$. [The next step](compactness.md) uses this for one projection at a time.
