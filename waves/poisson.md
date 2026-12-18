# Two dynamical spinors and a quadratic Poisson tensor

Consider the homogeneous static pp-waves of [the one-spinor calculation](README.md) with two orthonormal real upper spinors $`\epsilon,\eta`$ whose unit vectors $`n`$ are the same. For this **fixed pair** the possible flux gradients are in one-to-one correspondence with the **unimodular holomorphic quadratic Poisson bivectors on $`\mathbb C^4`$**. Here unimodular means divergence-free for the constant holomorphic volume form. This equivalence gives a way to construct finite matrix couplings using [a theorem about quadratic algebras](completion.md).

Backgrounds with more symmetries can enter through multiple choices of pair. We keep frames and polarizations, without quotienting by complex linear coordinate changes, which need not preserve the Euclidean metric.

## 1. The frame and its six spinors

Put $`\lambda=\epsilon+i\eta`$. There is a transverse orthonormal frame $`(p_a,q_a)_{a=1}^4`$ with

```math
\gamma_{p_a}\gamma_{q_a}\lambda=i\lambda,\qquad
 z_a=u_a\cdot x,\quad u_a=(p_a+i q_a)/\sqrt2 .
```

Indeed $`v\mapsto\gamma_v\epsilon`$ and $`v\mapsto\gamma_v\eta`$ identify the transverse space isometrically with $`S_-`$. Define $`J`$ by $`\gamma_{Jv}\epsilon=-\gamma_v\eta`$. This orthogonal map is skew by the Clifford anticommutator and $`\epsilon^T\eta=0`$. Then $`J^2=-1`$, and $`q_a=Jp_a`$ has the stated property.

For $`a \lt b`$ use

```math
h_{ab}=-2\gamma_{p_a}\gamma_{p_b}\lambda .
```

Use the ordered list $`(12,13,14,23,24,34)`$, and let $`L`$ be the symmetric matrix of the wedge pairing, with anti-diagonal $`(1,-1,1,1,-1,1)`$. The $`h_{ab}`$ span the complexification of
$`S_+\ominus\mathrm{span}\,_{\mathbb R}(\epsilon,\eta)`$,
with

```math
h^\dagger_I h_J=8\delta_{IJ},\qquad h_I^T h_J=8\tau L_{IJ},\qquad |\tau|=1.
 \tag{1}
```

Here $`I,J`$ label basis spinors, and $`\tau`$ is a constant phase. Diagonalize the four commuting skew operators $`\gamma_{p_a}\gamma_{q_a}`$. Multiplying by $`\gamma_{p_a}`$ flips exactly one eigenvalue. The six distinct two-flip weights are Hermitian orthogonal, and the bilinear pairing must match complementary pairs. Anticommutation gives the wedge signs. The common modulus follows since each weight line is one-dimensional and complex conjugation exchanges opposite weights. The 16 weight lines are generated from $`\lambda`$ by the 16 subsets of flips. [An explicit frame check](../checks/ordering.py) has $`\tau=1`$.

## 2. From spinors to polynomials and back

Let $`R^\epsilon,R^\eta`$ be the potentials recovered from the same three-form by [the inverse formula](README.md#1-data-and-statement). Then

```math
\mathcal V=R^\epsilon+iR^\eta=\sum_{a \lt b}h_{ab}H_{ab}(z) .
 \tag{2}
```

For the range, use the fact that $`\epsilon,\eta`$ are both annihilated by every $`\Theta_j`$. For holomorphicity, use
$`\partial_i \mathcal V=-\Theta(x)\gamma_i\lambda/4`$
and $`\gamma_{q_a}\lambda=i\gamma_{p_a}\lambda`$. Thus the six $`H_{ab}`$ are holomorphic homogeneous quadratics. Extend them by skewness. Their only constraints are

```math
\boxed{\quad \sum_a\partial_{z_a}H_{ab}=0,\qquad
    H_{12}H_{34}-H_{13}H_{24}+H_{14}H_{23}=0.\quad}
 \tag{3}
```

Apply the transverse Dirac operator to (2). The identity

```math
\gamma_{u_c}\gamma_{p_a}\gamma_{p_b}\lambda
 =\sqrt2(\delta_{ca}\gamma_{p_b}-\delta_{cb}\gamma_{p_a})\lambda
```

and independence of the one-flip weights give the first equation. The two upper spinors yield the same metric, as does every unit linear combination by linearity of the Killing equation. Thus $`|R^\epsilon|^2=|R^\eta|^2=P`$ and $`R^\epsilon\cdot R^\eta=0`$. Equivalently $`\mathcal V^T\mathcal V=0`$, the second equation by (1). In this normalization

```math
P=\tfrac12\mathcal V^\dagger\mathcal V=4\sum_{a \lt b}|H_{ab}|^2 .
 \tag{4}
```

Conversely, for (3) define the two real potentials by (2). Their ranges and Dirac equations hold by construction. They yield the same $`\Theta`$ in (3) of [the one-spinor calculation](README.md). In each real plane, changing $`\epsilon`$ to $`\eta`$ replaces the ordered pair of Clifford columns $`(A_p,A_q)`$ by $`(-A_q,A_p)`$. The derivatives of the two potentials are related by exactly this rotation by holomorphicity. The two products in (3) of that note are therefore unchanged. The second equation in (3) gives a common metric for every unit linear combination. This proves sufficiency and the claimed bijection.

## 3. Why these are Poisson equations

Use $`\pi=\sum_{a \lt b}H_{ab}\partial_{z_a}\wedge\partial_{z_b}`$. The first equations are precisely zero divergence. For a divergence-free bivector, the Jacobi tensor is, up to sign and factor, the divergence of $`\pi\wedge\pi`$. Differentiate
$`H_{ij}H_{kl}-H_{ik}H_{jl}+H_{il}H_{jk}`$
and contract the derivative against the first index. The terms differentiating a factor containing that index vanish, leaving the three cyclic Jacobi terms. In dimension four the divergence of a top bivector vanishes only when its single coefficient is constant. Here that coefficient is homogeneous quartic. Hence Jacobi is equivalent to the second equation of (3). In fact the rank is at most two.

There are $`6\cdot10=60`$ complex coefficients and 15 independent linear equations before imposing the quadratic condition. The linear target consists of traceless four-by-four matrices, since a second divergence vanishes. It is onto that target since for a traceless linear vector field $`T`$ the bivector $`\tfrac14\mathsf E\wedge T`$ has divergence $`T`$, with $`\mathsf E`$ the Euler field. The remaining variety is highly reducible. [Pym, Theorems 1.2 and 3.1](https://arxiv.org/pdf/1403.6444#page=11), using the classification of degree-two foliations, describes six irreducible components. This is a result about the complex parameter space, with no implication of six physical vacua.

**Controls.** A real skew $`b`$ with zero row sums gives $`H_{ab}=b_{ab}z_a z_b`$. Its Pfaffian vanishes since $`b`$ has a kernel. This is the supersymmetric phase example in [ordering.md](ordering.md). Another family is obtained by contracting the bivector into the constant volume form to give $`df\wedge dk`$ for any two homogeneous quadratics $`f,k`$. Closure of this form is zero divergence, and decomposability gives its vanishing square. These are among the families in [Pym §3](https://arxiv.org/pdf/1403.6444#page=12).

[Back to the collection](../README.md)
