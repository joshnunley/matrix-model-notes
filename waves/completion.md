# From quadratic Poisson geometry to two exact finite-rank charges

**Conditional on the cited deformation theorem.** Every [static homogeneous pp-wave with a specified common-axis pair](poisson.md) admits a real-analytic family of matrix supercharges near $`g=0`$ of the form [ordering.md (1)](ordering.md#1-trace-criterion-on-the-invariant-core). The same six quadratic words work at all ranks. The first derivative of the Hamiltonian is $`-J_B`$, the second-order commuting contact is $`P/2`$ per color, and the two real quadratures square to the same Hamiltonian on the physical core. The statement is exact for small real $`g`$, beyond an order-by-order cancellation.

The construction neither selects a unique matrix model nor claims that the exact scalar Hamiltonian at nonzero $`g`$ contains no higher-order terms. It is useful when $`g=s/N`$ in the ordinary membrane limit. Its relation to the finite-physical-energy quantum problem requires additional estimates.

## 1. The algebraic input and a sign

Take a four-dimensional complex generator space $`V`$, with basis labeled by $`Z_1,\ldots,Z_4`$. Quadratic words are vectors in $`V^{\otimes2}`$. A six-dimensional relation subspace $`\mathscr R`$ close to $`\Lambda^2 V`$ can be uniquely graphed over the skew tensors using the symmetric tensors as complement.

We use [Pym, Proposition 2.9, with Definition 2.8 and Theorem 2.6](https://arxiv.org/pdf/1403.6444#page=10). In that statement the semiclassical limit identifies the tangent cone of the germ of **untwisted** Koszul Calabi–Yau deformations of the polynomial ring with unimodular quadratic Poisson brackets. The identification extends to an isomorphism of analytic germs. We need only its consequence for a line through the origin. Given a bracket $`H`$ from [poisson.md](poisson.md#3-why-these-are-poisson-equations), take the complex multiple with semiclassical commutator $`-i H`$. There exists an analytic path $`\mathscr R(g)`$ with the six graph generators

```math
G_I(g)=W_I+g H_{I,\rm sym}+O(g^2),\qquad W_{ab}=[Z_a,Z_b]/i .
 \tag{1}
```

Indeed setting (1) to zero gives $`[Z_a,Z_b]=-igH_{ab,\rm sym}+O(g^2)`$. We use analytic existence as stated in the proposition. It does not assert convergence of any specific formal star-product expansion, as discussed after Theorem 2.3 there.

The degree-four tensor $`\Phi`$ generating the relations by two-slot contractions is **anti-cyclic**,

```math
c\Phi=-\Phi,\qquad c(v_1v_2v_3v_4)=v_4v_1v_2v_3 .
 \tag{2}
```

The relevant sign is $`(-1)^{d-1}`$ in degree $`d`$. This follows from [Bocklandt, Schedler and Wemyss, §2.2, p. 4](https://arxiv.org/pdf/0802.0162#page=4). Pym's displayed sign following Theorem 2.6 reads $`(-1)^d`$ in the cited preprint. That sign would contradict both the ordinary alternating degree-four tensor and the cyclic cubic of Example 2.7. We use the original convention (2). This distinction is essential to the trace calculation.

## 2. A tensor factorization with the prescribed linear coefficient

A priori a choice of six defining relations need not satisfy the trace condition with the **fixed** Clifford form $`L`$. We must normalize the contraction. By (2), $`c^2\Phi=\Phi`$, so the two pairs of slots are exchangeable. Two-slot contractions span $`\mathscr R(g)`$, hence

```math
\Phi(g)=\sum_{I,J} M_{IJ}(g)\,G_I(g)\otimes G_J(g),\qquad M=M^T .
 \tag{3}
```

At zero the tensor is alternating, and we scale it so $`M(0)=L`$. Indeed skewness in the first pair together with (2) makes it skew on all adjacent pairs, so the space of such tensors is a line. For nearby $`g`$ the linear equations for a symmetric $`M`$ making (3) anti-cyclic have kernel of dimension at most one by a nonzero minor at zero. Existence gives dimension exactly one. Fixing a nonzero coordinate gives an analytic section, automatically invertible near zero. This avoids any assumption about choosing a basis of the algebra at all degrees analytically.

Moreover we can arrange $`M'(0)=0`$. Reverse the four letters. The $`\mathscr R(0)\otimes\mathscr R(0)`$ contribution to $`\Phi'(0)`$ is even under reversal, while the mixed contribution in (1) is odd, since one pair is symmetric and the other skew and the tensor is pair-exchange invariant. Reversal sends $`c`$ to $`c^{-1}`$, so each parity part separately obeys (2). The even part is then alternating by the same argument at zero. Its scalar multiple can be removed by rescaling $`\Phi(g)`$.

With $`G`$ a column of six words, set

```math
T(g)=(L^{-1}M(g))^{1/2},\qquad F(g)=T(g)G(g).
```

Use the analytic square root near the identity. The matrix $`L^{-1}M`$ is self-adjoint for the **bilinear** pairing $`L`$, so $`T^T L T=M`$. Also $`T=I+O(g^2)`$. Thus

```math
\Phi=\sum_{I,J}L_{IJ} F_I\otimes F_J,\qquad
 F=W+g H_{\rm sym}+O(g^2).
 \tag{4}
```

Taking a matrix trace of (4) gives $`\mathscr B(F,F)=0`$ identically by (2). The defining relations of the abstract algebra are **not imposed on the dynamical matrices**. We evaluate the six words on arbitrary matrices in a Hamiltonian. Imposing the relations would erase the part of the potential that the construction is meant to produce.

## 3. Consequences and an inverse check

Insert (4) into [the trace criterion](ordering.md#1-trace-criterion-on-the-invariant-core). It gives a common pair of real squares for real $`g`$ by using the adjoint for the conjugate charge. The coefficient of $`g`$ in each real charge is the one in [the one-spinor calculation (6)](README.md#4-a-second-derivation-from-the-matrix-square) by (2) of poisson.md. Therefore the full first-order spin and bosonic couplings agree with the spacetime source. At commuting positions $`W=0`$, hence the quadratic coefficient in [ordering.md (3)](ordering.md#1-trace-criterion-on-the-invariant-core) is $`2\sum |H_{ab}|^2=P/2`$ per color. At noncommuting positions interference of $`W`$ with the quadratic correction can contribute. The two-color discrepancy in [ordering.md §2](ordering.md#2-the-obstruction-appears-at-second-order) forces a correction somewhere.

There is an elementary check in the reverse direction. Form $`\Phi_F=\sum L_{IJ}F_I\otimes F_J`$ for any six quadratic words close to $`W`$. The condition $`\mathscr B(F,F)=0`$ on arbitrary matrices is equivalent to (2) for $`\Phi_F`$. One direction is cyclicity. Conversely independent weights on four consecutive matrix units around a directed four-cycle extract the cyclic sum of each word coefficient, including multiplicities for repeated letters. Rank four suffices, as arbitrary complex $`Z_a`$ arise from Hermitian pairs. The cyclic average is $`(1+c)\Phi_F/2`$ since $`c^2\Phi_F=\Phi_F`$. This proves the other direction.

Consequently these six words also pass a nontrivial dimension check on the quadratic algebra. Let $`\mathscr R`$ be their span. Contracting one slot of $`\Phi_F`$ gives at least four independent cubics near the alternating tensor. By anti-cyclicity they lie in $`(V\otimes\mathscr R)\cap(\mathscr R\otimes V)`$. At zero this intersection has dimension four, the alternating three-tensors, and the dimension cannot increase nearby by the same minor argument. Thus the quotient in degree three has dimension $`64-2\cdot24+4=20`$ as required for the polynomial ring. This check alone is not used to infer an analytic deformation theorem.

## 4. Physical precision

For a fixed sequence of smooth matrix regularizations with bounded coordinates and $`W=O(N^{-1})`$ in operator norm, at fixed $`s`$ the extra $`O(g^2)`$ term in (4) with $`g=s/N`$ is $`O(N^{-2})`$ in the same norm. Hence by (3) of ordering.md it contributes $`O(1/N)`$ to the physical bosonic energy $`NV`$ compared to the substitution $`W+gH_{\rm sym}`$ in that formula. This argument applies to a smooth classical sequence. The first-order spin coefficient is exact at every rank. Higher spin couplings need separate bounds on quantum states.

There is genuine freedom beyond this approximation. An analytic change of the six words preserving $`L`$ and equal to the identity through first order leaves the vanishing trace unchanged. It need not preserve the positive Hermitian metric of (3) of ordering.md. Even the allocation of higher terms in the coordinate profile can change. This construction gives existence, with a specified leading supergravity comparison and an explicit operator algebra on the invariant core. It does not establish that quantum dynamics at fixed physical momentum is independent of the remaining choice.

**Sharp test rank.** Two colors already suffice in the inverse check of §3. For any ordered letters (including repeats), put the four independent weights on $`E_{11}, E_{12}, E_{22}, E_{21}`$ in that order, adding the corresponding weighted units for each repeated letter. Of the 24 permutations exactly the four cyclic rotations have nonzero trace, each one. Thus the coefficient of the product of weights extracts exactly the cyclic sum. The control in ordering.md proves one color insufficient.

[Back to the collection](../README.md)
