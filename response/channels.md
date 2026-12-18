# Passing the sixteen supercharges through a breakup channel

This note spells out the scattering input to [the angular prediction](breakup.md). Work at fixed finite rank $`N=a+b`$, with a physical singlet BPS state in each internal block. For a singleton the internal space is the scalar line. Denote the Jacobi coordinate and momentum by

```math
x=\sqrt{\mu}(y_a-y_b),\qquad \mu=ab/N,\qquad p=-i\nabla_x.
```

The free relative Hamiltonian is $`h_0=p^2/2`$. The trace fermion of the whole system is removed. The **relative** center fermions $`\vartheta`$ obey $`\{\vartheta_\alpha,\vartheta_\beta\}=\delta_{\alpha\beta}`$, with
$`q_\alpha=(\gamma(p)\vartheta)_\alpha`$ on the channel. Their module is the 256-dimensional Clifford factor in [the response calculation](README.md).

Take the existence and isometry of the outgoing wave operator with the standard separated-block identification as input. This is the part of [Qi, Theorem 3.1 and Appendix A](https://arxiv.org/pdf/2611.31649#page=7) needed here. The preprint's full asymptotic completeness is a stronger claim. The following argument uses the specific physical identification, since just intertwining the two Hamiltonians would allow a momentum-dependent change of spin basis. Our conventions pick a rotation-equivariant choice of the fast line. A rotation-invariant phase shared by a channel is immaterial.

## 1. A first-order argument

Write $`\mathcal W`$ for the outgoing wave operator on this pair of zero states. I obtain

```math
Q_\alpha\mathcal W=\mathcal W q_\alpha
 \quad\text{on }D(h_0^{1/2}).
 \tag{1}
```

Rotations intertwine as well. The only estimate needed in addition to existence with the stated identification is that the difference of the two charges on an inserted freely escaping packet tends to zero. No integrable rate in time is required for this step.

Use packets with smooth momentum support compactly contained in $`0 \lt |p| \lt \infty`$, initially including a finite spin vector. Put $`f_t=e^{-ith_0}f`$. By stationary phase, multiplying by a smooth cutoff on $`c t \lt |x| \lt C t`$ for fixed margins containing the velocity support changes $`f_t`$ by $`o(1)`$ in $`H^1`$ as $`t\to+\infty`$. Indeed outside a smaller annulus the Fourier phase has gradient $`x-tp`$ of size at least a fixed multiple of $`|x|+t`$ and integration by parts also applies after one derivative. Use this cutoff in the approximating packets. Use compact smooth gauge-invariant approximations to the internal zero states, convergent in the supercharge graph norms. Such approximations follow from the charge core by invariant cutoff and local smoothing, or by cutting the smooth zero states themselves with invariant radial multipliers whose gradients go to zero. Keep the internal supports fixed until the large-time estimates have been taken.

The separated coordinate chart has transverse off-block matrices $`Y`$ with $`(y_a-y_b)\cdot Y=0`$, the two internal coordinates $`U`$, and $`x`$. Set $`d=|x|/\sqrt\mu`$. In the identification, remove the orbit Jacobian with its inverse square root. For the compact internal approximations one may insert the normalized leading vacuum

```math
\Phi_d(Y)\xi(n)\ \propto\ \exp(-d\|Y\|^2/2)\xi(n),
 \qquad n=x/|x|.
```

The full-background identification of [Qi, Appendix A.2](https://arxiv.org/pdf/2611.31649#page=23) has the same norm limit on these packets. After dilation by $`\sqrt d`$ the positive Gaussian and gapped finite fermionic projector are smooth functions of $`U/d`$ near zero and converge uniformly to the leading ones for bounded $`U`$. Choose phases by overlap there. The transition of the chart cutoffs is outside the fixed slow support or in a Gaussian tail. A bounded partition of the sphere into smooth frame patches is understood. The leading line is rotation equivariant, since the connected Spin(8) stabilizer has no nontrivial character. The elementary comparison uses norm convergence alone. All charge estimates below are on the **leading** insertions.

Here are details of the charge error. In each link let $`J`$ be its complex structure, defined by taking the commutator with the unit-gap axial center divided by $`i`$. Use spin components with $`\gamma(n)`$ eigenvalues $`\sigma_s`$. The maximal isotropic subspace defining the occupied vacuum is

```math
\vartheta^{\rm link}_s(i y-\sigma_s J y)\xi(n)=0
 \quad\text{for every real link vector }y .
```

This fixes the sign by cancellation of the Gaussian derivative with the commutator field in each row of $`Q`$. There are eight eigenspaces counted with multiplicity for each sign, so the connected gauge stabilizer acts trivially on the line by normal ordering. Norms of multiplication by $`Y`$ and of a fast derivative on the Gaussian are $`O(d^{-1/2})`$ and $`O(d^{1/2})`$.

* The leading fast charge kills the inserted line by the displayed equation, using $`\gamma(n)\gamma_i=-\gamma_i\gamma(n)`$ in each transverse direction. The residual commutator fields outside the two internal charges contain $`UY`$ or $`Y^2`$ and cost $`O(d^{-1/2})`$.
* Derivatives of the Gaussian with respect to the center and of the fast spin line cost $`O(d^{-1})`$ in norm. Transverse frame rotation costs $`O(d^{-1})`$ times $`Y\partial_Y`$. The center cutoff contributes $`O(t^{-1})`$.
* For the eliminated gauge coordinates use the cotangent formula [Qi (A.3)–(A.6)](https://arxiv.org/pdf/2611.31649#page=22). The inverse orbit map costs $`O(d^{-1})`$. The components of its unscaled numerator are a bounded fermion generator, $`O(|Y|)`$ times a slow derivative, and $`O(|U|+|Y|)`$ times a fast derivative. The resulting longitudinal momentum therefore costs $`O(d^{-1/2})`$. The extra slow covector correction multiplies that one by $`O(|Y|/d)`$. Log derivatives of the Jacobian have size $`O(1/d)`$ in slow variables and $`O(|Y|/d^2)`$ in fast variables. These estimates use the fixed compact supports, the packet's bounded first derivative norm and the corresponding Gaussian moments. One can cut the fast variable at $`|Y|\le d^{1/4}`$ and restore it with exponentially small error. Clifford multiplication by the finitely many fixed-frame components has a bounded norm at fixed rank.

The residual charge on the product thus equals the Jacobi charge plus the two internal charges up to $`o(1)`$ in norm after isometric insertion. The internal error is bounded by the sum of the graph errors of the compact approximations times a bounded packet norm. All estimates may depend on the rank and on the approximations. Sending time to infinity first and taking a diagonal sequence of improving approximations, the evolved-back packets converge to $`\mathcal W f`$, and their charge images to $`\mathcal W q_\alpha f`$. Indeed errors replacing the internal state in the **norm** comparisons are bounded uniformly in time by the comparison map bound, since the true internal states are stationary. The exact physical charge commutes with time evolution. Closedness now proves (1), followed by graph density. The same construction intertwines rotations by covariance of the insertion. In particular the range reduces the charges, as can also be seen by intertwining their resolvents.

## 2. Exchange for two identical blocks

For unequal ranks fix the ordering of the two ranks. For equal ranks and the same internal singlet, work on the full Jacobi cover with the physical exchange constraint. In the standard normalization the exchange is $`x\mapsto-x`$ together with the relative spin parity, positive on $`44+84`$. Here is a sign check for this convention.

Conjugate by the determinant-one block exchange $`i\sigma_2\otimes 1_a`$. Use a real Hermitian orthonormal basis of $`a`$ by $`a`$ matrices including the trace direction. On each such letter the color rotation flips components 3 and 1 of the Pauli triple, fixing the scalar and component 2. In the lift of this path the exchange on those components is the product of $`c_{3s} c_{1s}`$ over 16 spin labels with $`c^2=1`$. Grouping the component-3 and component-1 products costs $`(-1)^{120}=1`$. Choose the real spin basis in pairs $`u_j,v_j`$ with $`\gamma(n)u_j=u_j`$ and $`v_j`$ the image of $`u_j`$ under a spin half-turn reversing $`n`$, i.e. by a Clifford bivector with one leg $`n`$. The resulting single-component chirality is positive on the oscillator vacuum and acts as its parity, since $`i^8=1`$ and this complex structure defines the weight-two line of [tidal §2](README.md#2-the-tensor-left-over-after-supersymmetry). Reversing all pair orientations also leaves chirality unchanged.

The component-3 product on the traceless letters is the graded swap of the two internal factors. Indeed in those oscillator coordinates it reverses the difference of the two sets of annihilators and preserves the sum and the joint empty state. Rotational singlet ground states have even parity, since a $`2\pi`$ spatial rotation acts by parity on each Clifford factor. On the trace letter it is just relative spin parity. For the fast fermions pair components 1 and 2 into complex modes. Their vacuum at $`n`$ fills one of the two eight-dimensional eigenspaces of $`\gamma(n)`$. The component-1 product complements all occupied places. In the interleaved basis the sign is positive both for the odd places and the even places, since the sums of zero-based occupied indices are 56 and 64. The spin half-turn takes the filled frame to its complement with the same orientation, because the eight possible minus signs multiply to one. This works for every Hermitian letter, and the bosonic Gaussian and positive half-density are unchanged. This proves the stated sign. For two distinct internal species of equal rank the exchange must also act on the species labels.

## 3. What is used physically

Only the outgoing two-BPS channel is selected. Positive-energy bound blocks or three or more outgoing blocks give other channels. Projecting onto the chosen pair can have zero norm at a specific energy or even throughout an interval. Equation (1) determines the symmetry of a nonzero amplitude. It does not ensure a nonzero decay probability. No step above gives a rate of convergence uniform in $`N`$.

[Back to the collection](../README.md)
