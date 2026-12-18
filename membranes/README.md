# When do matrices describe a membrane?

**Status** — AI-generated proof drafts for a static variational problem. The full proofs need independent review.

Can bounded matrix energy force an oriented surface in the limit? The proposed answer concerns net area. Opposite orientations can cancel, and the trace density can be diffuse. The ambient Euclidean space is fixed throughout.

Run [the finite checks](../checks/membranes.py) from the repository root with `python checks/membranes.py`.

## Quantities and proposed result

Let $`d\ge3`$ be fixed. At each size $`N`$ let $`X_1,\ldots,X_d`$ be Hermitian $`N\times N`$ matrices and set $`\tau_N=N^{-1}\mathrm{Tr}`$. Brackets in this folder mean the ordinary matrix commutator. Use $`\mathrm i^2=-1`$.

```math
 C_{ij}=\frac{N}{\mathrm i}[X_i,X_j],\qquad
 \mathcal V_N=\frac12\sum_{i \lt j}\tau_N(C_{ij}^2).
```

Assume uniform bounds on $`\mathcal V_N`$ and on $`\sum_i\tau_N X_i^2`$. The measurement at wave vector $`k\in\mathbb R^d`$ is

```math
 m_N(k)=\tau_N e^{\mathrm i k\cdot X},\qquad
 t_{N,ij}(k)=2\pi\tau_N(C_{ij}e^{\mathrm i k\cdot X}).
```

The proposed [compactness argument](compactness.md) gives subsequences converging locally uniformly in $`k`$ to the Fourier records of a probability $`\mu`$ and a closed integral two-current $`T`$. A current here integrates two-forms. An integral cycle carries an oriented tangent plane and an integer multiplicity almost everywhere on a countably rectifiable set of finite total area, and has zero boundary. Write $`\nu=\|T\|`$ for its mass measure and $`\mathbf M(T)`$ for the total mass.

For compactly supported $`\mu`$ and $`T`$ as above, the proposed [recovery construction](recovery.md) yields

```math
 \inf_{\text{sequences realizing }(\mu,T)}\liminf_{N\to\infty}\mathcal V_N
 = \frac{1}{8\pi^2}\int\left(\frac{d\nu}{d\mu}\right)^2\,d\mu .
```

The right side is infinite unless $`\nu\ll\mu`$ and the derivative is square integrable. Freely choosing the density for a prescribed compact cycle gives the candidate value $`\mathbf M(T)^2/(8\pi^2)`$. For nonzero $`T`$ the optimizer would be $`\mu=\nu/\mathbf M(T)`$.

## Where to check the argument

| Step | Content | Main point to challenge |
| --- | --- | --- |
| [Index estimate](index-estimate.md) | Integrate a three-matrix signature over probe centers. | Can many eigenvalues near zero invalidate the resolvent bound? |
| [Weak measurement](weak-current.md) | Compare the signature to a commutator trace against a smooth test. | Is the error uniform in outlying eigenvalues and matrix size? |
| [Compactness](compactness.md) | Project to triples and slice the limit back in $`d`$ dimensions. | Does projection retain enough information to exclude diffuse signed slices? |
| [Recovery](recovery.md) | Approximate a cycle by parameterized surfaces and allocate matrix blocks. | Are multiplicity, density and mass all preserved in the correct order of limits? |

Berenstein and Dzienkowski already introduced the [three-matrix index](https://arxiv.org/abs/1204.2788). The slicing criterion is due to [White](https://arxiv.org/abs/math/9907209), with the normal-current formulation given by [Jerrard](https://www.numdam.org/item/ASNSP_2002_5_1_4_905_0/). The step offered for scrutiny is the passage from the bounded commutator energy to the integer slices, followed by the matching recovery construction.

The bound is on the bosonic potential alone. A small total energy in a supersymmetric quantum system need not provide it. There is no assertion here about time evolution, stability of a quantum membrane or the emergence of the ambient space.

[Quantum preparation](quantum/) treats a separate upper bound for trial states in the interacting model.

[Back to the collection](../README.md)
