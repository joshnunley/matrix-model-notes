# Recovery at the proposed minimum energy

**Proof draft 4 of 4** · [Overview](README.md) · [Previous step](compactness.md)

Use the weak Fourier records (2) in [the compactness argument](compactness.md) as the observables, and minimize over sequences of matrices with uniformly bounded normalized second moment. Take a compactly supported probability $`\mu`$ and a compactly supported integral two-cycle $`T`$ in $`\mathbb R^d`$ with mass measure $`\nu=\|T\|`$. The classical functional is

```math
 \mathcal E(\mu,T)=
 \frac{1}{8\pi^2}\int\left(\frac{d\nu}{d\mu}\right)^2 d\mu,\tag{1}
```

with $`+\infty`$ if absolute continuity or square integrability fails. From [the lower bound](compactness.md), every such sequence of matrices representing these records has $`\liminf NV(X)\ge\mathcal E(\mu,T)`$. In fact for finite (1) there is a sequence, one tuple at every sufficiently large integer rank, with limit exactly (1).

In particular if only $`T`$ is prescribed, the optimum over trace probabilities is

```math
 \boxed{\displaystyle \inf_{\{X^{(N)}\}}\liminf N V(X^{(N)})
        =\frac{\mathbf M(T)^2}{8\pi^2}.} \tag{2}
```

This is a static variational statement for the **bosonic** potential with freely assigned longitudinal density. It does not compute an interacting quantum ground-state energy. For nonzero $`T`$ the optimal trace probability is $`\nu/\nu(\mathbb R^d)`$. A prescribed finite-cost pair with additional singular trace mass can use it for pointlike spectators.

## 1. Smooth parameterized surfaces and block allocation

Use finitely many closed connected oriented surfaces $`\Sigma_l`$, smooth maps $`x_l`$ to the ambient space and smooth positive measures $`\alpha_l`$ of respective masses $`p_l>0`$, with $`\sum_l p_l\le1`$. The maps need not be immersions. On each surface set $`\omega_l=2\pi\alpha_l/p_l`$. Quantize at size $`n_l`$ using a unital Hermitian quantization with the limits specified below, with $`n_l/N\to p_l`$ and total size at most $`N`$. For example use floors. Add scalar diagonal spectators for the remaining probability, choosing empirical distributions tending to the requested spectator measure. Vanishing leftover fractions may be placed at the origin. Use direct sums over these blocks.

Here are the external quantization inputs. At fixed closed surface and $`\int\omega=2\pi`$, take maps $`Q_m`$ with $`\sup_m\|Q_m(f)\| \lt \infty`$ for each smooth $`f`$. For a block of dimension $`m`$ use the operator-norm limits

```math
 Q_m(f)Q_m(g)-Q_m(fg)\to0,\qquad
 \frac{m}{\mathrm i}[Q_m(f),Q_m(g)]-Q_m(\{f,g\}_\omega)\to0
```

and $`m^{-1}\mathrm{Tr}\,Q_m(f)\to (2\pi)^{-1}\int f\omega`$. The sign convention is $`\{f,g\}_\omega\,\omega=df\wedge dg`$. Transposing all matrices changes the commutator sign if necessary. One construction uses a compatible complex structure and a positive line bundle of degree one, with curvature set by $`\omega`$. At tensor power $`k`$ Riemann–Roch gives $`m=k+1-\mathrm{genus}(\Sigma)`$ for all sufficiently large $`k`$. Thus every sufficiently large $`m`$ occurs and replacing $`k`$ by $`m`$ in the limit is harmless. See [Schlichenmaier, Theorem 3.3 and Proposition 3.9](https://arxiv.org/pdf/1003.2523#page=8) for the Toeplitz estimates and trace.

The trace probability tends to $`\sum_l x_{l\#}\alpha_l`$ plus the spectators. The orientation response tends to $`T'=\sum_l x_{l\#}[\Sigma_l]`$ independently of $`p_l`$. Indeed the factor $`N/n_l`$ in the rescaled bracket cancels the block fraction in (2) of the compactness proof, and $`2\pi`$ cancels the trace convention. The exponential test is legitimate by the product rule, bounded symbols, and uniform polynomial approximation on a bounded spectral interval at fixed map.

On $`\Sigma_l`$ let $`J_l`$ be the positive area measure of the map, so its density is the magnitude of the two first derivatives wedged together in local coordinates. The rescaled potential tends to

```math
 \sum_l \frac{1}{2p_l}\int_{\Sigma_l}
 \sum_{i \lt j}\{x_i,x_j\}_{\omega_l}^2\frac{\omega_l}{2\pi}
  =\frac1{8\pi^2}\sum_l\int_{\Sigma_l}
          \left(\frac{dJ_l}{d\alpha_l}\right)^2 d\alpha_l . \tag{3}
```

The identity uses the squared norm of the exterior product. Areas on the parameter surfaces count *before* cancellation. It is essential to have an approximation in which these areas converge to the mass of the desired net current.

## 2. Approximation of the cycle, with mass control

Apply [Ibrahim, Krishnamoorthy and Vixie, Theorem 2.5](https://arxiv.org/pdf/1411.0882#page=7), which records the integral case of Federer's polyhedral approximation. For the compact integral cycle choose integral polyhedral chains supported in a common ball, converging in flat norm with their masses converging to $`\mathbf M(T)`$ and boundary masses converging to zero. One can enforce a common bounding cube by clamping each coordinate to the cube. This piecewise linear map fixes the limit, has Lipschitz constant one and preserves integral polyhedral chains. The mass lower bound follows from lower semicontinuity. Cone each small boundary to a fixed point in the ball and subtract that cone. Its mass is at most the diameter times the boundary mass. This gives integral polyhedral **cycles** with the same convergence properties. The mass convergence follows also from lower semicontinuity.

Triangulate a cycle with cancellations already collected. Use one oriented triangle for each unit of multiplicity. Along every edge the oriented occurrences balance, so pair positive and negative copies and glue by their common parameter on the target edge. Each vertex link is now a disjoint union of circles. Split the vertex by link components. The result is a finite disjoint union of closed oriented surfaces with piecewise linear maps realizing exactly the chain and its mass. Coincident target points need not be identified further. A sufficiently fine subdivision gives ordinary surface charts, including Lipschitz cone-to-disk charts at vertices by a constant angular rescaling. In a compatible smooth surface structure the maps are Lipschitz.

Approximate each such map uniformly and in $`W^{1,2}`$ by smooth ambient-valued maps, using mollification in a finite atlas and a partition of unity. The two-derivative exterior products converge in $`L^1`$ by Cauchy–Schwarz. Hence both the pushed currents and the parameter areas converge, with image in a fixed enlarged ball. The measure $`\sum_l x_{l\#}J_l`$ of a suitable smooth approximating sequence converges weakly to $`\nu`$. In fact every weak limit dominates $`\|T\|`$ by the mass definition tested locally, and has exactly its total mass. This also treats arbitrarily high genus and multiplicity without a uniform quantization estimate over those parameters. The quantization limit is taken for **each fixed approximation** first.

## 3. Match the longitudinal measure

Suppose $`T\ne0`$. Decompose $`\mu=q\nu+\mu_s`$ with $`\mu_s`$ singular to $`\nu`$. Finiteness of (1) gives $`q>0`$ almost everywhere for $`\nu`$ and

```math
 p=\int q\,d\nu\in(0,1],\qquad
 8\pi^2 \mathcal E(\mu,T)=\int q^{-1}d\nu .
```

First take a positive continuous $`q`$ bounded above and away from zero on the common ball, normalized to integral $`p`$. On the smooth approximants use the parameter measures $`q(x_l)J_l`$, normalized by one common constant to have total mass $`p`$. This constant tends to one. Then the parameter probabilities pushed to the target tend to $`q\nu`$, and the sum on the right of (3) tends to (1), since integration against the parameter areas converges for both $`q`$ and $`q^{-1}`$. If any component has zero total area it contributes zero current and can be omitted.

Strictly positive smooth area densities for quantization can be achieved as follows. At fixed approximant add a small positive smooth density to each measure, approximate its resulting positive continuous density uniformly by a smooth one, then renormalize. The integral with squared area numerator converges back by dominated convergence, interpreting the integrand at zero area as zero. This also handles possible branch points. Use the scalar blocks for $`\mu_s`$. For measurable $`q`$, truncate to $`[1/R,R]`$ and approximate continuously in $`L^1(\nu)`$ within the same bounds, with tolerance tending to zero faster than $`R^{-2}`$. Both the function and reciprocal then converge in $`L^1(\nu)`$, by the reciprocal Lipschitz bound and integrability of the two tails. Restore the fixed integral by a factor tending to one. When $`T=0`$, commuting diagonal tuples already suffice for all $`\mu`$.

Diagonalize these limits slowly over increasing full ranks. For each approximation one can demand the required accuracy for the potential, second moment and finitely many Fourier tests, then advance to a finer approximation for all sufficiently large ranks. The common support ball for the **symbols**, convergence of their second moments and (3) ensure the required uniform second moment and energy. Equicontinuity extends a countable dense set of Fourier tests to local uniform convergence. This proves the claimed recovery. Together with the compactness proof this also covers the lower bound in (2) if only the area response is specified, by extracting the trace probability on a subsequence approaching the lower limit.

The matching energy is a statement about minimizing sequences of Hermitian tuples. The upper bound depends on the surface quantization and polyhedral approximation results cited above. It says nothing about the energy of an arbitrary quantization or a quantum ground state.

[Back to the membrane question](README.md)
