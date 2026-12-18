# Two simultaneous errors on signed abelian relations

*Proposed extension of an argument in [Arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex), subject to review of both this proof and its preprint inputs.* Use it for a finite relation whose support is an affine subgroup, including a charge-conservation law. The tensor can have an arbitrary sign on each allowed tuple. For [the modular three-form test](flux.md) the growing alphabet matters, and the error is measured on the **whole** table. The [finite audit](../checks/relations.py) checks the construction, including the internal sums.

Extracting an induced matching can concentrate the error on the zeros one keeps. A Fourier diagonalization over the complex numbers need not respect integer divisibility. Here projection orders select boundary information directly. A reversed digit convention works in *all* orders at once. An average over independent internal signs and translations deals with the norm error without a common order for evaluating the perturbed tensors.

## 1. Claim

Use base-two logarithms. Fix finitely many sites $`S`$ in Euclidean space $`\mathbb R^k`$ and place the coordinate $`j`$ of $`\prod_j A_j`$ at $`x_j\in S`$. The $`A_j`$ are finite abelian groups. All coordinates at a site are grouped. Put $`C\le\prod_j A_j`$ and

```math
Y=\sum_{c\in C+v} s_c\bigotimes_j e_{c_j},\qquad s_c\in\{-1,1\}.
```

For $`I\subseteq J`$ put $`f(I)=\log|\pi_I C|`$. Define $`w`$ by the Gaussian cut formula

```math
w=\frac{\sqrt{2\pi}}2\,\mathbb E_{g\sim N(0,I_k)}
 \int_{\mathbb R}\left[f(U)+f(J\setminus U)-f(J)\right]dt,\quad
 U=\{j:g\cdot x_j>t\}.
```

Use **unsigned** support ranks here even if the tensor carries signs. Equivalently, order coordinates by decreasing $`g\cdot x_j`$, breaking ties consistently. If $`b_j`$ is the increment of $`f`$ when $`j`$ joins its predecessors, then $`w=\int\sum_j b_j(g)\,g\cdot x_j\,d\sigma(g)`$ on the unit sphere. The rotation-invariant measure is normalized so that the integral of a support function equals $`\sqrt{2\pi}`$ times its expectation on a standard Gaussian. For the equivalence, sum the increments by parts, average the expression with that for $`-g`$ and integrate the gaps between consecutive scores. Ties have zero gap. Write $`\Delta(S)`$ for the integral of $`\max_{x\in S}g\cdot x`$, the half-perimeter in the plane with the segment convention.

Let $`\mathcal P`$ be the supremum of log values over **all** compatible ordinary complex spectral systems on the whole Euclidean flat in the source's normalization. They charge $`d\log r`$ for a wire of dimension $`r`$ and length $`d`$, and $`\Delta(S)\log r`$ for a common label on $`S`$. They are monotone under local linear maps, additive on products and obey the log-sum bound on ordinary sums. In particular a sum of $`m`$ images of wire products of cost at most $`W`$ has $`\mathcal P\le W+\Delta(S)\log m`$. We do not postulate a unique value on an arbitrary tensor.

Suppose $`Y=Z+L+G`$, entrywise $`Z\in 2^{-B}\mathbb Z`$, $`G\in 2^Q\mathbb Z`$ for integers $`B\ge0,Q\ge1`$. Define

```math
\alpha=\log(1+3\|L\|_F/\|Y\|_F),\qquad
 \beta=B/(B+Q),\qquad \theta=1-\alpha-\beta .
```

For $`\theta>0`$ the proposed extension is

```math
\boxed{\quad\theta(w-\mathcal P(Z))\le
 \alpha K_L+\beta K_G+\Delta(S)\,\mathsf h(\theta,\alpha,\beta),\quad
 K_A=\max(0,\mathcal P(A)-w).\quad} \tag{1}
```

Here $`\mathsf h`$ is Shannon entropy in bits, $`K_0=0`$. One may bound either excess by $`\mathrm{diam}\,(S)\sum_j\log |A_j|`$ by gathering all ports. When $`G=0`$ and there is no grid requirement use $`\beta=0`$ with arbitrary complex $`Z,L`$. A nonzero $`Y`$ with $`\theta>0`$ forces $`Z\ne0`$ by looking at its support. A zero $`w`$ is trivial.

The [preprint's Gaussian cut theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6991-L7066) computes the exact ordinary value for the unsigned code. Its [two-error theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2000-L2064) treats products of shared indices. Here the proposed extra step is a common reversible contraction for general signed codes, permitting **both** errors in the cut bound. Equality of the value with $`w`$ is not claimed for arbitrary signs.

## 2. A connector independent of projection order

Split the abelian groups into cyclic prime power ports, keeping their positions. Translate away $`v`$. Use the ordinary perfect character pairing of each $`A_j=\mathbb Z/p^a`$ with its dual and the annihilator code $`C^\perp`$. No Fourier map is applied to the entries. Each tile uses $`C`$ with the given signs. Each check uses the indicator of $`C^\perp`$.

Read tile coordinates in decreasing score and check coordinates in **reverse** order. If $`H`$ and $`T`$ are respectively the predecessors and successors of $`j`$ in tile order, the choices at $`j`$ after a feasible tile prefix are a coset of size $`d_j=|\pi_{H+j} C|/|\pi_H C|`$. For a feasible check prefix the size is $`|A_j|/d_j`$. Indeed

```math
|\pi_I C^\perp|=\frac{\prod_{i\in I}|A_i|}{|C|}\,|\pi_{I^c} C|
```

by counting the annihilators supported on $`I^c`$. Take the ratio at $`T+j,T`$. These identities use only character orthogonality and cardinalities.

If $`d_j=p^b`$, the tile fixes the low $`a-b`$ digits and the check fixes the low $`b`$ digits. Identify a check value $`z`$ with the tile value

```math
\rho_j(z)=\mathrm{rev}\,_{p,a}(z)+u_j \pmod {p^a}
```

where all $`a`$ digits, including leading zeros, are reversed. The translation $`u_j`$ is arbitrary and may differ on each wire. The two cosets now intersect in exactly one compatible pair. Subtract $`u_j`$ before testing the tile residue. This works **without knowing $`b`$ when the connector is installed**. An independent sign depending on $`z`$ can be attached to each connector. Using the ordinary identity connector can fail already for the order-two subgroup of $`\mathbb Z/4`$.

## 3. One network for every direction

Use the [boundary flux lemma](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1700-L1767) and [the preprint's modular flats](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1273-L1281) as inputs. That lemma lower bounds a uniform spectral bound for a high-precision approximation to a signed boundary table. In each chamber of directions, its support must project bijectively onto a full set of incoming words. The lower bound is the integrated projected position of those incoming bits up to a sublinear loss. The remaining hypotheses are addressed below.

Give each scalar port its own lattice unit vector $`e_j`$, even at coincident positions. Map $`\pi e_j=x_j`$. For $`r`$ ports put tiles at $`o\in[R]^r`$ and checks at the union of their translates $`y=o+e_j`$. The port $`j`$ of a tile connects to the port $`j`$ of the corresponding check, at $`\pi y/R`$. The remaining check ports are external. Expose each such port in its separate base-$`p`$ digits. Use the same check and tile support throughout. Write $`m`$ for the number of checks per box, $`n_0=R^r`$ for the number of tiles. Then $`m-n_0=O(R^{r-1})`$.

For each generic direction process edges by **decreasing projected midpoint** $`g\cdot\pi(y-e_j/2)`$, also for the hypothetical tile at an external leg. Use a secondary linear functional on the lattice with distinct coordinate scores, then an arbitrary tie break. At a tile this gives the desired decreasing order and at a check it gives the reverse order. At each internal edge the two prefixes extend uniquely at that edge by §2. At an external check port take the free **high** $`a-b`$ digits as incoming. They determine its value given the earlier check values. By induction each incoming word produces a unique valid labeling. Conversely every valid labeling is recovered from its incoming word. Even if projected positions coincide the secondary order is consistent. Only comparisons between ports at a common vertex matter, so there are finitely many fixed chambers. The contracted ideal table therefore has entries $`0,\pm1`$, with no cancellation on its support.

There are $`(m-n_0)\log |C^\perp|`$ incoming bits per box, independent of direction. Their integrated moment is computed by counting all check ports and subtracting internal ports. At a check the sum of the incoming bit counts $`c_j=\log|A_j|-b_j`$ is constant and all positions coincide, contributing zero on integration. Each subtracted tile contributes

```math
-R^{-1}\int\sum_j c_j\,g\cdot\pi(o+e_j)\,d\sigma(g)=w/R .
```

Thus $`t=R^3`$ parallel boxes have flux $`Nw`$ and $`O(N)`$ boundary bits, where $`N=tR^{r-1}`$. Binary wire probes simply enlarge the code by independent diagonal factors and add their costs to $`w`$.

## 4. The second moment without a causal factorization

Let $`A=t(m-n_0)\log |C^\perp|`$, $`n=tn_0=RN`$. At each internal edge draw an independent uniform translation $`u`$ and independent fair signs for each possible value of $`z`$. With these choices shared across the expansion, replace each tile by an arbitrary tensor $`V_o`$ of the same shape. For the resulting boundary tensor $`D`$,

```math
\mathbb E\|D\|_F^2
 = |C^\perp|^{tm}\prod_{o=1}^n \frac{\|V_o\|_F^2}{\prod_j |A_j|}
 = 2^A \prod_{o=1}^n\frac{\|V_o\|_F^2}{\|Y\|_F^2}. \tag{2}
```

To see this, expand the square for a fixed external word. The signs kill any pair differing at even one internal check symbol. Sum over the external words. The remaining assignments are arbitrary independent check words. For each fixed assignment the translations make every internal tile input independent uniform. Use $`|C||C^\perp|=\prod_j|A_j|`$. This proof does not treat the perturbed tensor as a reversible circuit. Nor does it use a Fourier change of basis on the error terms.

## 5. Finishing the transfer

Here are details to specify precisely the dependence on the [source transfer proof](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2066-L2372). Suppose (1) fails, with $`d=w-\mathcal P(Z)>0`$. The source's wire probe lemma makes bounds on $`Z,L,G`$ valid up to arbitrary fixed slack $`\delta`$ at every nonexpansive image into an ordinary spectral space, after appending a common product of wires and adding its cost. Use a separate probe for the common binary selector on $`S`$ and append two copies per tile as in that proof. Denote the total additional cost per tile by $`a_0`$. All probes are independent code factors in §§2–4, with signs $`+1`$. Use their original positions along with those of $`Y`$. Thus the required boundary flux becomes $`N(w+a_0)`$.

Choose $`\ell>\alpha,u>\beta`$ with sum below one and sufficiently close to the endpoints. First expand $`Y=L+(Y-L)`$ at the tiles. By (2) and the triangle inequality in mean square, all terms using $`L`$ more than $`\ell n`$ times have sum of root mean square norm bounded by

```math
2^{A/2}\sum_{j>\ell n}\binom nj\epsilon^j(1+\epsilon)^{n-j}
 \le 2^{A/2}(2^{-\ell}(1+3\epsilon))^n,\qquad
 \epsilon=\|L\|_F/\|Y\|_F .
```

Here $`A`$ includes probe factors. The estimate is on the norm of the discarded sum in mean square. Some fixed choices of signs and translations achieve this bound, $`2^{-\Omega(n)}`$ since $`A=O(N)`$. This error has denominator dividing $`2^{Bn}`$ in the grid case. **Only now** expand $`Y-L=Z+G`$. Terms with over $`un`$ occurrences of $`G`$ are divisible by at least $`2^{\lceil (uQ-(1-u)B)n\rceil}`$. All connectors are integral. Since $`n=RN`$, these two errors meet the high-precision boundary test with $`\log(2+Bn)=o(N)`$. For unrestricted complex norm errors omit the $`G`$ expansion.

For the remaining terms first fix counts of $`Z,L,G`$ across the $`t`$ parallel copies at each center. With frequency vector $`p`$ there, sum the arrangements at that center before contracting the checks. A local selector uses at most $`t\mathsf h(p)`$ bits. The two binary selector probes per tile cover this many since $`\mathsf h(p)\le\log 3 \lt 2`$. The connector permutations and signs on every probe are the same across alternatives, so probe factors can be pulled out. Before spatial rescaling, the uniform bound per tile averaged over centers is at most

```math
w+a_0-p_Z d+p_L K_L+p_G K_G+\Delta(S)\mathsf h(p)+3\delta ,
```

now with $`p`$ the global frequencies by concavity of entropy. Checks and all contractions act locally. For $`p_Z>0`$ the correction cost divided by $`p_Z`$ is nondecreasing in either correction fraction at fixed other fraction. For the entropy part, multiplying its derivative in $`p_L`$ by $`p_Z^2`$ gives $`-(1-p_G)\log p_L-p_G\log p_G\ge0`$. The other derivative is symmetric. The strict violation thus permits cutoffs and slack giving a uniform deficit $`\eta>0`$ since $`p_L\le\ell,p_G\le u`$.

After rescaling there is a deficit $`\eta N`$. The boundary positions lie in a fixed bounded region. Move them to a fine fixed mesh using wires, making the total transport cost and the change in integrated moment each less than $`\eta N/4`$. The number of count lists is at most $`(t+1)^{3R^r}`$, with logarithm $`o(N)`$. Summing them on this fixed mesh using a spanning tree as a selector still leaves a linear deficit. This contradicts the boundary flux lemma. This last step uses the source's nonexpansive extension property for uniform network bounds. The finite checks do not independently certify that theorem or existence of modular flats.

## 6. Variant and checks

For a single Latin relation on $`h`$ alphabets of equal size $`D`$ where *every* choice of $`h-1`$ entries determines the last, use an equality check. In decreasing tile order choose the first $`h-1`$ letters freely. In the reverse check order choose only the first freely. Exactly one endpoint is free at each port. Any connector permutation works, (2) remains valid with $`|C|=D^{h-1}`$ and $`|C^\perp|=D`$, and the integrated score is $`\Delta(S)\log D`$ by reflection of $`g`$. Independent wire probes obey the same rule. This permits nonabelian multiplication too. No ordinary upper bound of the same size for arbitrary Latin relations is implied.

The checks enumerate compatible coset pairs, direction-dependent projections, explicit small boundary contractions and the second moment. [Arithmetic flux](flux.md) applies the method twice and states the precision hypotheses.

[Back to the collection](../README.md)
