# Two prices for the three-form charge

Averaging $`\exp(2\pi i t(xy-k))`$ over $`t`$ gives $`[xy=k]`$ with exact Haar projection and $`[xy=k\bmod m]`$ with the uniform $`m`$-point rule. Put the three open slots at planar sites $`X,Y,K`$ in a fixed auxiliary placement $`S`$, possibly with fixed helper sites. A wire of dimension $`r`$ costs its length times $`\log_2 r`$. One summand may apply any complex linear map at each site to a product of wires. Price the **largest summand** of an ordinary sum of at most $`2^{o(\log m)}`$ such terms. We consider the following two different tables.

| Inputs | Charge slot | Leading cost per $`\log_2 m`$ |
|---|---|---|
| $`x,y\in\mathbb Z/m`$ | $`k\in\mathbb Z/m`$, product modulo $`m`$ | $`(\vert X-Y\vert +\vert X-K\vert +\vert Y-K\vert )/2`$ |
| $`1\le x,y\le m`$ | $`1\le k\le m^2`$, ordinary product | $`\vert X-K\vert +\vert Y-K\vert`$ |

**Proposed sharp bounds.** In each case the displayed expression times $`\log_2 m`$, up to $`o(\log m)`$, is achievable exactly and necessary even for simultaneous approximation. Write the table as $`T=Z+L+G`$, where $`Z`$ is the output of the summands, with entries in $`2^{-B}\mathbb Z`$, and $`G`$ is unrestricted in $`2^Q\mathbb Z`$, $`Q\ge1`$. Require $`B/Q\to0`$ and $`\|L\|_F/\|T\|_F\to0`$. Here $`\|T\|_F=m`$. The lower bound also holds for complex norm approximation without $`G`$ or grids. The modular **charge** $`m`$ is unrelated to the modular **error** $`2^Q`$. When discussing exact outputs the wire maps themselves can use complex entries. Constraints on their size, locality beyond the wires or arithmetic precision would change the upper-bound problem.

The first lower bound uses [our proposed two-error extension for relations](relations.md). The second uses only the [source theorem for wire products](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2030-L2064). The difference, half the detour through $`K`$, is intrinsic to these resources and tables. In a unit equilateral placement the costs are $`1.5`$ and $`2`$ bits of total wire capacity per bit of input range. The first table identifies physically different integral charges. This is a quantification of the information lost to wrapping, with a different output alphabet in the two tests. It does not assign a spatial metric to the cycles or compute the cost of the full path integral.

## 1. No primality assumption in the modular test

Group input residues by $`d=\gcd(x,m)`$ and $`e=\gcd(y,m)`$, including zero. Set $`t=\gcd(de,m)`$ and $`n=m/t`$. Write $`x=da,y=eb`$ with $`a\in U_{m/d}`$ and $`b\in U_{m/e}`$, where $`U_s=(\mathbb Z/s)^\times`$ and $`U_1`$ is trivial. The natural maps onto $`U_n`$ are surjective with equal fibers by prime-power reduction and the Chinese remainder theorem. Output charges are precisely $`de\,c\bmod m`$ for $`c\in U_n`$, and this labeling is injective since $`de/t`$ is coprime to $`n`$. Thus the block is an inflated copy of the abelian relation $`ab=c`$ in $`U_n`$.

The divisor count $`\tau(m)=m^{o(1)}`$. Indeed for every fixed $`\delta>0`$ and all sufficiently large primes $`p`$, $`a+1\le p^{\delta a}`$ for all $`a\ge0`$. At each of the finitely many other primes the ratios are bounded. The same estimate controls $`2^{\omega(m)}`$ where $`\omega`$ counts distinct primes, and $`|U_m|\ge m/2^{\omega(m)}`$.

**Lower bound.** With $`x`$ uniform, $`\Pr(d>4\tau(m))\le\sum_{d\mid m,\,d>4\tau(m)}1/d\le1/4`$. The blocks with both divisors small therefore have at least half the total squared norm. Some such block has relative error at most $`\sqrt 2\|L\|_F/m`$ by weighted averaging over disjoint input blocks. In that block $`n\ge m/(16\tau(m)^2)`$ and $`\log |U_n|=\log m-o(\log m)`$.

Keep only the indicated output labels and choose an independent uniform representative in each input fiber. This is a coordinate restriction. The expected squared error is at most the full block error squared divided by the two fiber sizes multiplied together. The same division takes the block's squared norm to $`|U_n|^2`$. Hence one choice gives a copy of $`[ab=c]`$ with vanishing relative error and unchanged grids. In particular, rare units in the **original** modulus cause no blowup. Taking just the unit block of the original table would leave a gap for general $`m`$.

The cut rank of the unit relation is $`|U_n|`$ at each of the three nontrivial bipartitions. In the Gaussian cut formula the weight is the half-perimeter $`\Delta(X,Y,K)`$ times $`\log |U_n|`$. By [the method](relations.md#1-claim) both excess terms are $`O(\log m)`$ and have vanishing coefficients, the entropy cost is bounded and the branch cost is at most $`\Delta(S)\log(\#\text{terms})=o(\log m)`$. This gives the lower bound. The Latin variant of the argument suffices.

**Upper bound.** The orthogonality sum $`|U_n|^{-1}\sum_\chi\chi(a)\chi(b)\overline{\chi(c)}`$ gives the tensor from one common label of size $`|U_n|`$. Duplicate entries within each fiber, insert the output embedding and extend by zero outside the block. Add the $`\tau(m)^2`$ blocks. This uses arbitrary complex maps but the final tensor is integral.

To supply any diagonal of size $`m`$ from wires, the standard [triangle extraction](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L3705-L3743) suffices. Briefly, put independent letters $`i,j,k`$ modulo $`r`$ on the three wires. Take a progression-free set $`A`$ in $`[0,r/3)`$ of size $`r^{1-o(1)}`$. At the three vertices keep respectively $`j-i\in A`$, $`k-j\in A`$, $`k-i\in 2A`$. Then $`j-i=k-j=a\in A`$, and every retained local pair recovers $`(i,a)`$. For existence, take length $`l\asymp\sqrt{\log r}`$ digit vectors in base $`2b`$, $`b=\lfloor(r/3)^{1/l}/2\rfloor`$, using digits $`0,\ldots,b-1`$. Take a most frequent sum of squared digits. There are at most $`1+lb^2`$ squared lengths, addition has no carry, and equality in the strict convexity inequality excludes nontrivial midpoints. This is the [Behrend sphere argument](https://arxiv.org/abs/0801.4310). Thus one can take $`\log r=\frac12\log m+O(\sqrt{\log m})`$ with $`r|A|\ge m`$. Keep as many labels as needed. This proves the upper bound even for composite moduli.

## 2. Exact integer charges

The upper bound sends $`x,y`$ independently to $`K`$ and computes their product there. For the lower bound we need a large rectangle of uniquely decodable products whose **whole restricted error** stays small.

Put $`h=\max_{a\le m}\omega(a)=o(\log m)`$ since an integer with $`h`$ distinct primes is at least $`(h+1)!`$. Color each prime independently left or right with equal probabilities. A number $`a`$ can be kept on a side only if all its prime factors have that color. Thin each eligible integer independently on that side with retention probability $`2^{\omega(a)-h}`$. The resulting sets $`A,B'`$ satisfy

```math
\Pr(x\in A,\,y\in B')=2^{-2h}[\gcd(x,y)=1].
```

For an included pair the product uniquely recovers both factors by their colors. At least a quarter of all pairs are coprime by $`\sum_{j\ge2}j^{-2}\le 1/4+\int_2^\infty x^{-2}dx`$. Hence $`\mathbb E |A||B'|\ge m^2 2^{-2h}/4`$. The expected squared error on the retained inputs, even keeping every output, is bounded by $`2^{-2h}\|L\|_F^2`$.

For $`\epsilon=\|L\|_F/m>0`$, select a realization for which $`|A||B'|`$ minus the retained squared error divided by $`8\epsilon^2`$ is at least $`m^2 2^{-2h}/8`$, by expectation. If $`\epsilon=0`$ use the size alone. Each input set then has size $`m^{1-o(1)}`$. Restrict $`K`$ to their products, now labeled by pairs. The target is exactly two independent wires and the relative error is at most $`\sqrt8\epsilon`$. No arithmetic operation on entries was used. The two-error theorem for products of shared labels proves the claim.

## 3. Limits and comparisons

These bounds concern the **open** charge index before magnetic weights or cancellations. The errors here have a mathematical meaning for approximate or congruence-based contraction algorithms. A large multiple of $`2^Q`$ is not generally invisible in a physical amplitude.

[The finite checks](../checks/flux.py) audit the valuation blocks, character construction, triangle restrictions and prime coloring probabilities. The inputs use only integers for the combinatorial tests. These computations cannot show that any preprint or asymptotic proof is correct.

[Back to the collection](../README.md)
