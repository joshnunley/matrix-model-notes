# From an index-two incidence tensor to a test of the $`R^4`$ coefficient

**Status.** The protected coefficient, Eisenstein series, winding computation and duality matching are known. See [Green, Gutperle and Vanhove (12)–(14)](https://arxiv.org/pdf/hep-th/9706175#page=6), [Green, Kwon and Vanhove §1](https://arxiv.org/pdf/hep-th/9910055#page=3) and [Guerrieri et al. (1)–(6), Appendix A](https://arxiv.org/pdf/2212.00151#page=1). The proposed organization here uses a single prime, a discrete boundary identity for violations of the cover rule, and the tensor cost of retaining the cover. The relevant Hecke correspondence and lattice eigenfunction are classical. This is a conditional reproduction of the target **outside** the matrix scattering computation. Nothing here proves that the matrix dynamics implements the cover relation, the protected normalization or T-duality.

## 1. One binary incidence table

Take the unit-covolume lattice $`\Lambda_z=y^{-1/2}(\mathbb Z+z\mathbb Z)`$ with $`z=x+iy`$, modulo rotation and basis change. Thus $`z`$ is on the modular surface. Each line $`\ell\subset\mathbb F_p^2`$ selects an index-$`p`$ sublattice by reducing the two winding labels modulo $`p`$. Contract

```math
I_p(a,b,\ell)=[(a,b)\in\ell],\qquad
 \sum_\ell I_p(a,b,\ell)=1+p[a=b=0].
```

There are three lines at $`p=2`$. Rescale each sublattice by $`p^{-1/2}`$ to restore unit covolume and sum its scalar observable. In a basis this operator is

```math
(H_p F)(z)=F(pz)+\sum_{r=0}^{p-1} F((z+r)/p).
```

For example the elements of the two types of unscaled sublattice are $`m+pnz`$ and $`pm+n(z+r)`$, respectively, with the common factor $`y^{-1/2}`$. Changing the lattice basis permutes the sublattices. In particular the rule is intrinsic on the modular surface.

Apply the table to the absolutely convergent lattice sum

```math
E(z)=\sum_{v\in\Lambda_z,\ v\ne0}\|v\|^{-3}.
```

Vectors in $`p\Lambda_z`$ receive $`p`$ extra copies and the unit-covolume rescaling gives $`p^{3/2}`$. Therefore

```math
H_p E=\lambda_p E,\qquad \lambda_p=p^{3/2}+p^{-1/2}. \tag{1}
```

The exponent three will be derived from the physical box below. More generally degree $`-2s`$ gives $`p^s+p^{1-s}`$. A separate input of interest is that an unknown compact correction **obeys** (1). This is a constraint on the observable, not a consequence of having a modular symmetry by itself.

## 2. One prime suffices under a boundary condition

Suppose a continuous modular invariant $`F`$ satisfies (1) at a single prime and

```math
F(x+iy)=A y^{3/2}+o(y^{3/2})
```

uniformly at the cusp. Then $`F=A E/(2\zeta(3))`$. For the proof first note the horizontal terms of $`E`$ give $`2\zeta(3)y^{3/2}`$. For $`b\ne0`$ summing in $`a`$ amounts to applying the whole-line unit grid to
$`y^{3/2}((t+bx)^2+b^2 y^2)^{-3/2}`$. The integral is $`2/(b^2\sqrt y)`$ and the absolute error is bounded by total variation $`2/(|b|^3 y^{3/2})`$. In particular

```math
E(x+iy)=A_* y^{3/2}+B_* y^{-1/2}+O(y^{-3/2}),
 \quad A_*=2\zeta(3),\qquad B_*=4\zeta(2)=2\pi^2/3. \tag{2}
```

The difference $`G=F-A E/A_*`$ is $`o(E)`$. If nonzero, $`|G|/E`$ attains a positive maximum. At a maximizing point the triangle inequality in (1) and positivity of the corresponding weights for $`E`$ force every neighbor to maximize as well. The repeated $`z\mapsto pz`$ neighbor reaches arbitrarily far into the cusp, impossible. This argument uses no differential equation or differentiability of $`F`$. For a bounded $`G`$ with bounded residual there is also the uniform estimate

```math
\|G\|_\infty\le\|(H_p-\lambda_p)G\|_\infty/
                   (\lambda_p-p-1)
```

since $`\lambda_p>p+1`$. The estimate alone does not bound the subleading cusp coefficient.

## 3. The error in the physical coefficient as a cover defect

Suppose now $`F=A y^{3/2}+B y^{-1/2}+o(y^{-1/2})`$ uniformly at the cusp and $`\delta_p=(H_p-\lambda_p)F`$. With unnormalized hyperbolic measure $`d\mu=dx\,dy/y^2`$,

```math
\boxed{\displaystyle
 \lim_{Y\to\infty}\int_{\mathcal F_{\le Y}} E\,\delta_p\,d\mu
    =(A B_*-A_* B)(p^{3/2}-p^{-1/2})\log p .} \tag{3}
```

Here $`\mathcal F_{\le Y}`$ is the standard fundamental domain cut at height $`Y`$. This is a discrete boundary flux calculation. The limit uses this truncation, with absolute convergence for example if the remainder is $`O(y^{-1/2-\epsilon})`$.

To prove it, orient each index-$`p`$ edge from a lattice $`\Lambda`$ to $`p^{-1/2}\Lambda'`$ for $`\Lambda'\subset\Lambda`$. The reverse edge is given by $`p\Lambda\subset\Lambda'`$ with the same rescaling. This involution preserves hyperbolic measure on the edge space. Indeed each local branch is a real fractional linear transformation of positive determinant, preserving that measure, with inverse a reverse branch up to basis change. Branches are counted with multiplicity and orbifold fixed points have measure zero. Thus in
$`\int_{\le Y}(E H_p F-F H_p E)`$ all edges with both ends inside cancel. On the compact core the neighbors stay bounded, and high in the cusp the only outgoing branch is $`z\mapsto pz`$ for $`Y/p \lt y\le Y`$. Translation back to the unit strip does not affect either function. The integrand on this branch is

```math
E(z)F(pz)-F(z)E(pz)
   =(A B_*-A_* B)(p^{3/2}-p^{-1/2})y+o(y).
```

Integrating one unit of $`x`$ and $`dy/y^2`$ gives (3). It distinguishes preserving the leading term from preserving the contact coefficient. In particular a compactly supported smooth modular perturbation changes the cover rule but has zero integrated defect. With $`A=A_*`$, an absolute integral bound on $`E|\delta_p|`$ gives an explicit error bar on $`B`$ and hence on $`B/64`$ if the physical matching applies.

## 4. Physical normalizations and the part duality supplies

Use $`16\pi G_{11}=(2\pi)^8\ell_{11}^9`$. Input the maximally supersymmetric scalar-box expression for the four-point amplitude divided by its tree kinematic tensor, with **three** boxes and coefficient $`(\kappa/2)^2=8\pi G_{11}`$ in the convention of [Bern et al. (2.31)–(2.32)](https://arxiv.org/pdf/hep-th/9802162#page=12). In the notation of (1)–(2) of the bootstrap paper the tree scalar is $`1/(stu)`$, so the factor $`stu`$ multiplying the tree cancels. Use the Euclidean box for the local term. The compactification is on a flat two-torus with period lattice $`2\pi\ell_{11}\sqrt V\,\Lambda_z`$.

The zero external momentum Schwinger integrand for four denominators has $`t^3/6`$. The continuum Gaussian heat integral contributes $`(4\pi t)^{-11/2}`$ times the image sum after Poisson summation on the two compact axes. For nonzero winding of physical length $`d_v`$, each of the three boxes contributes

```math
\frac1{6(4\pi)^{11/2}}\int_0^\infty t^{-5/2}e^{-d_v^2/(4t)}dt
 =\frac{4\sqrt{\pi}}{6(4\pi)^{11/2}}d_v^{-3}.
```

The compact massless integral in nine uncompactified dimensions is infrared integrable at this order. Contributions in the nonzero winding sum are positive and their integrated sum converges. Substituting $`d_v=2\pi\ell_{11}\sqrt V\,\|v\|`$ and $`3\cdot8\pi G_{11}`$ yields

```math
\text{nonzero winding coefficient}
   =\frac{\ell_{11}^6}{64}\,V^{-3/2} E(z).
```

This derives both the exponent and the factor $`1/64`$, independently of the value of the counterterm. Zero winding is ultraviolet divergent and the incidence calculation does not choose its finite part. Include a finite $`\ell_{11}^6\alpha_{11}`$ and assume the protected interaction has no additional contributions with different moduli dependence at this order. In the dimensionless nine-dimensional convention $`\ell_9^7=\ell_{11}^7/V`$, this gives

```math
\alpha_9=V^{6/7}\alpha_{11}+\frac1{64}V^{-9/14} E(z).
```

For $`\nu=V^{3/2}`$ these are exactly the two powers in the published formula.

On a rectangular torus take $`V=r_{10}r_{11}`$ and $`y=r_{10}/r_{11}`$ where radii are in eleven-dimensional Planck units. In the type IIA description the radius in string units is $`r_A=r_{10}\sqrt{r_{11}}`$. The ratio of the volume factors multiplying the local term and the subleading term of (2) is $`V^{3/2}y^{1/2}=r_A^2`$. After factoring out the common nine-dimensional coupling they thus have reciprocal radius powers. Explicitly put $`g_A=r_{11}^{3/2}`$ and hold $`g_9^2=g_A^2/r_A`$ fixed. Then $`V^{6/7}=g_9^{2/7} r_A`$ and $`V^{-9/14}y^{-1/2}=g_9^{2/7}/r_A`$. The tree term has another coupling power. The extra physical matching of the IIA and IIB one-loop pieces under inversion of the radius, as used in [Green et al. (14)](https://arxiv.org/pdf/hep-th/9706175#page=7), equates the two coefficients. We obtain

```math
\boxed{\alpha_{11}=B_*/64=\pi^2/96.}
```

This last equality needs the one-loop identification and duality, beyond modular invariance of the shape. Any extra constant in the eleven-dimensional local term leaves all of (1)–(3) for the shape unchanged. A matrix derivation would have to justify the physical inputs.

## 5. The open charge reappears

For completeness the Fourier coefficient at nonzero integer $`k`$ is

```math
\widehat E_k(y)=
  8\pi\sqrt y\,|k|\, K_1(2\pi|k|y)
       \sum_{b\mid |k|,\ b>0} b^{-2}.
```

Indeed Poisson summing the $`a`$ variable for $`b\ne0`$ gives harmonics $`\exp(2\pi i h b x)`$. The transform of $`(t^2+c^2)^{-3/2}`$ at $`h\ne0`$ is $`(4\pi |h|/c)K_1(2\pi|h| c)`$ by the same heat integral with a Gaussian transform. Summing $`hb=k`$ gives the coefficient, including both signs of $`b`$. The zero harmonic has the two terms of (2) exactly. This is the familiar divisor sum of the instanton sector. **Before** contracting the summands with the analytic weights, the positive branch of the incidence tensor with $`h,b\le m`$ is precisely the integer table $`[hb=k]`$ of [the arithmetic cost theorem](flux.md). Its norm-error statement is about this unweighted table. The exponentially weighted series at fixed $`y`$ can be much easier to approximate.

The cover itself has a second cost comparison. For $`q=p^a`$ at fixed prime the cyclic index-$`q`$ sublattices are the preimages of lines over $`\mathbb Z/q`$ generated by a primitive vector. Their charts are $`b=s a'`$ with $`s`$ arbitrary, and $`a'=t b`$ with $`p\mid t`$, where $`(a',b)`$ are the two winding labels. In both charts the tensor is a modular product or its coordinate restriction. Its open-label leading cost at three planar sites is the half-perimeter times $`\log_2 q`$ under the same hypotheses as the arithmetic cost theorem. The upper bound uses two charts. The full first chart retains a fixed fraction of the squared norm, giving the lower bound including the two errors. When the line label is summed, a vector divisible by $`p^j`$ but not $`p^{j+1}`$ for $`0\le j \lt a`$ occurs on $`p^j`$ lines. This follows by reducing a primitive generator modulo $`p^{a-j}`$ and counting lifts in its chart. The zero vector occurs on $`q+q/p`$ lines. Consequently the closed output is a sum of $`O(a+1)`$ products of two single-label divisibility indicators with scalar coefficients. It needs zero leading wire cost with the permitted subpolynomial branching. This is why retaining the different covers as possible probes imposes much more than their trace.

[Reproducible checks](../checks/covers.py) use the finite incidence lists, the actual Fourier series, an independent lattice sum, a deliberately defective cover law, the loop normalization and the radius powers.

[Back to the collection](../README.md)
