# When two supercharges disagree on two colors

Take a [common-axis pair](poisson.md), $`Z_a=u_a\cdot X`$, and write

```math
W_{ab}=[Z_a,Z_b]/i,\qquad
 \mathscr B(U,V)=\sum_{I,J} L_{IJ}\mathrm{Tr}\,(U_I V_J).
```

The $`6`$-component arrays below are indexed by $`a \lt b`$. The cyclic trace makes $`\mathscr B`$ symmetric. On commuting variables $`\mathscr B(H,H)`$ at rank one is twice the Pfaffian. For matrices its vanishing is an additional condition.

## 1. Trace criterion on the invariant core

Given six holomorphic matrix polynomials $`F_I(Z)`$ transforming by conjugation, set

```math
\mathcal Q(F)=q_\epsilon+i q_\eta+
 \sum_{I,a}(h_I^T\theta^a)\mathrm{Tr}\,\big(T_a(F_I-W_I)\big).
 \tag{1}
```

Include all colors, with the identity among them. Take the real and imaginary quadratures by using the operator adjoint, so each is formally self-adjoint. Then on singlets

```math
\boxed{\displaystyle\mathcal Q(F)^2=4\tau\,\mathscr B(F,F).}
 \tag{2}
```

Thus the two quadratures square to the same Hamiltonian and anticommute exactly when the trace vanishes. A parallel condition in dimensionally reduced $`(0,2)`$ theories is the familiar $`\sum\mathrm{Tr}\, E J=0`$, see [Franco et al., §7.3](https://arxiv.org/pdf/1506.03818#page=56). The derivation here fixes the normalization and the permitted coupling in the BFSS basis.

To prove (2), the undeformed square is zero by the physical supersymmetry algebra. The perturbation is invisible to the kinetic anticommutator. Indeed $`h_I^T\gamma_i\lambda=0`$ kills the momentum term. Holomorphicity and $`\gamma_{u_a}\lambda=0`$ kill the differentiated term including its fermions. In the spinor coefficient of the undeformed commutator term, the part pairing with $`h`$ is precisely $`\sum_I h_I W_I`$. This follows by expanding the two planes of a pair and using $`\gamma_{q_a}\lambda=i\gamma_{p_a}\lambda`$. Pairs within one plane contribute along $`\lambda`$, while pairs with the distinguished direction contribute one-flip spinors. Both are orthogonal to $`h`$ in the bilinear pairing. The CAR with (1) of [poisson.md](poisson.md#1-the-frame-and-its-six-spinors) give
$`4\tau(2\mathscr B(W,F-W)+\mathscr B(F-W,F-W))`$.
Finally $`\mathscr B(W,W)=0`$ by trace cyclicity and Jacobi.

When the criterion holds, use the average of the squares of the two quadratures. The bosonic potential becomes

```math
V(F)=V_0+2\sum_I\big(\|F_I\|_F^2-\|W_I\|_F^2\big).
 \tag{3}
```

Indeed the average gives one quarter of the squared Hermitian norm of the complex spinor coefficient, and $`h`$ has Hermitian Gram matrix $`8I`$. The other Clifford weights are Hermitian orthogonal to these six as well. The derivative of the interaction in (1) determines the spin coupling. There is no free contact choice once $`F`$ is fixed.

## 2. The obstruction appears at second order

Use the special path $`F=W+g H_{\rm sym}(Z)`$, where $`H`$ satisfies the Poisson equations and the substitution is symmetric. This gives exactly the two separate charges constructed in [the one-spinor calculation](README.md#4-a-second-derivation-from-the-matrix-square). Their first-order Hamiltonians agree. This holds for every real unit combination, so $`\mathscr B(W,H_{\rm sym})=0`$. At second order equality would require the stronger identity $`\mathscr B(H_{\rm sym},H_{\rm sym})=0`$. The commuting Pfaffian identity need not survive this substitution.

For a counterexample take

```math
b=\begin{pmatrix}
 0&1&-4&3\\ -1&0&2&-1\\4&-2&0&-2\\-3&1&2&0
 \end{pmatrix},\qquad H_{ab}=b_{ab}z_a z_b .
```

Use the frame and normalized real pair in [the ordering check](../checks/ordering.py), with cyclic planes $`(1,2),(3,4),(5,6),(7,8)`$ and $`n=-e_9`$, $`\tau=1`$. Take

```math
X_1=X_3=\sigma_x,\qquad X_5=X_7=\sigma_z
```

and all other coordinates zero. Only $`(H_{\rm sym})_{12}=I_2/2`$ and $`(H_{\rm sym})_{34}=-I_2`$ survive. Hence $`\mathscr B(H_{\rm sym},H_{\rm sym})=-2`$. The real and imaginary second-order squares differ by $`-8`$. Individually their values are 1 and 9. A scalar point or even an arbitrary commuting configuration misses the effect.

## 3. A known exact repair

[Shimada (14), (19)–(23), (26)](https://arxiv.org/pdf/0804.3236#page=6) gives a phase deformation. In our units take

```math
F_{ab}(g)=\frac{e^{ig b_{ab}/2}Z_aZ_b-e^{-ig b_{ab}/2}Z_b Z_a}{i}
 =\cos(g b_{ab}/2)W_{ab}+2\sin(g b_{ab}/2)(Z_a\circ Z_b).
 \tag{4}
```

This is their convention $`\pi\beta^{(ab)}=g b_{ab}/2`$. The weighted four-letter antisymmetrization with coefficient
$`\mathrm{sgn}(\sigma)\exp\big(ig\sum_{j \lt k} b_{\sigma(j)\sigma(k)}/2\big)`$
changes sign under one cyclic shift because $`b`$ has zero row sums. In the pairing of the first two and last two letters the cross phase is one, again by zero row sums. Grouping the words by these two pairs therefore gives $`\mathscr B(F,F)=0`$ under the trace. This proves the common square to **all** orders at every rank, also for the fermion terms by (2).

The quadratic correction in (4) is $`-g^2 b_{ab}^2W_{ab}/8`$. On the two-color control the interference with the flat charge gives the following coefficients of $`g^2`$ in the potential.

| real supercharge | square of first variation | interference with second-order term | total |
|---|---:|---:|---:|
| $`\epsilon`$ | 1 | −26 | −25 |
| $`\eta`$ | 9 | −34 | −25 |

These are coefficients at fixed matrices. Positivity of the full square is compatible with a negative second derivative of the potential. The correction vanishes on commuting matrices at this order. [the ordering check](../checks/ordering.py) also evaluates the full real phase commutator, checks the scalar potential formula at generic strengths and verifies the differentiated kinetic contractions by polarization of the quadratic polynomials. The [general construction](completion.md) does not assume this special phase symmetry.

[Back to the collection](../README.md)
