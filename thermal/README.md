# A nonreal ungauged BFSS Pfaffian from nine pulses

This note proposes a counterexample to the all-histories reality statement immediately after [Batra, Lin and Tang, arXiv:2606.18396v2, (2.32)](https://arxiv.org/pdf/2606.18396v2#page=8) in the continuum, with thermal fermions. Their [time reflection in (2.16) and conjugation in (2.18)](https://arxiv.org/pdf/2606.18396v2#page=6) send $`(A_0,X(t))`$ to $`(-A_0,X(-t))`$. At zero gauge field one still has to reverse the history. The inference of a real Pfaffian from this symmetry works on static backgrounds. This note concerns smooth **time-dependent** backgrounds. It does not dispute their calculation on the reduced static ensemble or infer the thermodynamic severity of phase fluctuations.

The mathematical input is two reductions of the same Gaussian dyadic tensor contraction to a finite field. They disagree in a calculation that can be done by hand. The [independent matrix check](../checks/pfaffian.py) is small. [A second calculation](one-harmonic.md) uses only the constant and first Fourier modes.

## 1. Operator and fields

Take the three traceless colors at $`N=2`$. A decoupled trace color would cancel out. Use $`T_a=\sigma_a/\sqrt2`$ with Pauli matrices in cyclic order and $`[T_a,T_b]=i\sqrt2\,\epsilon_{abc}T_c`$. Use real symmetric Euclidean Clifford generators $`\gamma_1,\ldots,\gamma_9`$ in dimension 16, with $`\gamma_1\cdots\gamma_9=-I`$. The opposite convention exchanges the two residues below and has the same nonreality conclusion.

Use the ungauged operator of [equations (2.1), (2.10)–(2.12)](https://arxiv.org/pdf/2606.18396v2#page=5) with antiperiodic fermions on a circle of circumference $`\beta`$,

```math
M=\partial_t-\sum_j\mathrm{ad}\,(X_j(t))\otimes\gamma_j
    =\partial_t+V(t).
```

Choose nine disjoint open intervals contained in $`(0,\beta)`$, in temporal order $`9,8,\ldots,1`$. Take nonnegative smooth bumps $`b_j`$ compactly supported inside their respective intervals with integrals $`\log 2`$ (natural logarithm). Set

```math
c_j=1+((j-1)\bmod 3),\qquad X_j(t)=b_j(t)\,\sigma_{c_j}/2.
```

This is a smooth periodic Hermitian background. Every scalar commutator at a common time vanishes. Put $`(J_a)_{bc}=\epsilon_{abc}`$ and $`A_j=J_{c_j}\otimes\gamma_j`$. On the $`j`$th interval $`V=i b_j A_j`$ because the matrix of $`\mathrm{ad}\,(\sigma_a/2)`$ in this basis has entries $`i\epsilon_{acb}`$. Any overall positive rescaling of the Yukawa term is compensated by the pulse integrals.

Let $`U'=-V U`$, $`U(0)=I`$. The normalized square of the thermal Pfaffian is

```math
D=\frac{\det M}{\det\partial_t}
 =\det\!\left(\frac{I+U(\beta)}2\right),\qquad
 U(\beta)=M_1\cdots M_9,\qquad
 M_j=I-\tfrac14 A_j^2-\tfrac{3i}4 A_j . \tag{1}
```

Indeed later times multiply on the left. Since $`A_j^3=-A_j`$, use $`\cosh(\log 2)=5/4,\sinh(\log 2)=3/4`$. The determinant identity is justified in §3 below. In particular no square-root convention can make the Pfaffian real if $`D`$ is nonreal.

## 2. A certificate modulo five

A signed-permutation Clifford realization is displayed in [the integer checker](../checks/_clifford.py). Thus $`D\in\mathbb Z[i,1/2]`$. If it were real, both maps to $`\mathbb F_5`$ sending $`i`$ to $`2`$ and to $`-2`$ would agree. The matrices at the two images are exceptionally simple,

```math
M_j\longmapsto E_{c_jc_j}\otimes I+sJ_{c_j}\otimes\gamma_j,\qquad
 s=+1\ (i\mapsto2),\quad s=-1\ (i\mapsto-2).
```

This uses $`5/4=0`$ and $`-3(2)/4=1`$ modulo five. A factor fixes color $`c_j`$ and swaps the other two, applying the indicated signed gamma.

Write $`P=\gamma_1\gamma_3\gamma_5\gamma_7\gamma_9`$, $`Q=\gamma_2\gamma_4\gamma_6\gamma_8`$. Follow each of the three input colors from the rightmost factor to the leftmost. The result in color blocks is

```math
U_s=\begin{pmatrix}
 0&0&Q\\
 0&-sI&0\\
 -sP&0&0
 \end{pmatrix}.
```

For example input color two changes on all nine pulses and the nine gammas multiply to $`-I`$. Color one picks up the odd letters with a minus sign and color three picks up the even letters with a plus sign. Reordering $`PQ`$ takes ten transpositions, so $`PQ=-I`$.

For $`s=+1`$, $`I+U_s`$ kills the middle color and $`D\mapsto0`$. For $`s=-1`$ the middle block of $`I+U_s`$ is $`2I`$, and eliminating the upper left block on the remaining two colors gives $`I-PQ=2I`$. Thus $`D\mapsto 2^{32-48}=1`$ in $`\mathbb F_5`$. The disparity proves nonreality exactly. The argument needs no numerical analytic continuation. With the stated signs the determinant is about $`1.0830\cdot 10^8-1.2421\cdot10^7 i`$. Changing all signs of $`X`$ conjugates it.

Since the imaginary part is real analytic in a common real pulse multiplier and is nonzero at multiplier one, it is also nonzero for all sufficiently small nonzero multipliers. For constant fields at zero gauge field the matrix $`V`$ is Hermitian and $`e^{-\beta V}`$ is positive. The antiperiodic determinant ratio is strictly positive along the entire path from zero to that constant field. Its continuously normalized Pfaffian is positive in this convention.

## 3. Continuum and regulator check

Here is a derivation with symmetric Matsubara truncation so that the answer can be checked against the Fourier operator directly. Write $`D_0=\partial_t`$ with antiperiodic boundary conditions and $`K=D_0^{-1}V`$. Its Hilbert–Schmidt norm is finite since $`V`$ is bounded and $`\sum_{r\in\mathbb Z+1/2}|r|^{-2} \lt \infty`$. For finite symmetric frequency projections $`P_m`$, $`K_m=P_m K P_m`$ has trace zero by pointwise tracelessness of $`V`$. The finite relative determinant is $`\det(I+zK_m)`$ for a coupling $`z`$. The left frequency reversal used to display an antisymmetric Grassmann matrix cancels between the numerator and free denominator.

For sufficiently small $`|z|`$, the trace logarithm starts with degree two, so the limit follows from Hilbert–Schmidt convergence, trace-norm convergence of products of two factors and the geometric bound on the remaining powers. Its logarithmic derivative is

```math
\mathrm{Tr}\,\big(((D_0+zV)^{-1}-D_0^{-1})V\big).
```

The convergence extends locally uniformly to the whole complex plane by the bound
$`|\det(I+zK_m)|\le\exp(|z|^2\|K\|_{\rm HS}^2/2)`$
and uniqueness of analytic continuation. The bound follows from $`|1+w|^2\le\exp(2\mathrm{Re}\,w+|w|^2)`$ on eigenvalues, trace zero and Schur triangularization.

For $`U_z'=-zVU_z`$ write $`W=U_z(\beta)`$ and $`F=(I+W)^{-1}W`$. The inverse Green kernel near zero is

```math
G_z(t,s)=U_z(t)\big(\mathbf 1_{s \lt t}I-F\big)U_z(s)^{-1}.
```

This follows by solving the inhomogeneous equation and imposing antiperiodicity. In $`G_z-G_0`$ the jumps cancel. The trace is the integral of the diagonal after multiplication by $`V`$. For instance use $`G_z-G_0=-zG_z V G_0`$, a product of Hilbert–Schmidt kernels, to justify the diagonal integral. The trace becomes

```math
\int_0^\beta \mathrm{tr}\,\big((I/2-F)U_z^{-1} V U_z\big)\,dt
 =\partial_z\log\det(I+W)
```

since $`\mathrm{tr}\,V=0`$ and $`\partial_z W=-W\int U_z^{-1}VU_z\,dt`$. Both relative determinants equal one at zero. This proves (1) first near zero and then everywhere by analyticity.

There is also a finite fermionic check. [Klich's product trace formula (27)](https://arxiv.org/pdf/1403.7824#page=9) gives exactly the determinant in (1) upon squaring the normalized Majorana trace. Thus the phase in this example has the same test in a direct Fock representation and in the limit of symmetric mode truncations.

## 4. Scope

This is a fixed-path example at vanishing temporal gauge field. It is compatible with conjugation under time reversal and with a real integrated partition function. The existence of this phase does not estimate how frequent or important it is at large rank or a particular temperature.

## 5. The same history at every $`N\ge2`$

Embed the two-by-two fields in the first two rows and columns, setting everything else to zero. After complexification the adjoint action on matrices splits into the previous triplet, trivial factors, and $`2(N-2)`$ copies of the defining doublet. The upper right blocks transform by left multiplication by $`\sigma_c/2`$. The dual action on the lower left blocks is equivalent because $`-\sigma_c^T`$ is conjugate to $`\sigma_c`$ by $`\sigma_2`$ for all three colors. Removing the total trace only removes one trivial copy.

Let $`D_2`$ be the determinant in §2 and $`D_f`$ the normalized determinant of one doublet. Then $`D_N=D_2 D_f^{2(N-2)}`$. In the doublet,

```math
U_f=\prod_{j=1}^9(aI+b B_j),\qquad
 B_j=\sigma_{c_j}\otimes\gamma_j,\quad
 a=\frac3{2\sqrt2},\qquad b=\frac1{2\sqrt2}.
```

All entries lie in $`\mathbb Z[1/2,\sqrt2,i]`$. Reduce into $`\overline{\mathbb F}_5`$ using the same choice of $`\sqrt2`$ for the two values of $`i`$. It suffices to prove $`D_f\ne0`$ at $`i=-2`$, since $`D_2`$ vanishes at the other value.

The involutions $`B_j`$ commute at different colors and anticommute at equal color for distinct $`j`$. Group the factors by color. In each triple let $`\Omega`$ be the product of its three $`B`$'s in their original order. The three $`\Omega`$'s are central in this algebra, square to $`-I`$ and have total product $`(\sigma_1\sigma_2\sigma_3)^3\otimes\gamma_1\cdots\gamma_9=iI`$. If $`T`$ denotes the product of the three corresponding factors in $`U_f`$, expanding with $`a^2-b^2=1`$ gives

```math
T+T^{-1}=2(a^3 I+b^3\Omega).
```

Work on common eigenspaces of the three $`\Omega`$'s. Their eigenvalues are $`\pm2`$ modulo five. Their product is $`-2`$, so an odd number are $`+2`$. For a $`T`$ eigenvalue $`\lambda`$ the sum $`\lambda+\lambda^{-1}=(27+\Omega)/(8\sqrt2)`$ vanishes at $`\Omega=-2`$, and its square is $`2`$ at $`\Omega=+2`$. Thus in the first case $`\lambda^2=-1`$ and in the second $`\lambda^4=-1`$. Since the three $`T`$'s commute, triangularize them together. Every eigenvalue of their product has fourth power $`-1`$ and cannot be $`-1`$. This proves the desired nonvanishing of $`D_f=\det((I+U_f)/2)`$.

Consequently the two reductions of $`D_N`$ are zero and nonzero, respectively. Any real element of $`\mathbb Z[1/2,\sqrt2,i]`$ would be fixed by $`i\mapsto-i`$ fixing $`\sqrt2`$. The nonreality persists for **every finite rank at least two**. This is an embedded history with a fixed two-dimensional active block. Independently, repeating the same active block $`r`$ times at size $`2r`$ gives $`D_2^{r^2}`$ by tensoring the commutator action with the identity on $`r`$-square matrices. The same two residues exclude reality in that example too. Neither statement estimates a statistical weight.

[Back to the collection](../README.md)
