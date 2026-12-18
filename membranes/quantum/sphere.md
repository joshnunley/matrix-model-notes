# Preparing a round membrane when the separate energies are large

**Proposed trial state.** A gauge-invariant scalar density and a fermion state varying with position give the upper bound below. The auxiliary spin term is used only to construct the state. The physical Hamiltonian is unchanged.

[General preparation](README.md) · [Paired estimate](paired.md) · [Sphere checks](../../checks/trial_sphere.py)

## 1. Statement and distinction from classical evolution

Use relative $`SU(N)`$ BFSS in [the stated conventions](README.md). Let $`X`$ denote the microscopic nine matrices and write $`H`$ for the unscaled Hamiltonian. Put $`j=(N-1)/2`$ and let $`A_i=J_i/j`$ for $`i=1,2,3`$, with $`J_i`$ the spin $`j`$ angular momenta. Put $`A_i=0`$ otherwise. This is the standard [matrix sphere of Kabat and Taylor](https://arxiv.org/abs/hep-th/9711078). Take

```math
\frac{N^4\log(2+N)}{\Lambda^6}\longrightarrow0 .
\tag{1}
```

There are normalized pure singlets whose sharp records at positions $`X/\Lambda`$ converge in probability to the uniform trace probability and outward unit multiplicity of the unit round sphere. Their second moments stay bounded in the rescaled coordinates. With $`V`$ the positive commutator potential,

```math
\langle H\rangle
 \le \Lambda^4 V(A)+ C\left(\Lambda+\frac{N^3\log(2+N)}{\Lambda^2}\right),
 \qquad N V(A)=\frac{N^2(j+1)}{2j^3}\longrightarrow 2 .
\tag{2}
```

Thus $`\limsup N\langle H\rangle/\Lambda^4\le2`$.

These estimates concern preparation at an instant. A round membrane at rest is not stationary under flat BFSS evolution. The magnitude and time of the subsequent collapse are separate questions. In particular this is not a claim of a bound state, a long-lived object, a finite physical mass at fixed $`p^+`$, or an improved upper theorem for arbitrary surfaces.

## 2. Three elementary spectra and a Gaussian

All color spaces below exclude the scalar. On the real space of traceless Hermitian matrices with the Frobenius inner product write

```math
D_i T=[A_i,T]/i,\qquad D T=(D_i T)_{i\le9},\qquad
 L=D^*D,\qquad B=\sqrt L .
```

The $`D_i`$ are skew. The decomposition of $`j\otimes j^*`$ into spins $`0,\ldots,2j`$ gives $`B`$ eigenvalues $`b_l=\sqrt{l(l+1)}/j`$ with multiplicity $`2l+1`$ for $`l=1,\ldots,N-1`$. All $`D_i`$ commute with $`B`$. Hence

```math
\mathrm{Tr}\,_{\rm col} B^{-1}\le C N^2,\qquad
 \mathrm{Tr}\,_{\rm col} B^{-2}\le C N^2\log(2+N).
\tag{3}
```

Here the trace is on a space of dimension $`N^2-1`$. Ordinary $`N`$ by $`N`$ traces on the measured matrices are written without a subscript.

Write $`W(X)`$ for the real skew one-particle matrix with entries $`\sum_{i=1}^3 f_{abc} X_i^a\gamma^i_{uv}`$ in rows $`(b,u)`$ and columns $`(c,v)`$. Thus $`(i/2)\theta^T W(X)\theta`$ is the part of the physical Yukawa interaction from directions one through three. On the complexified spin-$`l`$ color subspace, up to sign $`iW(A)`$ is a sum of eight Pauli couplings $`\sigma\cdot\mathbf L_l/j`$ (allowing an overall reversal on each copy). Addition of angular momenta $`l`$ and $`1/2`$ gives singular values $`l/j,(l+1)/j`$ with multiplicities $`8(2l+2),8(2l)`$. In particular

```math
0\le 4\mathrm{Tr}\,_{\rm col}B-\tfrac14\mathrm{Tr}\,_{\rm col,16}|W(A)|
 =\frac4j\sum_{l=1}^{N-1}\sqrt{l(l+1)}
    \big(2l+1-2\sqrt{l(l+1)}\big)\le C .
\tag{4}
```

The last parenthesis is $`(2l+1+2\sqrt{l(l+1)})^{-1}`$. The inverse first and second moments of $`|W(A)|`$ obey (3) up to constants.

Choose independent centered real Gaussians $`Z_i`$ with covariance $`(2\Lambda B)^{-1}`$ in each color list. Let $`\rho`$ be the normalized probability density of $`X=U(\Lambda A+Z)U^*`$ with Haar $`U`$. The scalar wave amplitude is $`\sqrt\rho`$. For invariant quantities one may take $`U=I`$. Each $`Z_i`$ has $`\mathbb E Z_i^2=cI`$ by the irreducible spin-$`j`$ rotations, $`c\le CN/\Lambda`$ by (3). It follows that

```math
\mathbb E\mathrm{Tr}\, Z_i^4\le C N^3/\Lambda^2,\qquad
 \mathbb E\|Z_i\|_{\rm op}^2\le C N\log(2+N)/\Lambda .
\tag{5}
```

For detail, write $`Z_i=\sum g_k H_k`$ for standard independent normal coefficients, so $`\sum H_k^2=cI`$. Gaussian integration by parts bounds the $`2p`$ trace moment by $`(2p-1)c`$ times the preceding even moment. In a basis diagonalizing $`Z_i`$, the term $`\mathrm{Tr}\,H_k Z_i^b H_k Z_i^{2p-2-b}`$ is bounded above by $`\mathrm{Tr}\,H_k^2 |Z_i|^{2p-2}`$ by weighted AM–GM on absolute eigenvalues and symmetry of the squared entries. Use $`p=2`$ and $`p=\lceil\log(2+N)\rceil`$ respectively.

## 3. Removing the gauge kinetic energy at the measured tuple

Write $`B`$ also for its diagonal action on the nine position lists. The logarithmic derivative $`\nabla\log\sqrt\rho`$ is the conditional mean given $`X`$ of the rotated Gaussian logarithmic derivative $`-\Lambda BZ`$. Since $`\rho`$ is invariant, this mean is orthogonal to **every** tangent to the orbit at the observed $`X`$. Thus one may subtract any random vector tangent there from the Gaussian derivative before bounding the kinetic energy by conditional Jensen. This operation need not be tangent at the mean.

Explicitly take $`g=L^{-1}D^*BZ`$ at $`U=I`$ and rotate the corresponding vector for other $`U`$. Use the tangent $`D_X g=([X_i,g]/i)_i`$. Writing $`\Pi=D L^{-1}D^*`$ for the orthogonal projection at the mean gives

```math
\begin{split}
 \tfrac12\int|\nabla\sqrt\rho|^2
 &\le \tfrac12\mathbb E\|\Lambda B Z-D_X g\|_F^2\\
 &=\tfrac{\Lambda^2}{2}\mathbb E\|(1-\Pi) B Z\|_F^2
       +\tfrac12\mathbb E\sum_i\|[Z_i,g]\|_F^2
 \le 2\Lambda\mathrm{Tr}\,_{\rm col} B+C N^3/\Lambda^2 .
 \end{split}
\tag{6}
```

The mixed term vanishes by Gaussian parity. For the linear term, $`BZ`$ has covariance $`B/(2\Lambda)`$ and $`\mathrm{Tr}\,_{9,\rm col}\Pi B=\mathrm{Tr}\,_{\rm col} B`$ by commutation. Hence exactly eight of the nine equal trace terms remain. The covariance of $`g`$ is $`(2\Lambda B)^{-1}`$, since $`D^*BD=LB`$. The fourth-moment estimate (5) bounds the last term by trace Cauchy–Schwarz, without requiring independence of $`g`$ and $`Z_i`$.

In the potential, all odd Gaussian terms vanish and the term pairing $`F(A)`$ with $`[Z_i,Z_k]`$ averages to zero by independence. The remaining linearized square costs

```math
\tfrac{\Lambda^2}{2}\mathbb E\sum_{i \lt k}\|D_i Z_k-D_k Z_i\|_F^2
 = 2\Lambda\mathrm{Tr}\,_{\rm col} B
```

since each $`D_i`$ occurs eight times. The pure quartic costs $`O(N^3/\Lambda^2)`$ by (5). Together the two leading positive fluctuation energies equal $`4\Lambda\mathrm{Tr}\,_{\rm col}B`$ in this upper bound.

## 4. A genuine singlet with a varying spin state

Choose $`m^2=N\log(2+N)/\Lambda`$, $`J=I_{\rm col}\otimes\gamma^{789}`$, $`K(X)=W(X)+mJ`$. The constant $`J`$ is real skew, squares to $`-I`$ and anticommutes with $`W`$. In the actual fermionic Hilbert space take $`\chi(X)`$ to be the unit ground vector of

```math
\frac i2\theta^T K(X)\theta,\qquad
  K^*K=W^*W+m^2 I.
```

The auxiliary term is used to **choose a vector only**. It will not be put into the physical Hamiltonian. In the normalization $`\{\theta_a,\theta_b\}=\delta_{ab}`$ a skew block of strength $`\lambda>0`$ contributes $`\lambda(n-1/2)`$. Hence the ground line is simple and has energy $`-\mathrm{Tr}\,|K|/4`$. The gap is at least $`m`$ everywhere for fixed $`N,\Lambda`$. The vector can be chosen globally smooth, equivariant, with $`\langle\chi,d\chi\rangle=0`$. Here is the phase argument.

There is an antiunitary $`\mathcal C`$ on the irreducible complex Clifford module sending $`\theta`$ to $`(I\otimes\gamma^4)\theta`$. Indeed the conjugate representation and the one transformed by this real orthogonal matrix are equivalent by uniqueness of the even-generator complex Clifford representation. The conjugation of $`i`$ and the anticommutation of $`\gamma^4`$ with all the indicated terms imply that $`\mathcal C`$ fixes the auxiliary Hamiltonian. Its square is scalar by irreducibility and equals $`+1`$ on a simple eigenline. Take a real unit section of that line over the entire vector space of the first three matrices. It exists by contractibility, since the only local transition functions are signs. Equivalently lift along straight paths from zero with the real normalization. The scalar product with its derivative is both real and purely imaginary, hence zero. Color rotations commute with $`\mathcal C`$ since they are generated by real color bilinears with the spin index contracted. Covariance of $`K`$ and connectedness imply the section transforms equivariantly, as the possible extra sign is continuous and is $`+1`$ at identity. The usual color action lifts here because the 16 copies of the real color representation have trivial central lift around a loop. Equivalently use the connected simply connected $`SU(N)`$, where the same argument on the real eigenline forces its center to act trivially on the section.

The pure wavefunction is $`\Psi(X)=\sqrt{\rho(X)}\chi(X)`$. It satisfies Gauss' law by the preceding equivariance. Its kinetic energy is the sum of (6) and the expectation of $`\tfrac12\sum\|\partial\chi\|^2`$. At fixed rank the Gaussian tails, the gap and the bounds below give form-domain membership, also by smooth cutoff approximation.

**Cost of the spin derivative.** For a real skew variation $`dK`$ the ground vector satisfies

```math
\|d\chi\|^2\le C\mathrm{Tr}\,[(K^*K)^{-1} (dK)^*dK].
\tag{7}
```

To see the dependence on each singular value, diagonalize into positive two-dimensional blocks at the point. A differentiated quadratic Hamiltonian acting on the vacuum can only leave it unchanged or create a pair of distinct modes $`p,q`$. The vacuum derivative has no component on the vacuum by the phase choice. Its pair entry is the pair-creation coefficient divided, up to sign, by $`\lambda_p+\lambda_q`$, by differentiating the eigenvalue equation. The squared coefficient is bounded by a constant times the sum of the four squared real entries of the $`p,q`$ block of $`dK`$. Sum and use $`(\lambda_p+\lambda_q)^{-2}\le\lambda_q^{-2}`$. This proves (7) even at degeneracies of excited frequencies.

The sum of $`(\partial K)^*\partial K`$ over an orthonormal list of position variations is $`6N I`$ since $`\sum_a\|[T_a,M]\|_F^2=2N\|M\|_F^2`$ on traceless matrices, and only three spatial lists enter. For $`X=\Lambda A+Z`$ one has in quadratic form order

```math
\Lambda^2 W(A)^*W(A)+m^2 I
 \le 2(1+\|W(Z)\|^2/m^2)\, K(X)^* K(X).
```

The expectation of the scalar factor is bounded by (5) since $`\|W(Z)\|\le2\sum_{i=1}^3\|Z_i\|_{\rm op}`$. Comparing eigenvalues in increasing order and using (3) for the fermion frequencies gives

```math
\mathbb E\mathrm{Tr}\,|K|^{-1}\le C N^2/\Lambda,\qquad
 \mathbb E\mathrm{Tr}\,|K|^{-2}\le C N^2\log(2+N)/\Lambda^2 .
\tag{8}
```

Hence the extra kinetic cost is $`O(N^3\log(2+N)/\Lambda^2)`$. Using just the minimum gap in (7) would give an inadequate estimate.

**Physical Yukawa expectation.** The terms in spatial directions four through nine have zero mean, since the spin vector is independent of those centered independent Gaussians in the unrotated integral and the combined integrand is invariant. Differentiating the auxiliary ground energy in the coefficient of $`W`$ gives

```math
\left\langle\chi,\tfrac i2\theta^T W\theta\,\chi\right\rangle
 =-\tfrac14\mathrm{Tr}\,\left(W^*W\,|K|^{-1}\right)
 \le -\tfrac14\mathrm{Tr}\,|W|+\tfrac{m^2}4\mathrm{Tr}\,|K|^{-1}.
```

The trace norm is convex, so $`\mathbb E\mathrm{Tr}\,|W|\ge\Lambda\mathrm{Tr}\,|W(A)|`$. Equations (4) and (8) give exactly the upper bound (2) after addition of §3. This uses expectation inequalities in the given state. There is no truncation of the interaction or assumed one-loop exactness.

## 5. What the position measurement sees

For gauge-invariant readings the outcome is $`A+\xi`$ with $`\xi=Z/\Lambda`$ in rescaled coordinates. By (3), $`\mathbb E\|\xi\|_F^2\le CN^2/\Lambda^3=o(1)`$. This is the ordinary Frobenius norm. It controls the position moment and the scalar Fourier error by Duhamel. For $`Y_b=2\pi\sum_{i \lt j}\mathrm{Tr}F_{ij} W(b_{ij})`$ take $`F_{ij}=[Y_i,Y_j]/i`$ and use Fourier substitution $`W(e^{ik\cdot x})=e^{ik\cdot Y}`$. Then $`|\nabla Y_b|\le C_b\|F\|_F`$ for fixed finite Fourier tests. Indeed a derivative on the exponential costs at most $`|k|`$ in Frobenius norm per unit variation by Duhamel. For a derivative on $`F`$, cycle the trace to put the commutator on the exponential. Its Frobenius norm is bounded by $`C|k|\|F\|_F`$ by the same integral formula. On the line from $`A`$ to $`A+\xi`$,

```math
\|F\|_F\le C(N^{-1/2}+\|\xi\|_F+\|\xi\|_F^2)
```

by the fixed operator norms of $`A_i`$. The current error tends to zero in probability on each of the countably many fixed tests, although the rescaled **potential** noise need not vanish. For $`A`$ itself rotational covariance and the uniform discrete magnetic labels $`-j,-j+1,\ldots,j`$ give the round area probability and the outward unit current. Indeed $`F_{12}=A_3/j`$, cyclically, and $`N/j\to2`$. This proves the asserted convergence. A separate diffuse free-center packet can be included in $`U(N)`$ with position width $`o(\Lambda)`$ in trace position and negligible scaled kinetic cost.

The trial state realizes the **observed records** at low scaled energy, without localizing every commutator matrix to its smooth classical value. The two costs therefore need not have the same threshold. No dynamical stability claim for the ordered spin state follows.

[Classical records](../README.md) · [Back to the collection](../../README.md)
