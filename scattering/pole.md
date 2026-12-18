# The spin tensor at the spectator pole

**Algebraic proof draft** · [Transfer formula](transfer.md) · [Numerical test](../checks/transfer.py)

This argument starts with a concrete numerator on a tensor product of two spin spaces. Its purpose is to explain the residue and the low angular degree of the remainder. The assumption that this numerator occurs in a physical scattering amplitude is separate.

## 1. Statement and conventions

Write $`\Gamma(v)`$ for a real symmetric Clifford pencil in nine dimensions. Let $`\theta`$ denote sixteen Majoranas on the 256-dimensional one-particle space with $`\{\theta_\alpha,\theta_\beta\}=\delta_{\alpha\beta}`$. Under $`\mathrm{Spin}(9)`$ this space splits as the even symmetric traceless tensor and three-form, and the odd gamma-traceless vector-spinor, of dimensions $`44,84,128`$. See [Fröhlich et al., p. 7](https://arxiv.org/pdf/hep-th/9904182#page=7).

Use two lists $`\theta,\eta`$ on the graded tensor product. Rotate their labels by the same change used for the normal and spectator momenta,

```math
 \begin{pmatrix} k_j\\ p' \end{pmatrix}
 =\begin{pmatrix}\gamma&s_0\\-s_0&\gamma\end{pmatrix}
 \begin{pmatrix} k_i\\ p \end{pmatrix},\qquad
 s_0=\sqrt{1-\gamma^2},\qquad 0 \lt |\gamma| \lt 1 .
```

Here $`p=P n`$, $`p'=P n'`$ with $`P>0`$ and unit $`n,n'`$. Write $`\mathcal R`$ for the continuous lift taking exit states to the entrance frame, starting with the identity at zero angle. It mixes the two lists by a real rotation on each pair of matching creation operators. We have

```math
 k_i=(\gamma p-p')/s_0,\qquad
 k_j=(p-\gamma p')/s_0,\qquad k_i^2=k_j^2=P^2 q/s_0^2,\qquad
 q=1+\gamma^2-2\gamma n\cdot n' .
```

Put $`U(v)=vv^t-(v\cdot v)I/9`$ in the 44 with its Frobenius inner product. Define $`M`$ by

```math
 e'^\dagger M e=
   \left\langle \mathcal R(U(k_j)\otimes e'),U(k_i)\otimes e\right\rangle .
```

The identity to prove on the two unit spheres is

```math
 M=\frac{P^4s_0^4\gamma^2}{4}\,\mathcal U(n',n)+q\,\mathcal P(n',n),
 \qquad \deg_n\mathcal P,\ \deg_{n'}\mathcal P\le3 .
```

The spin action $`\mathcal U`$ is that of the product of reflections with vector matrix $`(I-2n'n'^t)(I-2nn^t)`$ and spinor matrix $`\Gamma(n')\Gamma(n)`$. The signs are fixed by $`\mathcal U(n,n)=I`$. Complexify only the tensor polynomials, keeping the coefficients of the bra fixed. In particular the exit $`U(k_j)`$ in the bra continues **bilinearly** in $`k_j`$.

## 2. The intertwiner at $`q=0`$

For complex $`v`$ with $`v^2=0`$, the normal charges $`(\Gamma(v)\theta)_\alpha`$ annihilate $`U(v)`$. Indeed the map from symmetric cubics to the spinor tensored with the odd space given by this contraction is equivariant. Under rotation in a coordinate plane the maximum weight of the target is at most $`1/2+(1+1/2)=2`$. The cube of a highest-weight null vector has weight three and must map to zero. Rotating the plane and scaling covers all null vectors, since the real and imaginary parts of a nonzero null vector are orthogonal of equal length. The row statement follows by adjunction at the conjugate vector.

The total charges $`\Gamma(k_i)\theta+\Gamma(p)\eta`$ are unchanged by rotating both lists and both momenta. On $`q=0`$ the normal parts kill the two end factors. Those factors are even, so moving the other charges past them introduces no sign. Thus

```math
 M(\Gamma(p)\eta)_\alpha=(\Gamma(p')\eta)_\alpha M.
```

The same relation holds for $`\mathcal U`$ by spin covariance. Since $`p^2=p'^2=P^2\ne0`$, the relative charges generate the full irreducible complex Clifford module. It follows that $`M`$ is a scalar multiple of $`\mathcal U`$ there.

## 3. Fix the scalar

The Gram matrix of $`n,n'`$ on $`q=0`$ has off-diagonal entry $`(1+\gamma^2)/(2\gamma)`$ and nonzero determinant. Such ordered pairs form a single orbit under the complex special orthogonal group, by completing orthonormal frames in the complement. Thus the scalar is constant. Take

```math
 n=e_0,\quad
 n'=\frac{1+\gamma^2}{2\gamma}e_0+
         i\frac{1-\gamma^2}{2\gamma}e_1,\quad
 k_i=-\frac{P s_0}{2\gamma}(e_0+i e_1),\quad
 k_j=\frac{P s_0}{2}(e_0-i e_1).
```

Choose the same unit external state $`(e_0+i e_1)^{\otimes 2}/2`$ at each end. Both input lists are in the same extremal weight line, as are the kets dual to the two exit rows. To see the action on this line, pair the sixteen Majoranas using the complex structure $`\Gamma(e_0)\Gamma(e_1)`$. The eight occupation numbers have plane weights $`\pm1/4`$ each. The unique weight-two state is a vacuum or a full state, according to the pairing convention. Two simultaneous vacua are invariant under the real list rotation, as are two full states since each two-mode determinant is one. The lift has no additional phase because the infinitesimal list rotation is a sum of number-preserving, off-diagonal creation and annihilation products.

The entry of $`M`$ is therefore $`(k_i\cdot k_j)^2=P^4s_0^4/(4\gamma^2)`$. The product of reflections has eigenvalue $`\gamma^{-2}`$ on $`e_0+i e_1`$, so the corresponding entry of $`\mathcal U`$ is $`\gamma^{-4}`$. Their ratio gives the stated scalar for both signs of $`\gamma`$.

## 4. Degree of the quotient

On the product of the unit quadrics the zero set of $`q`$ is smooth. The gradients of the three equations are independent because the two-column Gram matrix is nonsingular. Hence the ideal cut out by the three equations is radical. Vanishing there gives divisibility by $`q`$ in the two-sphere coordinate ring.

The entries of $`M`$ have degree at most four in each direction. The same bound holds for $`\mathcal U`$. On the 44 each reflection occurs twice. On the 84 the exterior cube of a reflection has degree at most two in its axis because terms with two copies of the same rank-one update vanish. On the 128 one vector and one spinor matrix suffice, with degree at most three per axis.

Filter the coordinate ring by degree in $`n`$ alone. Its associated graded ring replaces $`n^2=1`$ by $`n^2=0`$, retaining $`n'^2=1`$. It is a domain since these are irreducible quadrics in separate variables over $`\mathbb C`$. The leading linear part of $`q`$ is nonzero, so multiplication by $`q`$ raises that degree by exactly one. The same argument works for $`n'`$. The quotient thus has degree at most three in each argument.

After division by $`k_j^2`$ the quotient has zero projection on ordinary spherical harmonics of degrees at least four. [The transfer calculation](transfer.md) explains the additional hypotheses needed for the remaining degrees and the physical interpretation.
