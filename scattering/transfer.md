# Two changes of spectator in a binary channel

**Conditional calculation** · [Scattering notes](README.md) · [Numerical test](../checks/transfer.py)

The label of a particle is a positive integer giving its longitudinal momentum in units of a common quantum. At fixed total $`N`$ consider distinct unordered pairs

```math
 C=(a,b),\qquad D=(c,d),\qquad 0 \lt a \lt c\le d \lt b,\quad a+b=c+d=N .
```

No single permutation maps one pair to the other. A candidate low-energy mechanism is a third cluster carrying momentum between the two participants. The two choices of outgoing spectator turn out to matter even at the lowest order.

[Herderschee and Maldacena](https://arxiv.org/abs/2312.12592) studied a three-graviton amplitude with nonzero longitudinal momenta via compactification and an index calculation. [Qi](https://arxiv.org/abs/2612.15944) discusses breakup and constituent exchange for low ranks. The calculation here asks what the spectator prescription implies for different positive partitions. It uses an established gravitational amplitude as a check. No claim of novelty is intended.

## 1. Inputs and target

Use relative Jacobi momenta $`p=P n`$, $`p'=P n'`$ with $`n,n'\in S^8`$, and let $`t=n\cdot n'`$. The physical transverse momenta in the center frame are $`\pm\sqrt{ab/N}\,p`$ and $`\pm\sqrt{cd/N}\,p'`$. Write $`\sigma_{ij}=1+\delta_{ij}`$ for the exchange factors when the full angular cover is used even for equal pairs. Define

```math
 \begin{aligned}
 D_1&=bd+ac+2\sqrt{abcd}\,t, & k&=b-c=d-a,\\
 D_2&=bc+ad-2\sqrt{abcd}\,t, & l&=b-d=c-a.
 \end{aligned}
```

The denominators are positive for these distinct splits and $`D_1+D_2=N^2`$. The proposed scalar factor before spin transport is

```math
 \mathcal A_{DC}=
 \frac{2\pi^4(abcd)^{7/4}P^2}{N^{3/2}\sqrt{\sigma_{ab}\sigma_{cd}}}
 \left(\frac{\overline h_{ak}\,h_{ck}}{D_1}+
       \frac{\overline h_{al}\,h_{dl}}{D_2}\right).
 \tag{1}
```

Here $`h_{ij}=h_{ji}`$ are complex dimensionless joining amplitudes. In the packet convention, the momentum measure is $`d^9 p/(2\pi)^9`$ and the kernel of the leading $`-{\rm i}(S-I)`$ form includes $`2\pi\delta((|p'|^2-|p|^2)/2)`$. Scaling both normalized packets to momenta of order $`L^{-1}`$ gives $`L^{-9}`$ from the measures and normalizations. The energy delta and the factor $`P^2`$ cancel each other's additional scaling.

**Unproved dynamical inputs.** The reduction assumes a two-particle scattering description with spin transport, a normalized threshold state for each cluster, factorization into the spectator terms below on high angular tests, and no other contribution of this order. The same-channel kernel for the angular limit and the absolute normalization at rank two are further inputs. Establishing these would require uniform control of the wave comparisons, the threshold tails and partial collisions. A finite-dimensional tensor check cannot supply them.

## 2. The pole calculation

Set $`g(i,r)=2\pi^2(i+r)^{1/4}(ir)^{3/4} h_{ir}`$. For incoming spectator $`i=a`$ and outgoing spectator $`j=c`$ or $`d`$, the third rank is $`r=N-i-j`$. An incoming spectator of size $`b`$ cannot coexist with either outgoing spectator. The signed cosine of the Jacobi change and its sine are

```math
 \gamma=\pm\sqrt{\frac{ij}{(i+r)(j+r)}},\qquad s_0=\sqrt{1-\gamma^2}.
```

Use the minus sign at $`j=c`$ and the plus sign at $`j=d`$ to keep the first outgoing particle on the positive Jacobi axis. Put $`q=1+\gamma^2-2\gamma t`$. The labeled spectator prescription after spin transport is

```math
 \overline{g(i,r)} g(j,r)\ \frac{\gamma^2 P^2}{2 s_0^3 q}.              \tag{2}
```

For $`j=c`$ one has $`\gamma^2=ac/(bd)`$, $`s_0^2=Nk/(bd)`$ and $`q=D_1/(bd)`$. The product of couplings is $`4\pi^4(bd)^{1/4}(ac)^{3/4} k^{3/2}\overline h_{ak}h_{ck}`$. Substitution gives the first term in (1) before exchange normalization. Interchanging $`c,d`$ and reversing the exit axis gives the second. Divide the sum by $`\sqrt{\sigma_{ab}\sigma_{cd}}`$. When $`c=d`$, the two choices describe the same outgoing pair on opposite angular covers. On the exchange-constrained space their sum divided by $`\sqrt2`$ gives a single term with coefficient $`\sqrt2`$.

## 3. What the spin check tests

On the relative 256-dimensional spin space let $`\mathcal U(n',n)`$ be the lift of the product of the two reflections. On traceless symmetric rank-two polarizations it acts by conjugation with $`(I-2n'n'^t)(I-2nn^t)`$. The center spin is unchanged. Let $`\mathcal R`$ mix the two lists of Majoranas by the same orthogonal change as the two Jacobi axes. Define

```math
 U(v)=vv^t-(v\cdot v) I/9,\qquad
 k_i=(\gamma p-p')/s_0,\qquad k_j=(p-\gamma p')/s_0 .
```

A stronger starting prescription replaces the scalar fraction in (2), including its spin transport, by

```math
 \frac{2}{s_0^9}\frac{M(n',n)}{k_j^2},\qquad
 e'^\dagger M e=
 \langle\mathcal R(U(k_j)\otimes e'),\,U(k_i)\otimes e\rangle .
```

Here $`k_j^2=P^2 q/s_0^2`$. The proposed numerator identity, modulo terms invisible to ordinary angular projections of degree at least four on both legs, is

```math
 M=\tfrac14 P^4 s_0^4\gamma^2\,\mathcal U+q\,\mathcal P .
```

The [algebraic argument](pole.md) gives degree at most three in each argument for $`\mathcal P`$. After division by $`k_j^2`$ this part disappears on those projections. The first gives (2). The [test](../checks/transfer.py) constructs the $`256^2`$ spin components and evaluates the numerator on the complex zero of $`q`$ and on a real two-angle grid. At complex arguments it continues the polynomial with fixed bra coefficients. It does not analytically continue the physical scattering operator. Agreement on sampled planes and spin columns checks only selected components of the algebraic argument.

There is also a conditional way to recover the low angular degrees. Suppose that in a transported spin frame both the exact operator and the proposal are scalar on spin and diagonal in spherical harmonics. Conversion to ordinary spin components has degree at most four in each direction. Thus high tests determine all transported degrees $`j\ge8`$. For lower $`j`$ test ordinary degree $`j+4`$ in both slots of the symmetric tensor representation. Only transported degrees $`j`$ through $`j+8`$ enter. The highest bidegree of the transported zonal kernel of degree $`j`$, applied to a traceless symmetric $`T`$ and reduced modulo $`n^2,n'^2`$, is a nonzero multiple of

```math
 (n'\cdot n)^{j+2}(n^t T n)\,n'n'^t .
```

It survives both harmonic projections since it is nonzero on a pair of complex null vectors for suitable $`T`$. Descending in $`j`$ isolates each missing scalar coefficient, using only the allowed even degrees on an equal-particle cover. This argument requires the full high-test identity and intertwining hypotheses. The finite grid is a diagnostic.

## 4. Phase and absolute normalization

A separate conditional argument uses the following boundary recursions for $`a \lt b`$ and the distinct channels above.

```math
 \begin{aligned}
 |h_{aa}|^2&=|h_{11}|^2,\\
 |h_{ab}|^2&=\frac{2ab}{N^2}|h_{11}|^2+
              \frac{a^2+b^2}{N^2}|h_{a,b-a}|^2,\\
 \overline h_{ab}h_{cd}
 &=\frac{bd+ac}{N^2}\overline h_{ak}h_{ck}
   +\frac{bc+ad}{N^2}\overline h_{al}h_{dl}.
 \end{aligned}
```

These equations are inputs here. All right-hand products use smaller total ranks in the induction above rank two. Suppose their phases have been chosen to make all lower $`h`$ equal to $`H=|h_{11}|`$. The diagonal and off-diagonal weights separately sum to one. The resulting Gram matrix at total $`N`$ has every entry $`H^2`$. Thus the amplitudes coincide and one choice of phase for the state of rank $`N`$ completes the induction. Absolute calibration still requires a value of $`H`$.

## 5. Gravity normalization

With $`H=1`$, (1) simplifies to

```math
 \mathcal A_{DC}=\frac{2\pi^4\sqrt N(abcd)^{7/4}P^2}
                        {\sqrt{\sigma_{ab}\sigma_{cd}}\,D_1D_2}.
```

For comparison take the stripped gravitational tree $`\kappa^2 s^4/(stu)`$ in the transported frame with $`\kappa^2=16\pi^5`$, $`s=NP^2`$, $`t=-D_2P^2/N`$, $`u=-D_1P^2/N`$ (here $`t`$ is a Mandelstam invariant). Multiply by the unit longitudinal circle and state factor $`1/(2\pi\sqrt{(2a)(2b)(2c)(2d)})`$, the change of normalized relative momenta $`(ab/N)^{9/4}(cd/N)^{9/4}`$ and the exchange factor. This gives exactly the displayed expression.

The numerical test compares the labeled sum with a recursive vacuum Einstein calculation in harmonic gauge and a four-field-strength contraction. It uses noncollinear momenta, polarization shifts and transverse boosts. This checks relative tensor structure and conventions at tree level. The rank dependence of the assumed couplings is already in the calculation.

[Continue to the angular limit](sphere.md)
