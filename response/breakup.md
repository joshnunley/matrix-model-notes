# A polarization law for tidal breakup

**Proposed conditional law.** In a two-cluster channel with nonzero response, a trace-free gravitational tide gives a universal angular and spin pattern to first order in the field. Consider a circularly polarized incident graviton and a matched circular tide. At fixed energy and direction the fraction of outgoing gravitino pairs is

```math
\boxed{\displaystyle
 \Pr(\psi\psi\mid a,b,E,n)=
 \tfrac12\left[1-\big(1-4ab\,t_n/(a+b)^2\big)^4\right],\qquad
 t_n=n_1^2+n_2^2 .}
 \tag{1}
```

Here $`a,b`$ are the two ranks and the incoming circular polarization is in the 12-plane. The directions $`n`$ of the outgoing relative momentum, **summed over spins**, are uniform. At equal ranks the angle-integrated species fractions are

```math
\boxed{\displaystyle
  gg : CC : \psi\psi = 221 : 21 : 88,\qquad
 \Pr(\text{both in the initial circular polarization})=7/15 .}
 \tag{2}
```

They are fractions of the 330 parts of the specified two-body response. The symbols $`g,C,\psi`$ denote graviton, three-form and gravitino. Mixed species have zero weight here. There is no claim that an absolute breakup rate is fixed by these fractions. The field and spin matching is specified below. A real pulse can approximate it in linear response.

This is a candidate finite-rank Ward identity with a scattering interpretation. It uses an actual external vacuum metric and an outgoing channel. It applies on arbitrary positive-energy bands with nonzero weight, without assumptions on the low-energy form factor. The [proof of the charge-intertwining step and the exchange convention](channels.md) takes the isometric separated-block wave operators of [Qi, Theorem 3.1](https://arxiv.org/pdf/2611.31649#page=7) as input. The spin rotation itself is familiar from the scattering literature, e.g. [Sanjurjo and Zikopoulos §III](https://arxiv.org/pdf/2611.17325#page=7) and [Bajaj and Lin §3](https://arxiv.org/pdf/2611.14512#page=13). [Qi's later work §§3–4](https://arxiv.org/pdf/2612.15944#page=6) treats rank-two breakup by impulses and finite slow tides, and spin selection in a different scattering problem. The result here concerns the response tensor on the outgoing channel, with polarization-resolved ratios at each frequency in the weak-field limit.

## 1. From the interacting band to a measured angle

Use the matrix sources in [tidal (1)](README.md#1-sources-and-statement). Select the channel of two specified internal supersymmetric rotational singlets, one on each block, in the center-of-mass frame. Work on the full Jacobi cover, counting identical outcomes only once by the channel normalization. Write $`p=\sqrt{2E}n`$, $`|n|=1`$, and use $`dE\,d\sigma(n)`$ with $`d\sigma`$ uniform probability measure. The transformation from Lebesgue momentum measure includes the square root of its radial density. Keep the trace spin of the whole system separate for now.

On that channel the normalized relative supercharges are $`\gamma(n)c`$ with $`c=\sqrt2\,\vartheta`$. There is a spin transport $`U(n)`$ acting on the relative 256 such that

```math
U(n)c_\alpha U(n)^{-1}=(\gamma(n)c)_\alpha .
```

Indeed $`\gamma(n)`$ is a spin lift, up to choice of the overall sign of the nine-dimensional volume element, of the rotation

```math
R_n=2nn^T-I .
```

Take the sign giving the stated conjugation on the Clifford generators. In odd dimension the lift can be written as the product of eight orthogonal gamma matrices on the perpendicular space. On the even 128 it acts simply as $`R_n`$ on all tensor slots of $`V_2`$ and $`\Lambda^3`$. It is equivariant under simultaneous rotations of $`n`$ and spin. Its values at $`n`$ and $`-n`$ differ by relative spin parity.

After undoing $`U(n)`$, the transported charges act on a fixed Clifford factor and the residual rotations on scalar functions of $`n`$. The intertwiner of [tidal (6)](README.md#3-two-contractions-of-the-same-variation) must now put $`V_k`$, $`k=l-2`$, into the angular space. There is exactly one copy there at each energy, by harmonic expansion on $`S^8`$. The isometric map is

```math
T\ \longmapsto\ T(n)/\sqrt{b_k},\qquad
 b_k=k!/(9\cdot11\cdots(2k+7)),\quad b_0=1.
```

For identical BPS daughters in the same internal state, after undoing the spin transport the angular function must be even by [exchange](channels.md#2-exchange-for-two-identical-blocks). Thus odd $`k`$ is absent there. In particular a centered cubic single-trace probe cannot produce this equal-rank pair.

Hence for a scalar radial amplitude $`f_{ab,l}(E)`$ the outgoing relative spin wave takes the form

```math
\boxed{\displaystyle
 \frac{f_{ab,l}(E)}{2l(l-1)\sqrt{b_k}}\ U(n)
 \left[\big(\partial_i\partial_j h+iE(\partial_i A_j+\partial_j A_i)\big)(n)
           \ \oplus\ \sqrt2 E B(n)\right] .}
 \tag{3}
```

The common phase convention on the three-form in [tidal](README.md) is understood. The squared modulus $`|f_{ab,l}|^2dE`$ is precisely the contribution of this channel to $`d\mu_l`$ for a unit mass polarization. Existence as a measurable radial coefficient follows by taking the images of a finite tensor basis on compact bands, decomposing the angular functions and using the fact that the channel projection and transport intertwine multiplication by spectral indicators. Versions agree almost everywhere on overlaps. A change of the reference channel phase multiplies every term together. Two distinct degrees can interfere at fixed $`n`$, even though they are orthogonal after angular integration.

At $`l=2`$ every tensor in the brackets is constant. This proves the unpolarized isotropy. For a pure metric quadrupole $`h=T_{ij}x_i x_j`$, the normalized relative spin at $`n`$ is just

```math
R_n T R_n^T\ /\|T\|.
 \tag{4}
```

At $`l=3`$ a pure mass octupole with unit $`T`$ instead gives angular density $`9\sum_{ij}|T_{ijp}n_p|^2`$ relative to $`d\sigma`$. These claims concern a positive frequency projection, with no thermal average and no interference with other incoming states.

## 2. Circular polarizations and the physical two-particle basis

Use $`u=(e_1+i e_2)/\sqrt2`$, $`T=u\otimes u`$. This is a unit **complex** polarization. Use $`T`$ also for the trace graviton spin of the incoming state. In the oscillator coordinates of [tidal §2](README.md#2-the-tensor-left-over-after-supersymmetry), $`T`$ is the vacuum, with rotation weight 2. Denote the total and relative center fermions by $`c_0,c_r`$ in Clifford normalization. In the full $`U(N)`$ Hamiltonian a quadratic tide splits exactly into the trace-particle quadratic potential and the relative tidal potential. It acts trivially on the trace spin. The trace-only part cannot release two internal clusters at first order. Thus before conversion to individual particles the outgoing spin is the product of the trace vacuum and the relative state $`U(n)T`$.

Put $`\alpha=a/(a+b)`$ and $`\beta=b/(a+b)`$. The orthonormal center and relative combinations in the trace metric give

```math
c_0=\sqrt\alpha\, c_1+\sqrt\beta\,c_2,\qquad
 c_r=\sqrt\beta\, c_1-\sqrt\alpha\,c_2 .
 \tag{5}
```

The Clifford product is graded. The eight annihilators in each list use the same complex structure. Thus (5) is an ordinary two-label orthogonal rotation and reflection on each creation-operator flavor. It fixes the joint empty state up to phase. This is the same label transformation used in [Herderschee and Maldacena (13)](https://arxiv.org/pdf/2312.12592#page=5).

Let $`q_i`$ be the occupation number on the $`i`$th daughter, so its 12 rotation weight is $`2-q_i/2`$. A single vector $`R_n u`$ has squared components along $`u`$, the perpendicular seven-space, and $`\bar u`$ equal to

```math
(1-t_n)^2,\qquad 2t_n(1-t_n),\qquad t_n^2 .
```

This is an immediate calculation with $`R_n`$. Its tensor square is trace-free. Adding weights in the two slots, the distribution of $`q_r`$ on $`U(n)T`$ is twice a binomial variable with 4 trials and success probability $`t_n`$. In each occupied flavor of the relative state, the creation operator goes to daughter one with probability $`\beta`$ and two with probability $`\alpha`$. Distinct subsets give orthogonal outcomes, since the union of the output labels recovers the input subset. This proves the joint generating function

```math
\boxed{\displaystyle
 \mathbb E[z_1^{q_1}z_2^{q_2}\mid n]
 =\left[1-t_n+t_n(\beta z_1+\alpha z_2)^2\right]^4 .}
 \tag{6}
```

Odd occupancy is exactly a gravitino. The two parities agree. Evaluating at $`(-1,1)`$ gives (1), and setting both variables to zero gives $`(1-t_n)^4`$. On $`S^8`$, $`t_n`$ has the $`\mathrm{Beta}\,(1,7/2)`$ law by normalizing nine independent Gaussians. Hence $`\mathbb E(1-t_n)^j=7/(7+2j)`$, giving $`7/15`$ for both matching circular gravitons and $`4/15`$ for two gravitinos at equal ranks.

## 3. Species fractions and the reduced spin spectrum

The daughter spin tensor cannot have a mixed $`g C`$ component. Indeed at fixed $`n`$ the transformation (5) is Spin(9)-equivariant on two graviton inputs. A map $`44\otimes44\to44\otimes84`$ would require a rank-nine invariant tensor. Invariance under pairwise sign flips forces each coordinate to occur an odd number of times, hence exactly once. Rotations interchanging two axes with one minus sign force total antisymmetry. A symmetric input then kills the tensor. Mixed gravitino channels are excluded by parity. Thus a single daughter's species measurement determines the pair species. This conclusion holds for arbitrary incident graviton and metric quadrupole polarizations, before specializing to circular ones.

A second way to analyze (5) gives the full single-particle density spectrum for the matched circular experiment. The center and relative states are fermion Gaussian vacua with covariance complex structures $`J=\gamma^{12}`$ and $`K=\gamma(R_n e_1)\gamma(R_n e_2)`$. Orthogonal mixing preserves the Wick rule, and so does restriction to one label. The first daughter's covariance is $`J_1=\alpha J+\beta K`$. The two oriented planes share a line. Rotating within the fixed plane, put $`n=\sqrt{t_n}\,e_1+\sqrt{1-t_n}\,e_9`$. Then $`J_1`$ is a simple bivector in the gamma representation of length

```math
s=\sqrt{1-4\alpha\beta t_n}.
```

In particular its square is $`-s^2 I`$. By a spatial rotation it becomes $`s\gamma^{12}`$. The reduced state in that basis is the product of eight identical occupation laws with probability $`p=(1-s)/2`$. To verify this, the candidate diagonal product state has exactly that two-point function and its higher Majorana monomials agree by Wick contraction. Those monomials span the finite matrix algebra. For the pure two-spin state at fixed direction the squared Schmidt values are therefore $`p^q(1-p)^{8-q}`$ with multiplicities $`\binom8q`$. At $`t_n=1`$ and equal ranks the two spins are maximally entangled. Averaging over unresolved angles is a different operation.

In the three-form representation the weights $`1,0,-1`$ have dimensions $`21,42,21`$, from a single 12-plane leg, zero or two plane legs, and the opposite single leg. They correspond to $`q=2,4,6`$. With $`x=4\alpha\beta t_n`$, summing these eigenvalues gives

```math
\begin{split}
 P_{CC}&=21[p(1-p)]^2[p^2+(1-p)^2]^2
          =\tfrac{21}{64}[1-(1-x)^2]^2,\\
 P_{\psi\psi}&=\tfrac12[1-(1-x)^4],\\
 P_{gg}&=1-P_{CC}-P_{\psi\psi}.
 \end{split}
 \tag{7}
```

At equal ranks the spherical mean of the first line is $`(21/64)(1-14/11+7/15)=7/110`$. This proves (2). The matched circular outcomes form a subset of $`gg`$.

## 4. Measurement and checks

Use a smooth tide switched on and off in time. Match the positive-frequency circular component on an interval of interest, keeping the actual metric real. The ratios concern the leading projected probabilities in the limit of vanishing field amplitude. Selection is by the daughter ranks, their internal BPS states and a positive relative energy band. A finite frequency envelope cancels in the ratios for matched polarization. If the denominator vanishes, the conditional law is undefined. There is no assertion of an order-one *absolute* dissociation probability at fixed physical energy as $`N`$ increases.

[The polarization check](../checks/breakup.py) uses a common basis of $`256^2`$ outgoing states, constructs the actual exchange of Majorana lists and the spin lift of $`R_n`$, and obtains the graviton projector from the orbit of highest lines. This also tests the rotation-phase conventions in [the tensor check](../checks/tidal.py). An ungraded implementation of (5) generally fails the test on individual charges even when its occupation probabilities look correct.

[Back to the collection](../README.md)
