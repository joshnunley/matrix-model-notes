# A conditional sign test for rank-two scattering

**Status** — The scripts evaluate two explicit trial functions. The interpretation as a scattering coefficient depends on an unverified analytic reduction. Treat the sign as a proposed test.

The physical question is whether the first regular contribution to a particular two-particle packet has a definite sign once the long-range interaction is subtracted. [Bajaj and Lin, equation (3.19) and footnote 10](https://arxiv.org/pdf/2611.14512#page=15) discuss the leading phases and the possible order of the short-distance term. Here the quantity of interest is the sign of its coefficient.

## Observable and normalization

Take the relative SU(2) matrix model in nine spatial directions with kinetic term $`-\Delta/2`$ and color structure constants $`\sqrt2\,\epsilon_{abc}`$. Write $`S`$ for the scattering operator on the full exchange cover of the two-singleton channel. Let $`D_L f(y)=L^{-9/2}f(y/L)`$ and $`S_L=D_L^\dagger S D_L`$.

Fix a real traceless symmetric tensor $`X`$ of unit Frobenius norm. In a momentum-independent spin basis define the angular packet by

```math
 M(n)=I-2nn^t,\qquad
 \varphi(n)=P_4[M(n)X M(n)],\qquad
 d_0=\|\varphi\|^2=320/1573,\qquad \phi=\varphi/\sqrt{d_0}.
```

Here $`n\in S^8`$, angular measure is probability, and $`P_4`$ projects orbital degree four. In the transported spin frame the projected probabilities at degrees $`0,2,4`$ are [calculated](reduction.md#angular-normalization) as $`320/1573,1120/1859,3969/20449`$. Their weighted sum of the known leading phases $`4j!/(j+6)!`$ gives $`323/257400`$.

Use radial functions $`a,b`$ smooth and compactly supported in a positive energy band, $`E=P^2/2`$, $`d\mu(E)=|S^8|P^7\,dE/(2\pi)^9`$. The proposed expansion is

```math
 \begin{aligned}
 &-\tfrac{\mathrm i}{2}\langle b\phi,(S_L-I)a\phi\rangle\\
 &\quad=\int\overline b a\,d\mu(E)
 \left[L^{-9}\frac{323}{257400}E^{9/2}
  +L^{-15}d_0\frac{8\sqrt2}{105\pi^4}cE^{15/2}\right]
   +o_{a,b}(L^{-15}).
 \end{aligned}
```

**Conditional numerical interval** — $`0.0140555 \lt c \lt 9.82724`$. The interval spans nearly three orders of magnitude. Its potential use is the sign alone. It cannot determine a continuum coupling. The calculation never samples an exact scattering state at point energy.

## What can be reproduced

* [Short check](../../checks/contact.py) checks the angular projection and uses rational upper and lower bounds for $`\pi`$ and square roots. It takes two saved pairs of integrals as inputs.
* [Full numerical check](reproduce.py) builds the spin Gram table, applies the radial Hamiltonian to both [witnesses](witnesses/), evaluates the integrals, compares every rational pair with the saved values, then runs the short check. The two trials share the same spin construction. No optimization or download of precomputed spin tables is needed.
* [Reduction and assumptions](reduction.md) gives the variational inequality, the normalization and the surface subtraction. A mistake in those inputs can survive both checks. The analytic derivation of the packet expansion and the absence of other terms at this order are open to scrutiny.

## Running the full numerical check

Use Python 3.12, a C++17 compiler and the extra Python dependency below. Run from the top of the repository in a virtual environment.

```sh
python -m pip install python-flint==0.9.0
python scattering/contact/reproduce.py
```

The compiler defaults to `c++` and can be set with `CXX`. The script uses temporary files for the executable and the reconstructed table. Assertions must be enabled. Stabilization across additional primes is a numerical consistency check. A proof that reconstruction is unique would require height bounds.

[Scattering notes](../README.md) · [Collection](../../README.md)
