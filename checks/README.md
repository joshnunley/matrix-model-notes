# Running the calculations

Run these commands from the repository root. The short suite uses Python 3.12, NumPy, SymPy and mpmath. On macOS or Linux, use a virtual environment.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python checks/run.py
```

The runner stops on the first failure. Keep assertions enabled. Allow about a minute for the short checks. There are no network requests during the calculations.

| Script | What to look for |
| --- | --- |
| [transfer.py](transfer.py) | Compare the two spectator contributions with a tree-level Einstein calculation for 48 sets of external data. Dropping an exchange term should spoil agreement. |
| [sphere.py](sphere.py) | Check exchange factors, angular eigenvalues and the leading relative error approaching $`1.40696/N`$. |
| [membranes.py](membranes.py) | Check resolvent identities, orientation cancellation and the energy and index of a sphere and a two-torus embedded in four dimensions. |
| [contact.py](contact.py) | Enclose the coefficient using the supplied rational integrals. The two readings should give $`0.0140555 \lt c \lt 9.82724`$. |
| [charges.py](charges.py) | Check the charge squares and certify kernel dimensions $`1,2,4,8,16`$ on the five specified systems. |
| [free_pair.py](free_pair.py) | Minimize over neutral oscillator and fermion states and compare the full slow spin matrix with the static formula. |
| [overlaps.py](overlaps.py) | Compare the signed energy formula with an independent sum over complementary projections in 151 cases. |
| [pfaffian.py](pfaffian.py) | Reduce the nine-pulse determinant by two maps modulo five. The residues are 0 and 1. |
| [harmonic.py](harmonic.py) | Check the degree-nine phase by rational sums and independent frequency calculations. |
| [gravity.py](gravity.py) | Compare exact tree counts and ordered products. The seven-leg fixture gives 4,905,287,266. |
| [trial_sphere.py](trial_sphere.py) | Check angular spectra and 80 derivatives of the trial spin state. |
| [rotations.py](rotations.py) | Check the two-point rotation and its energy estimate through rank five. |
| [torus.py](torus.py) | Check an inverse-moment bound for a nonplanar torus through rank 14. |
| [waves.py](waves.py) | Solve the kernel over the rationals and check all 189 basis tensors. |
| [ordering.py](ordering.py) | Test the trace obstruction of −2 at two colors and the corrected contacts. |
| [tidal.py](tidal.py) | Compare the response pairings of 522 coherent sources and test a change of sign. |
| [breakup.py](breakup.py) | Resolve the two outgoing spins in 65,536 states and check conditional species fractions. |
| [torsion.py](torsion.py) | Verify that all 36 refinements in the six-sector test give order 72. |
| [covers.py](covers.py) | Compare a lattice sum with a divisor series and insert a known cover defect. |
| [flux.py](flux.py) | Check composite residue blocks, diagonal restrictions and prime colorings. |
| [relations.py](relations.py) | Enumerate small boundary contractions and compare second moments with exact values. |

The checks use fixed seeds where sampling is needed. Floating-point residuals can vary. Agreement tests the stated finite calculations. The derivations and their physical assumptions still need independent scrutiny.

## Optional calculations

Install the additional dependency in the same environment.

```sh
python -m pip install python-flint==0.9.0
python checks/splitting.py 32 128 256
```

[The splitting test](../scattering/splitting.md) uses high-precision arithmetic to separate two finite-rank corrections. For the degree-two transverse tensor at rank 256, the ratio for the diagonal term should be about 0.999926.

For the [full rank-two rebuild](../scattering/contact/), also install a C++17 compiler. The command compiles the spin calculation in a temporary directory, reconstructs its Gram matrix and compares the two trial integrals against the supplied files.

```sh
python scattering/contact/reproduce.py
```

Allow several minutes and a few GB of free memory. One run took about eight minutes with peak memory around 1.8 GB. The short check above skips this reconstruction.

[Back to the collection](../README.md)
