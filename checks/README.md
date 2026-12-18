# Running the calculations

Run these commands from the repository root. The short suite uses Python 3.12 and NumPy. On macOS or Linux, use a virtual environment.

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
