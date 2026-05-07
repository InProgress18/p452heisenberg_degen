# Heisenberg ED (square lattice, PBC)

This folder contains a small exact-diagonalization (ED) reference implementation for the
spin-1/2 Heisenberg model on a square lattice with periodic boundary conditions.

Contents
- `heisenberg_ed.py` — main script: builds the lattice, uses S_z sectors, computes spectra and magnetization, and saves example plots.
- `heisenberg_ed.ipynb` — Jupyter notebook reproducing the script's calculations interactively.
- `requirements.txt` — minimal Python dependencies.

Requirements
- Python 3.8+ (tested with 3.9)
- Install dependencies:

```bash
python -m venv .venv
.venv\Scripts\activate   # Windows CMD
# or: .venv\Scripts\Activate.ps1  # PowerShell
pip install -r heisenberg/requirements.txt
```

Quick run
1. From the repository root run:

```bash
python heisenberg/heisenberg_ed.py
```

2. The script will create an `img/` directory next to `heisenberg_ed.py` and save example plots there, e.g.:

- `img/heisenberg_spectrum_2x2_full.png`
- `img/heisenberg_magnetization_2x2.png`
- `img/heisenberg_spectrum_4x4_by_sectors.png`
- `img/heisenberg_magnetization_4x4_by_sectors.png`

Interactive notebook
- Open `heisenberg/heisenberg_ed.ipynb` with Jupyter to reproduce the figures and step through the calculations.

Changing system size and sectors
- The script and notebook expose functions to: build the basis, restrict to a fixed `S_z` sector (pass `Nup` / number of up spins), build the exchange Hamiltonian, and compute lowest eigenvalues per sector. See `run_single()` and `spectrum_over_sectors()` in `heisenberg_ed.py`.

On 6×6 (N = 36) feasibility
- Exact diagonalization becomes computationally infeasible for N = 36 even when using the S_z symmetry sector and sparse matrices.

Key numbers:
- Full Hilbert space size: `2^36 = 68,719,476,736` states — a single real-valued state vector (float64) would require ~512 GiB of RAM; complex128 doubles that (~1 TiB).
- S_z = 0 sector size (binomial coefficient): `C(36,18) = 9,075,135,300` states — a single float64 vector needs ~67.6 GiB; complex128 ~135 GiB.

Why this is a problem:
- Iterative eigensolvers (e.g. `scipy.sparse.linalg.eigsh`) require repeatedly multiplying the Hamiltonian by state vectors of the sector size. Even if the Hamiltonian is stored sparsely, the vectors alone require tens–hundreds of GiB for N=36, and each matrix-vector product is expensive in CPU and I/O.
- Building/storing the Hamiltonian with enough indexing information and performing the many iterations needed to converge low-lying eigenstates is thus not practical on a typical workstation.

Recommended alternatives for N ≳ 36
- DMRG (1D or quasi-1D geometries), tensor networks (PEPS / iPEPS), Quantum Monte Carlo (if no sign problem), or variational/neural-network approaches (e.g. NetKet) — these scale much better for larger 2D systems.

Notes
- The script is intentionally simple and pedagogical. For production-scale ED consider using specialized libraries (QuSpin, NetKet) which implement many symmetry reductions and optimized sparse operations.

If you want, I can:
- add CSV export for eigenvalues and magnetization,
- increase H-resolution or number of levels per sector for the 4×4 plots, or
- add instructions for running in a cluster / HPC environment.
