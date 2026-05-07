# p452heisenberg_degen

Repository of small example projects used for class/research notes. This repo contains two interactive Python notebooks that walk through the code and demonstrate the main results.

Notebooks
- [degeneracy/bose_fermi_mixture.ipynb](degeneracy/bose_fermi_mixture.ipynb) — Mean-field Bose–Fermi mixture: self-consistent ground-state density profiles and diagnostics (Thomas–Fermi radius, central densities). Companion script: `degeneracy/bose_fermi_mixture.py`.
- [heisenberg/heisenberg_ed.ipynb](heisenberg/heisenberg_ed.ipynb) — Exact diagonalization of the Heisenberg spin chain with example visualizations. Companion script: `heisenberg/heisenberg_ed.py`.

Quick start

1. Create and activate a Python virtual environment.


```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
```


2. Install dependencies for each example (each folder includes a `requirements.txt`):

```bash
pip install -r degeneracy/requirements.txt
pip install -r heisenberg/requirements.txt
```

3. Open the notebooks with Jupyter Lab / Notebook and run the cells:

```bash
jupyter lab
# then open the notebook files shown above
```

Notes
- The notebooks are the recommended entry point for a step-by-step walkthrough.
- Numerical results (e.g., Thomas–Fermi radii) depend on grid and cutoff choices; see the notebook comments for details.

