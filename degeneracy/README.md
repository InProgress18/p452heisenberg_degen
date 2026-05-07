# Checkpoint 2 — Bose–Fermi Mixtures (Derivations & Instructions)

This folder contains the analytical write-up and a small numerical calculator for Checkpoint 2 from
`P452Project2v2_0.pdf` (Phase 2: Hydrodynamics of Bose–Fermi mixtures).

Contents
- `checkpoint2.py`: numerical solver and plotting tool (examples included)
- `requirements.txt`: minimal Python package list

Summary of required calculations

Checkpoint 2.1 — Uniform gas in the ground state

1) Bosonic chemical potential (Thomas–Fermi / uniform): for a uniform Bose gas with contact interaction
   $g_B$, the energy per particle contribution from interactions is $g_B n_B$ so the bosonic chemical
   potential is

   $$\mu_B = g_B n_B\, .$$

   With inter-species coupling $g_{BF}$ and finite fermion density $n_F$ the bosonic chemical potential
   becomes

   $$\mu_B = g_B n_B + g_{BF} n_F\, .$$

2) Fermionic chemical potential and kinetic term $K_F(n_F)$: the Fermi energy for a 3D spinless
   (single-component) Fermi gas is

   $$E_F(n_F)=\frac{\hbar^2}{2m_F}(6\pi^2 n_F)^{2/3}\, .$$

   In the hydrodynamic formulation we require $\mu_F=E_F$. Therefore the kinetic (Fermi-pressure)
   term in the hydrodynamic equation is

   $$K_F(n_F)=E_F(n_F)=\frac{\hbar^2}{2m_F}(6\pi^2 n_F)^{2/3}\, .$$

   Scaling: $\mu_B\propto n_B$ (linear) while $\mu_F\propto n_F^{2/3}$.

3) Interspecies coupling & stability: with finite $g_{BF}$ the chemical potentials are

   $$\mu_B = g_B n_B + g_{BF} n_F, \qquad \mu_F = E_F(n_F) + g_{BF} n_B\, .$$

   The linear-response stability matrix is

   $$M=\begin{pmatrix}
\partial\mu_B/\partial n_B & \partial\mu_B/\partial n_F\\
\partial\mu_F/\partial n_B & \partial\mu_F/\partial n_F
\end{pmatrix} = \begin{pmatrix} g_B & g_{BF}\\ g_{BF} & \partial_{n_F}E_F(n_F) \end{pmatrix}\, .$$

   Stability requires $\det M>0$, i.e.

   $$g_B\,\partial_{n_F}E_F(n_F) > g_{BF}^2\, .$$

   Using $\partial_{n_F}E_F(n_F)=(2/3)E_F(n_F)/n_F$ this gives the explicit condition used in the
   numerical checker in `checkpoint2.py`.

Checkpoint 2.2 — Mixtures in a trap (spherical harmonic)

1) Thomas–Fermi (TF) limit for bosons: neglect the bosonic kinetic energy in the Gross–Pitaevskii
   equation. For a trap $V_B(r)=\tfrac12 m_B\omega_B^2 r^2$ the local equilibrium gives

   $$\mu_B = V_B(r) + g_B n_B(r) + g_{BF} n_F(r)\quad\Rightarrow\quad
   n_B(r)=\max\left(\frac{\mu_B - V_B(r) - g_{BF}n_F(r)}{g_B},\,0\right).$$

2) Local density approximation (LDA) for fermions: the local chemical potential is

   $$\mu_F = V_F(r) + E_F[n_F(r)] + g_{BF} n_B(r)\, ,$$

   which can be inverted (for positive argument) to give

   $$n_F(r)=\frac{1}{6\pi^2}\left(\frac{2m_F}{\hbar^2}\right)^{3/2} \bigl[\mu_F - V_F(r) - g_{BF} n_B(r)\bigr]^{3/2}_+\, .$$

3) Self-consistent solution: these two algebraic relations are solved at each radius $r$ and the
   global chemical potentials $(\mu_B,\mu_F)$ are adjusted so that

   $$N_B=\int_0^{\infty} 4\pi r^2 n_B(r)\,dr,\qquad N_F=\int_0^{\infty}4\pi r^2 n_F(r)\,dr\, .$$

Numerical implementation

`checkpoint2.py` provides:
- uniform gas checks (chemical potentials, compressibilities, stability condition)
- a spherical TF/LDA solver which finds self-consistent radial densities by iterating between the
  bosonic TF expression and the fermionic LDA inversion. The script includes an `--example` mode
  that runs a representative case and saves plots to `degeneracy/plots/`.

Run example (from repository root):

```bash
python degeneracy/checkpoint2.py --example
```

Notes and assumptions
- Units: the example uses dimensionless units with $\hbar=1$ and lengths set by harmonic-oscillator
  units (see the top of `checkpoint2.py`). The code is easily adapted to SI units by setting `hbar`,
  `m_B`, `m_F` explicitly.
- The numerical solver uses a radial grid and trapezoidal integration; it is intended as a pedagogical
  demonstrator rather than a fully optimized production code.
