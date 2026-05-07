import numpy as np
import matplotlib.pyplot as plt
from scipy.constants import hbar, physical_constants, pi

# -----------------------------
# Physical constants
# -----------------------------
a0 = physical_constants["Bohr radius"][0]

mRb = 87 * physical_constants["atomic mass constant"][0]
mK  = 40 * physical_constants["atomic mass constant"][0]

# -----------------------------
# Parameters (editable)
# -----------------------------
NB = 5e5
NF = 3e5

mB = mRb
mF = mK

omegaB = 2*pi*50
omegaF = 2*pi*50

aB = 100 * a0

def g_B(aB, mB):
    return 4*pi*hbar**2*aB/mB

def g_BF(aBF, mR):
    return 2*pi*hbar**2*aBF/mR

# -----------------------------
# Trap potentials
# -----------------------------
def VB(r): return 0.5*mB*omegaB**2*r**2
def VF(r): return 0.5*mF*omegaF**2*r**2

# -----------------------------
# Solver
# -----------------------------
def solve_profiles(gBF, gB, NF, NB, R=5e-5, Ngrid=2000, iters=20, gpe_steps=120, tol=1e-6):
    r = np.linspace(0, R, Ngrid)
    dr = r[1] - r[0]

    # safety copy to avoid division by zero at r=0
    r_safe = r.copy()
    r_safe[0] = r[1] / 2.0

    # initial guesses
    nF = np.zeros_like(r)

    # initial boson wavefunction in radial form u(r) = r * psi(r)
    a_ho = (hbar / (mB * omegaB)) ** 0.5
    psi0 = np.exp(-r ** 2 / (2 * a_ho ** 2))
    u = r * psi0
    # normalize u so that 4*pi*int |u|^2 dr = NB
    u *= np.sqrt((NB / (4 * pi)) / (np.sum(np.abs(u) ** 2) * dr))

    K = hbar ** 2 / (2 * mB)
    # choose implicit time-step parameter (alphaK = dt*K/dr^2)
    alphaK = 0.35
    dt = alphaK * (dr ** 2) / K

    def NF_of_mu(muF, nB_local):
        arg = np.clip(muF - VF(r) - gBF * nB_local, 0, None)
        nF_loc = (1.0 / (6 * pi ** 2)) * ((2 * mF / (hbar ** 2)) * arg) ** (3.0 / 2.0)
        return 4 * pi * np.sum(r ** 2 * nF_loc) * dr

    for outer in range(iters):
        # imaginary-time propagation for bosons (implicit diffusion step)
        for step in range(gpe_steps):
            nB = (np.abs(u) ** 2) / (r_safe ** 2)
            Veff = VB(r) + gBF * nF

            nonlin = gB * nB * u
            RHS = u - dt * (Veff * u + nonlin)

            # tridiagonal system for interior points (u[1:-1])
            n_in = Ngrid - 2
            if n_in > 0:
                a = -alphaK * np.ones(n_in - 1)  # lower diag
                b = (1.0 + 2.0 * alphaK) * np.ones(n_in)  # diag
                c = -alphaK * np.ones(n_in - 1)  # upper diag
                d = RHS[1:-1].copy()

                # Thomas algorithm
                for i in range(1, n_in):
                    w = a[i - 1] / b[i - 1]
                    b[i] = b[i] - w * c[i - 1]
                    d[i] = d[i] - w * d[i - 1]

                x = np.empty(n_in, dtype=np.complex128 if u.dtype == np.complex128 else np.float64)
                x[-1] = d[-1] / b[-1]
                for i in range(n_in - 2, -1, -1):
                    x[i] = (d[i] - c[i] * x[i + 1]) / b[i]

                u[1:-1] = x

            # enforce boundary conditions and renormalize
            u[0] = 0.0
            u[-1] = 0.0
            u *= np.sqrt((NB / (4 * pi)) / (np.sum(np.abs(u) ** 2) * dr))

        # update boson density from converged u
        nB = (np.abs(u) ** 2) / (r_safe ** 2)

        # solve fermions (LDA) by finding muF that gives NF
        muF_low = np.min(VF(r) + gBF * nB)
        muF_high = muF_low + 1e-30
        NF_high = NF_of_mu(muF_high, nB)
        attempts = 0
        while NF_high < NF and attempts < 400:
            muF_high = muF_high + max(1.0, abs(muF_high - muF_low)) * 2.0
            NF_high = NF_of_mu(muF_high, nB)
            attempts += 1

        muF1, muF2 = muF_low, muF_high
        muF_mid = muF2
        for _ in range(120):
            muF_mid = 0.5 * (muF1 + muF2)
            NF_mid = NF_of_mu(muF_mid, nB)
            if abs(NF_mid - NF) < tol * NF:
                break
            if NF_mid < NF:
                muF1 = muF_mid
            else:
                muF2 = muF_mid

        argF = np.clip(muF_mid - VF(r) - gBF * nB, 0, None)
        nF_new = (1.0 / (6 * pi ** 2)) * ((2 * mF / (hbar ** 2)) * argF) ** (3.0 / 2.0)

        # relax fermion update
        nF = 0.6 * nF + 0.4 * nF_new

        # check rough convergence on fermions
        if np.max(np.abs(nF_new - nF)) / (np.max(nF_new) + 1e-30) < 1e-3:
            break

    # final boson density
    nB = (np.abs(u) ** 2) / (r_safe ** 2)
    return r, nB, nF

# -----------------------------
# Diagnostics
# -----------------------------
def tf_radius(r, n):
    idx = np.where(n > 1e-6*np.max(n))[0]
    return r[idx[-1]] if len(idx) > 0 else 0

# -----------------------------
if __name__ == "__main__":
    # -----------------------------
    # Run cases
    aBF_vals = [-150*a0, 0, 150*a0]

    m_red = mB * mF / (mB + mF)
    gB = g_B(aB, mB)
    
    results = []

    for aBF in aBF_vals:
        gBF = g_BF(aBF, m_red)
        r, nB, nF = solve_profiles(gBF, gB, NF, NB)
        results.append((aBF, r, nB, nF))

    # -----------------------------
    # Plotting
    fig, axes = plt.subplots(1, 3, figsize=(15,4))

    for i,(aBF,r,nB,nF) in enumerate(results):

        axes[i].plot(r*1e6, nB/np.max(nB), label="Bosons")
        axes[i].plot(r*1e6, nF/np.max(nF), label="Fermions")
        axes[i].set_title(f"aBF = {aBF/a0:.0f} a0")
        axes[i].set_xlabel("r (µm)")
        axes[i].set_ylabel("Normalized density")
        axes[i].legend()

    plt.tight_layout()
    plt.show()

    # -----------------------------
    # Radii + central densities
    print("\nSummary:")
    for aBF,r,nB,nF in results:
        RB = tf_radius(r,nB)
        RF = tf_radius(r,nF)

        print(f"\naBF = {aBF/a0:.1f} a0")
        print(f"  RB (µm) = {RB*1e6:.2f}")
        print(f"  RF (µm) = {RF*1e6:.2f}")
        print(f"  nB(0)   = {nB[1]:.3e}")
        print(f"  nF(0)   = {nF[1]:.3e}")
