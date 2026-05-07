import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import itertools
import time
import os
import matplotlib.pyplot as plt


def site_index(x, y, Lx, Ly):
    return x + y * Lx


def lattice_bonds(Lx, Ly):
    N = Lx * Ly
    bonds = []
    for y in range(Ly):
        for x in range(Lx):
            i = site_index(x, y, Lx, Ly)
            j = site_index((x + 1) % Lx, y, Lx, Ly)
            bonds.append((i, j))
            k = site_index(x, (y + 1) % Ly, Lx, Ly)
            bonds.append((i, k))
    return bonds


def build_basis(N, Nup=None):
    if Nup is None:
        states = list(range(1 << N))
    else:
        states = []
        for comb in itertools.combinations(range(N), Nup):
            mask = 0
            for b in comb:
                mask |= (1 << b)
            states.append(mask)
    idx_of = {s: i for i, s in enumerate(states)}
    return states, idx_of


def compute_sz_list(states, N):
    diag_sz = np.empty(len(states), dtype=float)
    for i, s in enumerate(states):
        nup = bin(s).count("1")
        diag_sz[i] = 0.5 * (2 * nup - N)
    return diag_sz


def build_exchange_hamiltonian(N, bonds, states, idx_of, J=1.0):
    dim = len(states)
    rows = []
    cols = []
    data = []
    for idx, s in enumerate(states):
        diag = 0.0
        for (i, j) in bonds:
            bi = (s >> i) & 1
            bj = (s >> j) & 1
            si = 0.5 if bi else -0.5
            sj = 0.5 if bj else -0.5
            diag += J * si * sj
            if bi != bj:
                s2 = s ^ ((1 << i) | (1 << j))
                jdx = idx_of.get(s2)
                if jdx is not None:
                    rows.append(idx)
                    cols.append(jdx)
                    data.append(0.5 * J)
        rows.append(idx)
        cols.append(idx)
        data.append(diag)
    H = sp.coo_matrix((data, (rows, cols)), shape=(dim, dim), dtype=float)
    return H.tocsr()


def lowest_eigs_and_magnetization(H_exchange, diag_sz, Hfield, k=6):
    dim = H_exchange.shape[0]
    H_total = H_exchange + sp.diags(-Hfield * diag_sz)
    k = min(k, dim - 1) if dim > 1 else 1
    if dim <= 2000:
        Hdense = np.asarray(H_total.todense())
        w, v = np.linalg.eigh(Hdense)
        eigs = np.array(w[:k])
        vecs = v[:, :k]
    else:
        eigs, vecs = spla.eigsh(H_total, k=k, which='SA', tol=1e-8)
        idx = np.argsort(eigs)
        eigs = eigs[idx]
        vecs = vecs[:, idx]
    mags = []
    for i in range(vecs.shape[1]):
        psi = vecs[:, i]
        p = np.abs(psi) ** 2
        mags.append(np.dot(p, diag_sz))
    return eigs, np.array(mags)


def run_single(Lx, Ly, J=1.0, Hvals=None, Nup=None, k=6):
    if Hvals is None:
        Hvals = np.linspace(0, 10, 21)
    N = Lx * Ly
    bonds = lattice_bonds(Lx, Ly)
    states, idx_of = build_basis(N, Nup)
    diag_sz = compute_sz_list(states, N)
    H_ex = build_exchange_hamiltonian(N, bonds, states, idx_of, J=J)
    all_eigs = []
    all_mz = []
    for Hfield in Hvals:
        eigs, mags = lowest_eigs_and_magnetization(H_ex, diag_sz, Hfield, k=k)
        all_eigs.append(eigs)
        all_mz.append(mags)
    return np.array(Hvals), np.array(all_eigs), np.array(all_mz), states, diag_sz


def plot_spectrum(Hvals, eigs_arr, outpath):
    plt.figure()
    for i in range(min(6, eigs_arr.shape[1])):
        plt.plot(Hvals, eigs_arr[:, i], label=f"E{i}")
    plt.xlabel("H/J")
    plt.ylabel("Energy (units of J)")
    plt.legend()
    plt.tight_layout()
    plt.savefig(outpath)
    plt.close()


def plot_full_spectrum(Hvals, eigs_arr, outpath):
    plt.figure(figsize=(7, 5))
    for j in range(eigs_arr.shape[1]):
        plt.plot(Hvals, eigs_arr[:, j], lw=1)
    plt.xlabel("H/J")
    plt.ylabel("Energy (units of J)")
    plt.title("Full spectrum")
    plt.tight_layout()
    plt.savefig(outpath)
    plt.close()


def plot_magnetization(Hvals, mz_arr, N, outpath):
    plt.figure()
    if mz_arr.ndim == 1:
        mz0 = mz_arr
    else:
        mz0 = mz_arr[:, 0] / N
    plt.plot(Hvals, mz0, '-o')
    plt.xlabel("H/J")
    plt.ylabel(r"$\langle M_z \rangle = (1/N) \langle \sum_i S^z_i \rangle$")
    plt.tight_layout()
    plt.savefig(outpath)
    plt.close()


def compute_k_lowest_exchange_in_sector(N, bonds, Nup, J=1.0, k=3):
    states, idx_of = build_basis(N, Nup)
    H_ex = build_exchange_hamiltonian(N, bonds, states, idx_of, J=J)
    dim = H_ex.shape[0]
    kval = min(k, dim)
    if dim <= 2000:
        Hdense = np.asarray(H_ex.todense())
        w = np.linalg.eigvalsh(Hdense)
        eigs = np.sort(w)[:kval]
    else:
        if kval >= dim:
            kval = max(1, dim - 1)
        eigs, _ = spla.eigsh(H_ex, k=kval, which='SA', tol=1e-8)
        eigs = np.sort(eigs)
    Sztotal = 0.5 * (2 * Nup - N)
    return Sztotal, eigs


def spectrum_over_sectors(Lx, Ly, Hvals, J=1.0, k_per_sector=3, n_plot=6):
    N = Lx * Ly
    bonds = lattice_bonds(Lx, Ly)
    sector_eigs = []
    for Nup in range(N + 1):
        Szt, eigs = compute_k_lowest_exchange_in_sector(N, bonds, Nup, J=J, k=k_per_sector)
        sector_eigs.append((Nup, Szt, eigs))
    all_levels = np.full((len(Hvals), n_plot), np.nan)
    mz = np.zeros(len(Hvals))
    for i, H in enumerate(Hvals):
        energies = []
        for Nup, Szt, eigs in sector_eigs:
            energies_sector = eigs - H * Szt
            for e in energies_sector:
                energies.append((e, Szt))
        energies.sort(key=lambda x: x[0])
        for j in range(min(n_plot, len(energies))):
            all_levels[i, j] = energies[j][0]
        # ground-state magnetization per site
        if energies:
            mz[i] = energies[0][1] / N
    return all_levels, mz


def main():
    t0 = time.time()
    print("Validation: running 2x2 (N=4) full Hilbert-space diagonalization")
    Hvals, eigs, mz, states, diag_sz = run_single(2, 2, J=1.0, Hvals=[0.0], Nup=None, k=6)
    print("2x2 eigenvalues (H=0):", eigs[0])
    # prepare output directory for images and generate full 2x2 spectrum and magnetization vs H/J
    img_dir = os.path.join(os.path.dirname(__file__), 'img')
    os.makedirs(img_dir, exist_ok=True)
    print("Generating 2x2 full spectrum and magnetization plots ->", img_dir)
    Hvals_2x2 = np.linspace(0, 10, 201)
    Lx2, Ly2 = 2, 2
    N2 = Lx2 * Ly2
    bonds2 = lattice_bonds(Lx2, Ly2)
    states2, idx_of2 = build_basis(N2, None)
    diag_sz2 = compute_sz_list(states2, N2)
    H_ex2 = build_exchange_hamiltonian(N2, bonds2, states2, idx_of2, J=1.0)
    eigs_all = np.zeros((len(Hvals_2x2), len(states2)))
    mz_gs = np.zeros(len(Hvals_2x2))
    for i, H in enumerate(Hvals_2x2):
        Htot = H_ex2 + sp.diags(-H * diag_sz2)
        Hdense = Htot.toarray()
        w, v = np.linalg.eigh(Hdense)
        eigs_all[i, :] = w
        psi0 = v[:, 0]
        mz_gs[i] = np.dot(np.abs(psi0) ** 2, diag_sz2) / N2
    out2_full = os.path.join(img_dir, 'heisenberg_spectrum_2x2_full.png')
    out2_mz = os.path.join(img_dir, 'heisenberg_magnetization_2x2.png')
    plot_full_spectrum(Hvals_2x2, eigs_all, out2_full)
    plot_magnetization(Hvals_2x2, mz_gs, N2, out2_mz)
    print(f'Saved plots: {out2_full}, {out2_mz}')
    print(f"Elapsed: {time.time()-t0:.2f}s")
    print("Scaling: running 4x4 (N=16) using sector decomposition to include Zeeman shifts")
    Hvals = np.linspace(0, 10, 101)
    levels_4x4, mz_4x4 = spectrum_over_sectors(4, 4, Hvals, J=1.0, k_per_sector=4, n_plot=6)
    out4_spec = os.path.join(img_dir, 'heisenberg_spectrum_4x4_by_sectors.png')
    out4_mz = os.path.join(img_dir, 'heisenberg_magnetization_4x4_by_sectors.png')
    plot_spectrum(Hvals, levels_4x4, out4_spec)
    plot_magnetization(Hvals, mz_4x4, 16, out4_mz)
    print(f"Saved plots: {out4_spec}, {out4_mz}")
    print(f"Total elapsed: {time.time()-t0:.2f}s")


if __name__ == '__main__':
    main()
