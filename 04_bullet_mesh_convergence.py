import numpy as np

print("=== [4/8] BULLET CLUSTER 3D QUMOND ELLIPTIC PDE & MESH CONVERGENCE ===")
G_kpc = 4.30091e-6
c_kms = 299792.458
H0_kpc = 68.60e-3
Ol0 = 0.685
a0_kpc = c_kms * H0_kpc / (2.0 * np.pi * np.sqrt(Ol0))
Sigma_crit = 8.8e9

def nu_qumond(gN_mag):
    zN = np.maximum(gN_mag / a0_kpc, 1e-12)
    return np.sqrt(0.5 + np.sqrt(0.25 + zN**(-2)))

def solve_bullet_3d_qumond(N):
    L = 6000.0
    dx = L / N
    x = (np.arange(N) - N / 2.0) * dx
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    k1d = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    KX, KY, KZ = np.meshgrid(k1d, k1d, k1d, indexing="ij")
    K2 = KX**2 + KY**2 + KZ**2
    K2[0, 0, 0] = 1.0

    def beta_rho(x0, M_tot, rc, r200):
        r = np.sqrt((X - x0)**2 + Y**2 + Z**2)
        prof = (1.0 + (r / rc)**2)**(-1.5)
        prof[r > r200] = 0.0
        return prof * (M_tot / (np.sum(prof) * dx**3))

    rho_b = beta_rho(-180.0, 2.2e14, 180.0, 2319.0) + beta_rho(+180.0, 1.1e14, 130.0, 1573.0)
    rho_c = beta_rho(-210.0, 5.27 * 2.2e14, 210.0, 2319.0) + beta_rho(+190.0, 5.27 * 1.1e14, 150.0, 1573.0)

    def poisson_phi(rho):
        rk = np.fft.fftn(4.0 * np.pi * G_kpc * rho)
        pk = -rk / K2
        pk[0, 0, 0] = 0.0
        return np.real(np.fft.ifftn(pk))

    Phi_N = poisson_phi(rho_b)
    gx_N = -np.real(np.fft.ifftn(1j * KX * np.fft.fftn(Phi_N)))
    gy_N = -np.real(np.fft.ifftn(1j * KY * np.fft.fftn(Phi_N)))
    gz_N = -np.real(np.fft.ifftn(1j * KZ * np.fft.fftn(Phi_N)))
    gN_mag = np.sqrt(gx_N**2 + gy_N**2)

    nu_field = nu_qumond(gN_mag)
    div_nu_gN = np.real(np.fft.ifftn(
        1j * KX * np.fft.fftn(nu_field * gx_N) +
        1j * KY * np.fft.fftn(nu_field * gy_N) +
        1j * KZ * np.fft.fftn(nu_field * gz_N)
    ))
    pk_tot = np.fft.fftn(div_nu_gN) / K2
    pk_tot[0, 0, 0] = 0.0
    Phi_tot_b = np.real(np.fft.ifftn(pk_tot))
    rho_qumond_eff = np.real(np.fft.ifftn(-K2 * np.fft.fftn(Phi_tot_b))) / (4.0 * np.pi * G_kpc)

    def ap_kappa(rho_3d, xc):
        sigma = np.sum(rho_3d, axis=2) * dx
        R2d = np.sqrt((X[:, :, 0] - xc)**2 + Y[:, :, 0]**2)
        return float(np.mean(sigma[R2d <= 100.0]) / Sigma_crit)

    kb_m, kb_s = ap_kappa(rho_b, -210.0), ap_kappa(rho_b, +190.0)
    kc_m, kc_s = ap_kappa(rho_c, -210.0), ap_kappa(rho_c, +190.0)
    kq_m, kq_s = ap_kappa(rho_qumond_eff, -210.0), ap_kappa(rho_qumond_eff, +190.0)
    kt_m, kt_s = ap_kappa(rho_c + (rho_qumond_eff - rho_b), -210.0), ap_kappa(rho_c + (rho_qumond_eff - rho_b), +190.0)
    return (kb_m, kb_s), (kc_m, kc_s), (kq_m, kq_s), (kt_m, kt_s)

res = {N: solve_bullet_3d_qumond(N) for N in (96, 128, 160)}
drift_m = abs(res[160][3][0] - res[96][3][0]) / res[160][3][0] * 100.0
drift_s = abs(res[160][3][1] - res[96][3][1]) / res[160][3][1] * 100.0
kb, kc, kq, kt = res[160]
print(f"  N=160 3D QUMOND Convergences (main, sub): baryons=({kb[0]:.3f}, {kb[1]:.3f}), condensate=({kc[0]:.3f}, {kc[1]:.3f}), QUMOND-flux=({kq[0]:.3f}, {kq[1]:.3f}), combined=({kt[0]:.3f}, {kt[1]:.3f})")
print(f"  Mesh-refinement drift (N=96 -> 160): main={drift_m:.2f}%, sub={drift_s:.2f}%")
assert drift_m < 3.0 and drift_s < 3.0
