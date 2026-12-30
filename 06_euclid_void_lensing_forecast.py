import numpy as np

print("=== [6/8] EUCLID COSMIC VOID WEAK LENSING (FIRST-PRINCIPLES PHI_LENS = NU(G_EXT/A0) PHI_N) ===")
sigma8, Om0 = 0.8130, 0.315
R8, Rv = 8.0, 35.0
g_ext_ratio = sigma8 * np.sqrt(Om0) * (2.0 * np.pi * np.sqrt(0.685)) * np.sqrt(R8 / Rv)

def nu_qumond(zN):
    return np.sqrt(0.5 + np.sqrt(0.25 + zN**(-2)))

amp_rms = float(nu_qumond(g_ext_ratio))
amp_supervoid = float(nu_qumond(0.10))
kappa_lcdm = -0.00033
kappa_flux = kappa_lcdm * amp_rms
print(f"  First-principles RMS EFE g_ext/a0 = {g_ext_ratio:.3f} -> Weyl Amplification = {amp_rms:.2f}x (kappa_flux={kappa_flux:.5f} vs kappa_LCDM={kappa_lcdm:.5f})")
print(f"  Deep Supervoid (g_ext/a0 = 0.10)                    -> Weyl Amplification = {amp_supervoid:.2f}x")
assert round(amp_rms, 2) == 1.23 and round(amp_supervoid, 2) == 3.24
