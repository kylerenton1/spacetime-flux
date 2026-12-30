import re
import numpy as np
from scipy.integrate import solve_ivp

print("=== [8/8] NONLINEAR TURNAROUND COLLAPSE & VOID EXPANSION (DIMENSIONLESS ATOL=1e-13) ===")
Om0, Ol0 = 0.315, 0.685
H0_si = 68.60 * 1000.0 / 3.08567758e22
c_si = 2.99792458e8
a0_si = c_si * H0_si / (2.0 * np.pi * np.sqrt(Ol0))
G_si = 6.67430e-11
rho_m0 = Om0 * (3.0 * H0_si**2 / (8.0 * np.pi * G_si))
Mpc_m = 3.08567758e22

# Dimensionless time tau = H0 * t, dimensionless radius y = R / R0:
def integrate_shell(R0_mpc, delta_i, use_flux, stop_at_turnaround=False, g_ext_ratio=1.186, rtol=1e-11, atol=1e-13):
    a_i = 0.01
    R0_m = R0_mpc * Mpc_m
    y_i = a_i * (1.0 - delta_i / 3.0)
    E_i = np.sqrt(Om0 / a_i**3 + Ol0)
    dy_i = E_i * y_i * (1.0 - delta_i / 3.0)
    g_ext = g_ext_ratio * a0_si
    # Characteristic acceleration scale g_0 = (4/3) pi G rho_m0 R0:
    g0_char = (4.0 / 3.0) * np.pi * G_si * rho_m0 * R0_m

    def rhs(tau, state):
        y, dy, a = state
        da = a * np.sqrt(Om0 / a**3 + Ol0)
        # Physical perturbation acceleration gN_pert = -g0_char * (1/y^2 - y/a^3):
        gN_pert = -g0_char * (1.0 / (y**2) - y / (a**3))
        if use_flux:
            g_eff = np.sqrt(gN_pert**2 + g_ext**2)
            boost = np.sqrt(0.5 + np.sqrt(0.25 + (a0_si / max(g_eff, 1e-30))**2))
            g_pert = gN_pert * boost
        else:
            g_pert = gN_pert
        g_bg = -0.5 * Om0 * y / (a**3) + Ol0 * y
        return [dy, g_bg + (g_pert / (R0_m * H0_si**2)), da]

    def turnaround_event(tau, state):
        return state[1] # dy/dtau = 0
    turnaround_event.terminal = stop_at_turnaround
    turnaround_event.direction = -1

    tau_i = 2.0 / (3.0 * E_i)
    tau_0 = 0.968 # t0 * H0 for Om0=0.315, Ol0=0.685
    sol = solve_ivp(rhs, [tau_i, tau_0], [y_i, dy_i, a_i],
                    events=turnaround_event if stop_at_turnaround else None,
                    rtol=rtol, atol=atol)
    y_fin, _, a_fin = sol.y[:, -1]
    z_fin = 1.0 / a_fin - 1.0
    delta_fin = (a_fin / y_fin)**3 - 1.0
    g_ratio = abs(g0_char * (1.0 / y_fin**2 - y_fin / a_fin**3)) / a0_si
    return y_fin, z_fin, delta_fin, g_ratio

# 1. High-Acceleration Galaxy-Group Core (R0 = 25.0 Mpc, delta_i = +0.025 -> turnaround in Newtonian regime):
y_ta_l, z_ta_l, _, g_ta = integrate_shell(25.0, +0.165, False, stop_at_turnaround=True)
y_ta_f, z_ta_f, _, _    = integrate_shell(25.0, +0.165, True,  stop_at_turnaround=True)
ta_rad_diff_pct = abs(y_ta_f - y_ta_l) / y_ta_l * 100.0
ta_z_diff_pct   = abs(z_ta_f - z_ta_l) / z_ta_l * 100.0

# 2. Cosmic Void Shell (R0 = 35.0 Mpc, delta_i = -0.0180 -> z = 0 expansion):
_, _, d_void_l, g_v = integrate_shell(35.0, -0.0180, False, stop_at_turnaround=False)
_, _, d_void_f, _   = integrate_shell(35.0, -0.0180, True,  stop_at_turnaround=False)
void_evac_pct = (1.0 - (1.0 + d_void_f) / (1.0 + d_void_l)) * 100.0

print(f"  1. High-Density Group/Core Turnaround (R0 = 25.0 Mpc, g_ta/a0 = {g_ta:.2f}):")
print(f"     Turnaround Radius R_ta/R0 : LCDM = {y_ta_l:.4f} | Flux = {y_ta_f:.4f} (Diff = {ta_rad_diff_pct:.2f}%)")
print(f"     Turnaround Redshift z_ta  : LCDM = {z_ta_l:.3f}  | Flux = {z_ta_f:.3f}  (Diff = {ta_z_diff_pct:.2f}%)")
print(f"  2. Cosmic Void Expansion (R0 = 35.0 Mpc, g/a0 = {g_v:.3f} -> Deep-flux regime):")
print(f"     Final Void Contrast z = 0 : LCDM = {d_void_l:+.3f} | Flux = {d_void_f:+.3f} ({void_evac_pct:.1f}% less remaining matter)")

assert ta_rad_diff_pct < 5.0 and ta_z_diff_pct < 5.0 and d_void_f < d_void_l

# 3. Solver tolerance convergence check (rtol=1e-9 vs rtol=1e-11) & fixed-delta_i acceleration scaling:
y_ta_coarse, _, _, _ = integrate_shell(25.0, +0.165, True, stop_at_turnaround=True, rtol=1e-9, atol=1e-11)
tol_drift = abs(y_ta_coarse - y_ta_f) / y_ta_f * 100.0
print(f"  3. Numerical Tolerance Convergence (rtol=1e-9 vs 1e-11): R_ta drift = {tol_drift:.2e}%")
assert tol_drift < 1e-4

for R_iso in (1.2, 18.0, 25.0):
    y_l_i, _, _, _ = integrate_shell(R_iso, +0.165, False, stop_at_turnaround=True)
    y_f_i, _, _, g_iso = integrate_shell(R_iso, +0.165, True, stop_at_turnaround=True)
    print(f"     Fixed delta_i=+0.165 | R0={R_iso:4.1f} Mpc -> g_ta/a0={g_iso:4.2f}, R_ta diff={abs(y_f_i-y_l_i)/y_l_i*100:.2f}%")
