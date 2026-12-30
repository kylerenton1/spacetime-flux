import sympy as sp;
import numpy as np;

print("=== SOLAR SYSTEM POST-NEWTONIAN (PPN) SCREENING VERIFICATION ===");
# Exact Euler-Lagrange interpolation function from F(z) = 1/2 (z sqrt(1+z^2) - arcsinh(z)):
# mu(z) = F'(z)/z = z / sqrt(1 + z^2), where z = g_tot / a0 ~ g_N / a0 = 1 / eps
eps = sp.symbols('eps', positive=True); # eps = a0 / g_N << 1 in Solar System
z = 1 / eps;
mu_expr = sp.simplify(z / sp.sqrt(1 + z**2));
# Inverting mu(g_tot/a0) * g_tot = g_N gives g_tot / g_N = sqrt(1/2 + sqrt(1/4 + eps^2)):
gtot_over_gN = sp.sqrt(sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + eps**2));
series_gtot = sp.series(gtot_over_gN, eps, 0, 5);

print(f"  Exact mu(1/eps)                  = {mu_expr}");
print(f"  Perturbative g_tot / g_N         = {series_gtot}");
print("  Leading fractional deviation     = (1/2) * eps^2 + O(eps^4)");

# Evaluate numerical bounds at Earth (1 AU) and Saturn / Cassini (9.58 AU):
GM_sun = 1.3271244e20; # m^3 s^-2
a0 = 1.24e-10;         # m s^-2
AU = 1.4959787e11;     # m

for name, r_au, cassini_lim, llr_lim in [("Earth (1.00 AU)", 1.00, 2.3e-5, 8.0e-5),
                                         ("Saturn / Cassini (9.58 AU)", 9.58, 2.3e-5, 8.0e-5)]:
    r_m = r_au * AU;
    gN = GM_sun / (r_m**2);
    eps_val = a0 / gN;
    delta_beta = 0.5 * (eps_val**2);
    assert delta_beta < llr_lim and delta_beta < cassini_lim;
    print(f"  {name:26s} | g_N = {gN:.2e} m/s^2 | eps = {eps_val:.2e} | |delta_g_over_gN| = {delta_beta:.2e} (PASS)");
