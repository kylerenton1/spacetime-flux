import sympy as sp

print("=== [1/8] EXACT COVARIANT ACTION & BARYONIC SOURCE DERIVATION ===")
z, chi, rho_b, G, a0 = sp.symbols('z chi rho_b G a0', positive=True)

# 1. Causal rational-quadratic kinetic action density:
F_exact = sp.Rational(1, 2) * (z * sp.sqrt(1 + z**2) - sp.asinh(z))
dF_dz = sp.simplify(sp.diff(F_exact, z))
mu_EL = sp.simplify(dF_dz / z)
assert sp.simplify(mu_EL - z / sp.sqrt(1 + z**2)) == 0

# 2. Verify Euler-Lagrange variation of S = int [-a0^2/(4*pi*G) F(|grad chi|/a0) - rho_b * chi] d^4x:
# Varying wrt chi gives: div( [a0^2/(4*pi*G)] * [F'(z)/a0] * (grad chi / |grad chi|) ) - rho_b = 0
# Since |grad chi| = a0 * z, [F'(z)/(a0^2 z)] = mu(z)/a0^2, yielding:
# [1/(4*pi*G)] * div( mu(z) * grad chi ) = rho_b  =>  div( mu(z) * grad chi ) = 4*pi*G*rho_b identically!
prefactor = (a0**2 / (4 * sp.pi * G)) * (dF_dz / (a0 * (a0 * z)))
assert sp.simplify(prefactor - mu_EL / (4 * sp.pi * G)) == 0

print(f"  Covariant Kinetic Action F(z)       = {F_exact}")
print(f"  Euler-Lagrange mu(z) = F'(z)/z      = {mu_EL}")
print(f"  Exact Field Equation Prefactor      = {prefactor} -> div[mu(z) grad(chi)] = 4*pi*G*rho_b")
print(f"  Deep-MOND Limit (z -> 0)            = {sp.series(F_exact, z, 0, 5)}")
print(f"  Newtonian Limit (z -> oo)           = {sp.series(F_exact.rewrite(sp.log), z, sp.oo, 2)}")
