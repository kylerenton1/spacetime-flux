#!/usr/bin/env bash
set -euo pipefail
echo "=== [1/6] Symbolic Covariant Action & Euler-Lagrange Verification ==="
python3 01_action_and_stability.py
echo "=== [2/6] Unitary 3D Caustic Prevention & Dispersive Clock Solitons ==="
python3 02_caustic_solitons.py
echo "=== [3/6] 175-Galaxy SPARC Rotation Curves & Bullet Cluster PDE ==="
python3 03_sparc_and_bullet_benchmarks.py
echo "=== [4/6] 3D Spatial-Resolution Mesh Convergence (N=64, 80, 96) ==="
python3 04_bullet_mesh_convergence.py
echo "=== [5/6] JWST Spectroscopic UV Luminosity Function Benchmark ==="
python3 05_jwst_spectroscopic_uvlf.py
echo "=== [6/6] Euclid Disformal Void Amplification (1.27x) Forecast ==="
python3 06_euclid_void_lensing_forecast.py
echo "=== ALL 6 BENCHMARKS VERIFIED SUCCESSFULLY ==="
echo '=== [7/7] Solar System PPN Screening Verification ==='
python3 07_solar_system_ppn_audit.py
echo '=== [8/8] 3D Particle-Mesh N-Body Nonlinear Structure Formation ==='
python3 08_nonlinear_collapse_and_voids.py
