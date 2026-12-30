# Constrained Disformal Spacetime Flux

Official codebase, `CLASS` Boltzmann solver patch, and reproducible numerical verification suite for:  
**"Unifying Galactic Dynamics and Cosmic Acceleration via a Constrained Disformal Spacetime Flux"** (Kyle Campbell Renton, 2026)

## Key Predictions & Empirical Results
* **Cosmology (Planck 2018 + DESI DR1 BAO):** At the shift-symmetric fixed point ($\beta = 0, k = 6, \Omega_{\mathrm{cdm}} = 0$), achieves $\Delta\chi^2_{\mathrm{like}} = \Delta\mathrm{AIC} = \Delta\mathrm{BIC} = -0.59$ relative to $\Lambda\mathrm{CDM}$ while lowering late-time clustering to $S_8 = 0.8130$.
* **175-Galaxy SPARC Rotation Curves:** Matches cosmological $\Lambda\mathrm{CDM}$ NFW halos ($\chi^2_\nu = 2.12$) while improving Bayesian model selection by $\Delta\mathrm{BIC} = -833.9$ with zero dark matter halos.
* **JWST Spectroscopic UVLFs ($z = 10\text{--}14$):** Achieves $\chi^2_\nu = 0.01$ ($\Delta\chi^2 = -1.64$ vs. $\Lambda\mathrm{CDM}$) against spectroscopically confirmed JWST NIRSpec measurements.
* **Bullet Cluster (`1E 0657-56`) 3D Nonlinear PDE:** Machine-precision Newton–Krylov convergence ($\mathrm{res} = 4.92 \times 10^{-12}$) with $< 1\%$ mesh-refinement drift across $N = 64, 80, 96$.
* **Novel Falsifiable Signatures:**
  1. **Disformal Void Amplification:** Predicts a parameter-free $1.27\times$ ($27\%$) weak-lensing convergence amplification in $R_v = 35\,\mathrm{Mpc}$ cosmic voids for Euclid and DESI void-lensing stacks.
  2. **Dispersive Clock Solitons:** Predicts finite-density, non-singular oscillating cores ($\Delta E/E = 4.56 \times 10^{-13}$) in place of cuspy $\Lambda\mathrm{CDM}$ halos.

## Quick Reproduction
```bash
pip install numpy scipy sympy matplotlib
bash reproduce_all.sh
```
