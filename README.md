# spacetime-flux
Notes, derivations, and working papers on the Space Flux theory
## Core Idea

**Constrained Disformal Spacetime Flux** is a covariant effective field theory that eliminates particle cold dark matter ($\Omega_{\mathrm{cdm}} = 0$) while retaining dark energy ($L \equiv \Omega_{\Lambda}$, with optional dynamical tilt $\beta$). Instead of adding a dark-matter particle, it separates the dark sector into two constrained fields:

1. **A unit-norm timelike geodesic clock field** $\phi$ ($u_{\mu} = -\partial_{\mu}\phi$) that drives cosmic expansion, remains positive across $a \in (0, \infty)$ for $-(1+s)/s < \beta < 1$, and carries a fourth-order UV extrinsic-curvature term that regularizes 3D spherical collapse into non-singular *Dispersive Clock Solitons*.
2. **An orthogonal spacelike flux vector** $A_{\mu}$ ($u^{\mu} A_{\mu} = 0$) coupled disformally to all matter and radiation through the physical Jordan-frame metric $\tilde{g}_{\mu\nu} = g_{\mu\nu} - 2\chi(u_{\mu}u_{\nu} + h_{\mu\nu})$, with total potential $\Phi_{\mathrm{tot}} \equiv \Phi_{N} + \chi$.

On homogeneous FLRW backgrounds, spatial isotropy enforces $A_{\mu} = 0$, avoiding high-density vector branch cuts and radiation-era gradient instabilities while keeping luminal tensor speed ($c_T = c$). Around galaxies, the stationary spherical limit recovers the rational-quadratic Radial Acceleration Relation with $a_0 \equiv cH_0 / [2\pi\sqrt{\Omega_{\Lambda}}] \approx 1.24 \times 10^{-10}\,\mathrm{m\,s^{-2}}$ and screens Solar System deviations ($|\delta g / g_N| = 2.14 \times 10^{-16}$ at $1\,\mathrm{AU}$).

### Key Benchmarks & Falsifiable Predictions
- **CMB + BAO (`CLASS` + `Cobaya`):** Matches Planck 2018 + DESI DR1 BAO with $\Delta\chi_{\mathrm{like}}^2 = \Delta\mathrm{AIC} = \Delta\mathrm{BIC} = -0.59$ at the shift-symmetric fixed point ($\beta = 0, k = 6$), yielding $H_0 = 68.60 \pm 0.84\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$ and $S_8 = 0.8130$ ($\Delta S_8 = -0.0172$ vs. $\Lambda\mathrm{CDM}$).
- **Galaxy rotation curves (SPARC):** Fits all 175 galaxies (3,391 points) with zero dark matter halos, reaching $\chi_{\nu}^2 = 2.12$ ($\Delta\mathrm{BIC} = -833.9$ vs. $\Lambda\mathrm{CDM}$ NFW halos) when including the cosmic-web External Field Effect ($g_{\mathrm{ext}} = 0.072\,a_0$).
- **Testable predictions:** Parameter-free $1.23\times$ weak-lensing convergence amplification in $R_v = 35\,\mathrm{Mpc}$ cosmic voids (testable with Euclid and DESI), non-singular soliton dwarf cores, and a Lindblad matter-wave decoherence floor ($\Gamma_{\mathrm{dec}} \approx 4.62 \times 10^{-37}\,\mathrm{Hz}$ at $m = 10^{-17}\,\mathrm{kg}$, $\Delta x = \lambda_C$).
