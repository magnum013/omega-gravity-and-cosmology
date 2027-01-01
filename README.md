# Omega Gravity & Cosmology

[![DOI #1](https://img.shields.io/badge/Zenodo%20%231-10.5281%2Fzenodo.23993958-blue.svg)](https://doi.org/10.5281/zenodo.23993958)
[![DOI #5](https://img.shields.io/badge/Zenodo%20%235-10.5281%2Fzenodo.22760809-blue.svg)](https://doi.org/10.5281/zenodo.22760809)
[![DOI #10](https://img.shields.io/badge/Zenodo%20%2310-10.5281%2Fzenodo.22727763-blue.svg)](https://doi.org/10.5281/zenodo.22727763)
[![DOI #11](https://img.shields.io/badge/Zenodo%20%2311-10.5281%2Fzenodo.22698535-blue.svg)](https://doi.org/10.5281/zenodo.22698535)
[![DOI #12](https://img.shields.io/badge/Zenodo%20%2312-10.5281%2Fzenodo.23019172-blue.svg)](https://doi.org/10.5281/zenodo.23019172)
[![CI Numerical Audit](https://github.com/magnum013/omega-gravity-and-cosmology/actions/workflows/ci_audit.yml/badge.svg)](https://github.com/magnum013/omega-gravity-and-cosmology/actions/workflows/ci_audit.yml)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

**Author:** Luan Borges Fernandes — *Ocean Systems Research Division / Projeto Ômega* (Guarulhos, SP, Brazil)

---

## Overview

This repository hosts the gravitational, astrophysical, cosmological, and effective boundary-field-theory lineage of **Project Omega**, synchronized with **five official CERN/Zenodo DOIs** plus the **Unified Gravity Software Core (v2.1)** ([`10.5281/zenodo.22695598`](https://doi.org/10.5281/zenodo.22695598)).

---

## Synchronized Zenodo DOIs

| Module | Zenodo DOI | Work Title | Key Verified Results |
|---|---|---|---|
| `01_sparc_bayesian_replication/` | [`10.5281/zenodo.22727763`](https://doi.org/10.5281/zenodo.22727763) | *Replication Package & Bayesian Selection for SPARC Galaxies: RAR vs. NFW Halos* | 153 SPARC galaxies (3,069 radial points), empirical RAR (McGaugh et al. 2016; $a_0 \approx 1.20\times 10^{-10}\ \mathrm{m/s^2}$), $\Delta\mathrm{BIC} = +223.84$ to $+976.91$ vs. 3-param NFW ($k=459$), and **$-325.27$ / $-48.60$ / $+206.53$ vs. 2-param restricted NFW ($k=306$, where NFW wins at lower $\sigma_{\mathrm{int}}$)**; NFW boundary pinning ($34.6\%$ stellar-disk suppression, $7.2\%$ cusp-core flattening). |
| `02_a0_horizon_and_unified_core/` | [`10.5281/zenodo.22698535`](https://doi.org/10.5281/zenodo.22698535) · [`22695598`](https://doi.org/10.5281/zenodo.22695598) | *First-Principles Variational Derivation of $a_0 = cH_0$ from Horizon Boundary & Unified Gravity Core (v2.1)* *(Note: the published DOI #11 title writes $a_0 = cH_0$ for $a_0 = \lambda_F c H_0$; the geometric prefactor $\lambda_F = (2\pi)^{-1}$, giving $a_* = cH_0/(2\pi)$, is fixed in DOI #12)* | Multi-regime gravitational, PPN/Cassini/LLR screening, QUMOND/Lyman-$\alpha$, Lichnerowicz tensor, unique vacuum attractor, and Dirac/Atiyah–Singer/CKM computational audits. |
| `03_dirac_3plus1_topological/` | [`10.5281/zenodo.22760809`](https://doi.org/10.5281/zenodo.22760809) | *The Unified Topological Framework of Project Omega: 3+1 Hamiltonian Dirac Constraints and Chiral Generations* | ADM 3+1 Hamiltonian formulation on $\mathcal{M}^4 \times S^1$, $\Pi_\Phi \equiv 0$ ghost-free Poisson constraint, $\mathrm{Index}(D) = 3$ chiral generations, CKM unitarity ($2.22\times 10^{-16}$), and unique convex vacuum ($N_{\mathrm{vac}} = 1$). |
| `04_quantum_clock_wilson_loop/` | [`10.5281/zenodo.23019172`](https://doi.org/10.5281/zenodo.23019172) | *The Bridge Operator as an Open Relational Quantum Clock and Cosmological Wilson Loop* | Universal kinematic constant $\hbar_\Omega \equiv c^2 H_0$, secular orbital phase shift $\Delta\phi_{\mathrm{hol}} = -(\pi/c)^2$, geometric prefactor $a_* = cH_0/(2\pi)$ via $S^1$ Wilson loop, and automated holonomy unit tests (`5/5 PASS`). |
| `05_harmonic_tidal_damper_v35/` | [`10.5281/zenodo.23993958`](https://doi.org/10.5281/zenodo.23993958) | *The Harmonic Tidal Damper (Geometric Inertial Mask) v3.5* | Exact $W_1$ Benford bounds ($W_1^{\mathrm{opt}} \le W_1 \le D_K^*$), 42-HCN scaling ($W_1 = 0.2275\,K^{-0.7513}, R^2 = 0.9629$), Theorem D.3 ($I_\infty(2) = \frac{3}{8\ln 2} \approx 0.541011$) with anti-tautology null controls, and demarcated effective disformal boundary metamaterial hypothesis obeying $F=ma$, WEC/NEC $\ge 0$, and $F_{\mathrm{spurious}} \equiv 0.00\text{ nN}$. |

---

## Open Limits & Unfavorable Regimes (Explicit Disclosure)

* **SPARC 2-Parameter NFW Comparison (`01_sparc_bayesian_replication/`):** While 1-parameter RAR wins against 3-parameter NFW ($k=459$) across all $\sigma_{\mathrm{int}}$, against 2-parameter restricted NFW ($k=306$, fixed $\Upsilon_* = 0.50$) **NFW is statistically favored** at $\sigma_{\mathrm{int}} = 8.8\ \mathrm{km/s}$ ($\Delta\mathrm{BIC} = -325.27$) and $10.0\ \mathrm{km/s}$ ($\Delta\mathrm{BIC} = -48.60$).
* **High-$z$ Blind Test vs. Post-Hoc Screening Analysis ($N = 10$ ALMA/JWST galaxies, $z \in [2.54, 9.11]$):**
  1. **Original Sealed Blind Test (1-point $R_{\mathrm{eff}}$ per galaxy, $N = 10$, no screening; `04_quantum_clock_wilson_loop/src/jwst_highz_blinded_sample.py`, SHA-256 `ee7dcf3cfa06e622dbf81cdbc93fdf4dc151699e8e0bea2e12eac2340c1ff5e1`):** With frozen $\lambda_{\mathrm{SPARC}} = 0.183253$, dynamical $a_0(z) = \lambda c H(z)$ is **unfavorable** overall ($\chi^2 = 95.14$, **$\chi^2_{\mathrm{red}} = 9.51$**; and with $\lambda = 1/(2\pi)$, $\chi^2 = 81.54$, $\chi^2_{\mathrm{red}} = 8.15$), compared to static MOND ($\chi^2 = 22.31$, **$\chi^2_{\mathrm{red}} = 2.23$**), pure Newton ($\chi^2 = 22.50$, **$\chi^2_{\mathrm{red}} = 2.25$**), and $\Lambda\mathrm{CDM}$-NFW ($\chi^2 = 52.33$, **$\chi^2_{\mathrm{red}} = 5.23$**).
  2. **Subsequent 5-Point Radial Profile Analysis with Post-Hoc EFE Screening ($50$ radial points; `04_quantum_clock_wilson_loop/src/test_2_1_highz_a0_evolution.py`, CSVs in `04_quantum_clock_wilson_loop/data/`):**
     * MOND without EFE ($a_0$ const): **$\chi^2 = 156.86$** ($\chi^2/N = 3.14$)
     * MOND with EFE ($a_0$ const): **$\chi^2 = 222.51$** ($\chi^2/N = 4.45$)
     * Naive $\Omega$ without screening ($a_0(z) \propto H(z)$): **$\chi^2 = 173.93$** ($\chi^2/N = 3.48$ — **17.07 units worse** than MOND without EFE)
     * $\Omega$ with EFE screening: **$\chi^2 = 154.62$** ($\chi^2/N = 3.09$)
     * **Explicit caveats:** (1) across all 50 points, **every model yields $\chi^2/N > 3$** under nominal uncertainties; (2) **environmental masses and radii used in `test_2_1_highz_a0_evolution.py` (`AzTEC-1`, `The-Wolfe-Disk`, `A1689B11`) are assumptions of this work (e.g., abundance-matching estimates), not measurements in the cited observational papers, and were not pre-registered**.
* **Lyman-$\alpha$ $P_{1\mathrm{D}}$ (`02_a0_horizon_and_unified_core/`):** Evaluations (`14`/`15`) use FGPA approximations and await full baryonic hydrodynamics.

---

## Repository Structure

```text
omega-gravity-and-cosmology/
├── 01_sparc_bayesian_replication/        # DOI #10 (SPARC data, audit pipeline & figures)
├── 02_a0_horizon_and_unified_core/       # DOI #11 + Software Core v2.1 (multi-regime kernels)
├── 03_dirac_3plus1_topological/          # DOI #5  (3+1 ADM Dirac monograph & SHA-256 manifest)
├── 04_quantum_clock_wilson_loop/         # DOI #12 (Bridge Operator treatise, src/ & unit tests)
├── 05_harmonic_tidal_damper_v35/         # DOI #1  (Monograph v3.5, W1 & Theorem D.3 audits)
├── .github/workflows/ci_audit.yml
├── CITATION.cff
├── LICENSE                               # CC-BY-4.0
└── requirements.txt
```

---

## Quick Verification

```bash
pip install -r requirements.txt

# 1. SPARC 153-Galaxy Bayesian Selection Audit (DOI #10)
cd 01_sparc_bayesian_replication && python reproduce_sparc_audit.py && cd ..

# 2. Bridge Operator Quantum Clock & Holonomy Unit Tests (DOI #12)
cd 04_quantum_clock_wilson_loop && python test_holonomy_reproducibility.py && cd ..

# 3. Harmonic Tidal Damper v3.5 Exact W1 & Theorem D.3 Audits (DOI #1)
python 05_harmonic_tidal_damper_v35/01_w1_hcn_benford_exact.py
python 05_harmonic_tidal_damper_v35/02_teorema_d3_fisher_ks_controls.py
```
