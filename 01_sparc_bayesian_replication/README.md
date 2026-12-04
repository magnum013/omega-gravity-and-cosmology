# Replication Package: Bayesian Model Selection Pipeline for SPARC Galaxies
### Baryonic Radial Acceleration Relation versus $\Lambda$CDM NFW Dark Matter Halos

**Author:** Luan Borges Fernandes  
**Affiliation:** Ocean Systems Research Division / Projeto Ômega, Natal, RN, Brazil  
**Contact:** contact@oceansystems.org  
**Related Theoretical Preprint (DOI 1):** [10.5281/zenodo.22698535](https://doi.org/10.5281/zenodo.22698535)  
**Target Publication:** *Monthly Notices of the Royal Astronomical Society (MNRAS)*  

---

## 1. Overview

This replication package contains the complete data, analysis pipeline, automated validation scripts, and LaTeX manuscript files for the empirical Bayesian model selection audit between the **Radial Acceleration Relation (RAR)** and **Navarro–Frenk–White (NFW)** dark matter halos across the SPARC database (*Spitzer* Photometry and Accurate Rotation Curves; Lelli et al. 2016).

The analysis evaluates both competing frameworks on strictly equal empirical footing under an identical Gaussian log-likelihood incorporating interstellar neutral gas velocity dispersion ($\sigma_{\mathrm{int}} \in [8.8, 11.5]\ \mathrm{km\ s^{-1}}$) measured from 21 cm H~{\sc i} spectroscopy.

### Key Results Summary:
- **Literature Benchmark ($k=459$ free parameters, Li et al. 2020):** When NFW is evaluated with 3 free parameters per galaxy ($V_{200}, c_{200}, \Upsilon_*$), Occam's razor decisively penalizes parameter proliferation ($\Delta k \ln N = +2,456.91$), yielding a **decisive victory for the 1-parameter baryonic model** ($\Delta\mathrm{BIC} = +223.84$ to $+976.91$) across all gas dispersions.
- **Stellar-Disk Suppression Pathology:** In $34.6\%$ of galaxies (53 systems), the unconstrained NFW halo drives $\Upsilon_* \to 0.05\ M_\odot/L_\odot$, effectively erasing observed $3.6\ \mu\mathrm{m}$ stellar disks to overfit random noise with cuspy dark matter ($\chi^2/N \approx 0.43 - 0.62 \ll 1.0$).
- **Restricted Benchmark ($k=306$ parameters, fixed $\Upsilon_*=0.50$):** Model preference is sensitive to gas turbulence: NFW is favoured at $\sigma_{\mathrm{int}} \le 10.0\ \mathrm{km\ s^{-1}}$, while the baryonic model is favoured at $\sigma_{\mathrm{int}} \ge 11.5\ \mathrm{km\ s^{-1}}$.
- **Edge-on Systematics:** Removing 23 edge-on galaxies ($i > 80^\circ$) eliminates dust and deprojection systematics, bringing baryonic $\chi^2/N$ to $0.95$ at canonical $10.0\ \mathrm{km\ s^{-1}}$.

---

## 2. Package Contents

```text
.
├── README.md                      # This documentation
├── LICENSE                        # MIT License for code, CC-BY 4.0 for data and documentation
├── requirements.txt               # Strict Python dependency specification
├── reproduce_sparc_audit.py       # Standalone execution script (generates Table 1 and Figures 1–3)
├── .zenodo.json                   # Metadata for automated Zenodo ingestion
├── data/
│   ├── sparc_galaxies_table1.csv  # SPARC Table 1: Galaxy properties, inclinations, luminosities
│   └── sparc_rotation_curves_table2.csv # SPARC Table 2: Spatially-resolved rotation curves (3,069 points)
├── figuras/
│   ├── fig1_delta_bic_vs_sigma_int.pdf  # Figure 1: BIC sensitivity vs gas dispersion (300 DPI)
│   ├── fig1_delta_bic_vs_sigma_int.png
│   ├── fig2_rotation_curves_archetypes.pdf # Figure 2: Archetypal galaxy curves (300 DPI)
│   ├── fig2_rotation_curves_archetypes.png
│   ├── fig3_residuals_and_upsilon_distribution.pdf # Figure 3: Residuals & Upsilon distributions (300 DPI)
│   └── fig3_residuals_and_upsilon_distribution.png
└── manuscript_latex/
    ├── mnras_artigo1_sparc.tex    # Full MNRAS manuscript source
    ├── references.bib             # BibTeX database (25 ADS citations)
    ├── mnras.cls                  # Official RAS / MNRAS LaTeX document class
    ├── mnras.bst                  # Official RAS / MNRAS BibTeX style
    ├── validar_submissao_latex.py # Automated manuscript integrity validator (5/5 checks)
    └── figuras/                   # High-resolution figures for compilation
```

---

## 3. System Requirements & Installation

The pipeline requires **Python 3.10+** and standard scientific libraries:

```bash
# Clone or extract this repository
cd zenodo_replication_package

# Install required dependencies
pip install -r requirements.txt
```

### Dependencies:
- `numpy >= 1.24.0`
- `scipy >= 1.10.0`
- `pandas >= 2.0.0`
- `matplotlib >= 3.7.0`

---

## 4. How to Reproduce the Audit

To run the complete audit from scratch and regenerate all figures:

```bash
python reproduce_sparc_audit.py
```

### Expected Output:
1. Filters the 175 SPARC galaxies to the clean sample of 153 galaxies ($3,069$ radial measurements).
2. Performs multi-start L-BFGS-B bounded optimization for:
   - 1-parameter Baryonic model ($k=153$)
   - 2-parameter Restricted NFW model ($k=306$)
   - 3-parameter Standard Literature NFW model ($k=459$)
3. Prints the exact numerical results for Table 1 across $\sigma_{\mathrm{int}} \in [8.8, 10.0, 11.5]\ \mathrm{km\ s^{-1}}$.
4. Evaluates parameter boundary distributions (stellar-disk suppression, cusp-core flattening).
5. Writes the 3 official publication-quality figures to `figuras/` in both PDF (vector) and PNG (300 DPI) formats.

---

## 5. Validating the LaTeX Manuscript

To verify that the LaTeX manuscript compiles without missing references or broken environments:

```bash
cd manuscript_latex
python validar_submissao_latex.py
```

Expected result: `[SUCESSO ABSOLUTO]: PACOTE MNRAS 100% ÍNTEGRO, VALIDADO E PRONTO PARA COMPILAÇÃO`.

---

## 6. Citation

If you use this replication package or data in your research, please cite:

```bibtex
@misc{Fernandes2026_SPARC_Replication,
  author       = {Fernandes, Luan Borges},
  title        = {Replication Package and Bayesian Model Selection Pipeline for SPARC Galaxies: Baryonic Radial Acceleration Relation versus Lambda-CDM NFW Dark Matter Halos},
  month        = sep,
  year         = 2026,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.XXXXXXX},
  url          = {https://doi.org/10.5281/zenodo.XXXXXXX}
}
```

---

## 7. License

- Software & Code: [MIT License](LICENSE)
- Data & Figures: [Creative Commons Attribution 4.0 International (CC-BY 4.0)](https://creativecommons.org/licenses/by/4.0/)
