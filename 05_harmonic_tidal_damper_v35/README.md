# Divisor Measure Convergence to Benford in the Modular Rotation Algebra: Exact W₁ Transport Bounds, Exhaustive Record-Holders, and a Speculative Disformal Boundary Hypothesis
## The Harmonic Tidal Damper (Geometric Inertial Mask)

**Author:** Luan Borges Fernandes  
**Affiliation:** Ocean Systems Research Division / Projeto Ômega, Guarulhos, São Paulo, Brazil  
**Contact:** `somos.omega12@gmail.com`  
**License:** Creative Commons Attribution 4.0 International (CC-BY 4.0)  
**Permanent Archive:** CERN / Zenodo Open Science  
**Concept DOI:** [10.5281/zenodo.22758654](https://doi.org/10.5281/zenodo.22758654)  
**Version:** 3.5 — November 2026 (Consolidated Monograph Edition)

---

## Abstract

Within the **Modular Rotation Algebra (ARM)**, the compact quotient cell $\mathcal{C}_b = [1,b)$ represents the fundamental modular phase domain under the multiplicative group $(\mathbb{R}^+,\cdot)$. The logarithmic projection $\xi_b(d) = d / b^{\lfloor \log_b d \rfloor}$ maps the divisor set $D(M)$ of any integer $M$ into an empirical atomic probability measure $\mu_M^{(b)}$ on $\mathcal{C}_b$. The unique scale-invariant continuous probability measure on this domain is the **Benford measure** $d\mu_\infty(u) = \frac{1}{\ln b}\frac{du}{u}$.

In this consolidated monograph (v3.5), we establish the analytical and empirical foundations of convergence $\mu_M^{(b)} \to \mu_\infty$:
1. **Exact Transport Bounds and Dirichlet-Kernel Spectral Identity (Theorems 3.2 & 3.3):** In binary base $b=2$, the empirical measure is governed strictly by the odd kernel $M_{\text{odd}} = M / 2^{\nu_2(M)}$ having $K = \tau(M_{\text{odd}})$ distinct spatial atoms (Theorem 3.1). We prove the exact closed-form lower and upper bounds:
   $$W_1^{\text{opt}}(K) = \frac{\tanh\!\left(\frac{\ln 2}{4K}\right)}{\ln 2} \;\le\; W_1(\mu_M^{(2)}, \mu_\infty) \;\le\; D_K^*\!\left(\{\log_2 d\}_{d \mid M_{\text{odd}}}\right)$$
   contrasted via Remark 3.2a against the unrestricted quantization bounds of Berger & Xu (2019, Cor. 4.2) and Berger, Hill & Morrison (2008) ($\approx \frac{0.247515}{K}$). We establish the convolutional Dirichlet-kernel factorization $|\hat{\nu}_M(m)| = \frac{1}{K}\prod_{j=1}^r D_{a_j}(m\alpha_j)$ on $\mathbb{S}^1 = \mathbb{R}/\mathbb{Z}$ with explicit Kantorovich–Rubinstein lower bounds and Parseval upper bounds. Across the first 125 Ramanujan Highly Composite Numbers (OEIS A002182, 42 distinct odd kernels up to $M = 1.36 \times 10^{15}$, $K \le 1440$), $W_1$ follows the empirical power-law decay $W_1 \approx 0.2275 \, K^{-0.7513}$ ($R^2 = 0.9629$ for $K \ge 12$).
2. **Asymptotic Divergence for Primorials and HCNs vs. 71-Bit Dyadic Counterexample (Proposition 3.4 & Theorem 3.5):** While engineered square-free integers with $71$-bit primes $p_j \approx 2^{k_j + 2^{-j}}$ maintain $K \cdot W_1(\mathbb{S}^1) = 1/4$ (certified with error $\le 2.2 \times 10^{-13}$ up to $r = 18$, $K = 262\,144$) despite $\mathbb{Q}$-linear independence of $\{\log_2 p_j\}$, Wintner's logarithmic Prime Number Theorem density $\rho_u(s) = (2\ln 2)\,2^{-\{u-s\}}$ forces $K \cdot W_1(\mathbb{S}^1) \ge K^{\delta/\ln 2 - o(1)} \to \infty$ ($\delta/\ln 2 \ge 0.00281$, exact single-harmonic limit $\approx 0.003333$) along all odd primorials and Highly Composite Numbers. The positivity of $\min_{u \in [0,1)} \Phi_{32}(u) \ge 0.00195$ is certified over $458$ subintervals using 64-bit Arb ball arithmetic in `python-flint`.
3. **Exhaustive Multi-Metric Deterministic Enumeration ($X \le 200\,000$):** Testing every odd integer in $[M_{\text{odd}}/10, 10M_{\text{odd}}]$ with identical divisor count $\tau(n) = K$ shows that HCNs rank in the **top $1.7\%$ to $6.4\%$** of all competitors. Furthermore, an exhaustive scan of all $100\,000$ odd integers $3 \le n \le 200\,000$ across $\mathcal{C}_2 = [1, 2)$ ($25$ records), $[0, 1)$ ($27$ records), and $\mathbb{S}^1 = \mathbb{R}/\mathbb{Z}$ ($26$ records) demonstrates that **10 of the 17 odd HCNs** (OEIS A053624) are strict global record holders in all three metrics.
4. **Theorem D.3 & Non-Circular Null-Control Audit:** Proves the continuous Fisher information limit $I_\infty(b) = \frac{b^2-1}{2b^2\ln b}$ ($I_\infty(2) = \frac{3}{8\ln 2} \approx 0.541011$ in the linear chart $u \in [1,2)$, and $I_\infty^{(t)} \equiv 0$ in intrinsic coordinates $t = \log_b u$), together with the Euler–Fisher / Born identity $I_{\text{Fisher}}(\rho) = 4 E_{\text{Dirichlet}}(\psi) \ge 4\pi^2$ on $H_0^1([1,2])$ and non-circular empirical convergence $\hat{I}(M) \to I_\infty(2)$ contrasted against structural Null Controls.
5. **Speculative Disformal Boundary Hypothesis:** Formulates a falsifiable multi-tone acoustic/piezoelectric metamaterial boundary strain-filter hypothesis clearly demarcated from the proved mathematical theorems of Sections 1–6, strictly obeying $F = ma$, $\text{NEC} \ge 0$, $\text{WEC} \ge 0$, and Noether momentum conservation ($F_{\text{spurious}} \equiv 0.00\text{ nN}$).

---

## Quick Verification (1-Click Reproducibility)

```bash
python 01_w1_hcn_benford_exact.py
python 02_teorema_d3_fisher_ks_controls.py
```

Both scripts require only standard `Python 3` and `numpy`, contain zero free hyperparameters, and reproduce Tables 1 to 5 and Table 4B to machine precision.

---

## Deposited Files (Version 3.5)

1. **`MANUSCRITO_THE_HARMONIC_TIDAL_DAMPER_v3.pdf`** — Consolidated Monograph Edition (v3.5, publication-grade PDF).
2. **`MANUSCRITO_THE_HARMONIC_TIDAL_DAMPER_v3.md`** — Full Markdown/LaTeX source of the v3.5 monograph.
3. **`01_w1_hcn_benford_exact.py`** — Exact piecewise closed-form $W_1$, $D_K^*$ and spectral verification suite (Tables 1–5).
4. **`02_teorema_d3_fisher_ks_controls.py`** — Theorem D.3 analytical target, Euler–Fisher identity, and non-circular Null-Control audit (Section 5 / Table 4B).
5. **`CHANGELOG_v3_5.md`** — Detailed record of revisions from v1.0 through v3.5.
6. **`README.md`** — Package overview and verification instructions.
7. **`PACOTE_REPRODUCIBILIDADE_ARM_v3_5.zip`** — Complete self-contained reproducibility archive.
8. **`MANIFESTO_SHA256_v3_5.txt`** — Cryptographic SHA-256 integrity manifest.

---

## How to Cite

```bibtex
@article{fernandes2026harmonic_tidal_damper_v3_5,
  author       = {Fernandes, Luan Borges},
  title        = {The Harmonic Tidal Damper (Geometric Inertial Mask): Divisor Measure Convergence to Benford, Exact W1 Transport Bounds, and an Effective Disformal Boundary Field Theory (Version 3.5)},
  journal      = {Zenodo Open Science Archive},
  year         = {2026},
  month        = {November},
  version      = {3.5},
  publisher    = {CERN / Zenodo},
  doi          = {10.5281/zenodo.22758654},
  url          = {https://doi.org/10.5281/zenodo.22758654}
}
```
