# CHANGELOG — The Harmonic Tidal Damper / Modular Rotation Algebra
## Zenodo Permanent Archive: DOI 10.5281/zenodo.22758654

---

## Version 3.5 — November 2026 (Consolidated Monograph Edition)

**Classification:** Exact Spectral Factorization, Certified Wintner-PNT Divergence, 71-Bit Prime Bounds & Multi-Metric Census  
**Supersedes:** Versions 1.0, 2.0, 3.0, 3.1, 3.2, 3.3, and 3.4.

---

### 1. Optimal Quantization and Berger & Xu (2019) Formal Contextualization (Theorem 3.2 & Remark 3.2a)
- Formally proved the **exact closed-form expression** for the minimum Wasserstein-1 distance achievable by any $K$-atom uniform measure on $\mathcal{C}_2 = [1, 2)$:
  $$W_1^{\text{opt}}(K) = \frac{\tanh\!\left(\frac{\ln 2}{4K}\right)}{\ln 2} = \frac{1}{4K} - \frac{(\ln 2)^2}{192\,K^3} + O(K^{-5})$$
- Contrasted this result via **Remark 3.2a** with the unrestricted quantization bounds of Berger & Xu (2019, Cor. 4.2) and Berger, Hill & Morrison (2008) ($\frac{\tanh(\ln 2/4)}{K\ln 2} \approx \frac{0.247515}{K}$).
- Proved that because unique prime factorization forces the $K = \tau(M_{\text{odd}})$ odd divisors to have distinct binary mantissas, empirical divisor measures are strictly constrained to uniform atomic weights $w_k \equiv 1/K$, establishing $W_1^{\text{opt}}(K)$ as the sharp universal lower bound for all divisor measures.

### 2. Convolutional Dirichlet-Kernel Spectral Identity on $\mathbb{S}^1$ (Theorem 3.3)
- Established the exact convolutional factorization of the divisor Fourier coefficients on $\mathbb{S}^1 = \mathbb{R}/\mathbb{Z}$ into normalized Dirichlet kernels:
  $$|\hat{\nu}_M(m)| = \frac{1}{K}\prod_{j=1}^r D_{a_j}(m\alpha_j), \qquad D_a(x) := \left|\frac{\sin(\pi(a+1)x)}{\sin(\pi x)}\right|$$
- Derived explicit two-sided spectral bounds for the circular transport distance $W_1(\mathbb{S}^1)$:
  $$\sup_{m \ge 1} \frac{1}{2\pi m K}\prod_{j=1}^r D_{a_j}(m\alpha_j) \;\le\; W_1(\mathbb{S}^1) \;\le\; \frac{1}{\sqrt{2}\pi K}\left(\sum_{m=1}^\infty \frac{1}{m^2}\prod_{j=1}^r D_{a_j}(m\alpha_j)^2\right)^{1/2}$$
  via Kantorovich–Rubinstein duality (lower bound) and centered Parseval $L^2$ integration (upper bound).

### 3. Certified 71-Bit Dyadic Counterexample to General Weyl Divergence (Proposition 3.4)
- Constructed square-free integers $n_r = \prod_{j=1}^r p_j$ with $p_j \approx 2^{k_j + 2^{-j}}$ ($k_j \ge 70$) where $K \cdot W_1(\mathbb{S}^1) = 0.2500$ remains constant despite strict $\mathbb{Q}$-linear independence of the prime phases $\{\log_2 p_j\}$.
- Verified with $71$-bit primes up to $r = 18$ ($K = 262\,144$) using exact Lipschitz displacement bounds:
  $$\left|K \cdot W_1(\mathbb{S}^1) - \frac{1}{4}\right| \;\le\; K \sum_{j=1}^r |\varepsilon_j| \;\le\; 2.2 \times 10^{-13}$$
- Conclusively proved that any asymptotic divergence $K \cdot W_1 \to \infty$ cannot rely solely on linear independence, but depends crucially on the arithmetic distribution of initial primes.

### 4. Rigorous Analytical and Certified Divergence $K \cdot W_1 \to \infty$ for Primorials and HCNs (Theorem 3.5)
- **Lemma 3.5.1 (Wintner Drift):** Formulated the uniform convergence of divisor exponential sums to Wintner's logarithmic density $\rho_u(s) = (2\ln 2)\,2^{-\{u-s\}}$, including the two-line deduction of integer distance $\|2m\log_2 p - (2j+1)\| \ge \frac{1}{2(\ln 2)p^{2m}}$ from parity $|p^{2m} - 2^k| \ge 1$ and $|2\cos(\pi x)| \ge 4\operatorname{dist}(x, \mathbb{Z} + 1/2)$.
- **Lemma 3.5.2 (Exact ODE, Series & Arb Ball Certification):** Proved the exact first-order ODE $h_m'(u) + (\ln 2)h_m(u) = (\ln 2)\ln|2\cos(\pi m u)|$, Fourier series, Clausen asymptotic constant $0.111966$, and certified uniform positivity $\min_{u \in [0,1)} \max_{1 \le m \le 32} h_m(u) \ge 0.00195 > 0$ across $458$ subintervals using 64-bit Arb ball arithmetic (`python-flint`).
- **Lemma 3.5.3 (Self-Contained Variational Control):** Proved directly for all HCNs that exponents are non-increasing, $\{p \le y : a_p \ge 2\} = \{p \le y_2\}$ is a contiguous initial segment of primes, $p_1 = y_2(1-o(1))$ by PNT, $y_2 \le y^{3/5+o(1)}$, and $(a_p+1)\ln p \le 4\ln y$.
- **Theorem 3.5 (Main Divergence):** Established non-vanishing two-sided bounds on $D_{a_p}(m\alpha_p)$ for $a_p \ge 2$, proving unconditionally that along odd primorials and all Highly Composite Numbers:
  $$K \cdot W_1(\mathbb{S}^1) \;\ge\; K^{\delta/\ln 2 - o(1)} \;\longrightarrow\; \infty \qquad \left(\frac{\delta}{\ln 2} \ge 0.00281,\;\text{exact single-harmonic limit }\approx 0.003333\right).$$

### 5. Multi-Metric Exhaustive Census up to $X = 200\,000$ (Section 6 & Tables 5, 5B)
- Evaluated all **100,000 odd integers** up to $X = 200\,000$ across three metrics: multiplicative cell $\mathcal{C}_2 = [1, 2)$ ($25$ records), logarithmic interval $[0, 1)$ ($27$ records), and translation-invariant circle $\mathbb{S}^1 = \mathbb{R}/\mathbb{Z}$ ($26$ records).
- Confirmed that **10 of the 17 odd Highly Composite Numbers** (OEIS A053624) are global record holders in all three metrics.
- Characterized the onset regime ($n \le 2M_{\text{odd}}$, where pure HCNs are rank `#1`) and the large-$X$ hybrid regime (where smooth integers tuned with a prime $p \in [11, 43]$ shift sub-lattices into maximal gaps).

### 6. Resolution of Scale Regimes: Finite Scaling vs. Asymptotic Limit
- Explicitly documented the relationship between:
  1. The **finite engineering regime** ($K \le 1440$): $W_1 \approx 0.2275\,K^{-0.7513}$ ($R^2 = 0.9629$), where multi-harmonic cancellation across lower frequencies produces rapid sublinear decay;
  2. The **asymptotic number-theoretic regime** ($K \to \infty$): $K \cdot W_1 \ge K^{\delta/\ln 2 - o(1)} \to \infty$, where the single-harmonic resonance forced by Wintner's density eventually overcomes multi-harmonic cancellation.

### 7. Speculative Physical Hypothesis & Package Integrity (Section 7)
- Preserved strict demarcation between verified pure mathematics (Sections 1–6) and the speculative physical hypothesis (Section 7).
- Disformal Jordan–Bekenstein boundary strain filtering formulated for actively driven metamaterial shells / electro-optic combs programmed at harmonic ratios $\{f_d = d \cdot f_0 : d \in D(M)\}$, leaving background Riemann curvature unmodified and strictly obeying $\text{NEC} \ge 0$, $\text{WEC} \ge 0$, and zero anomalous thrust ($F_{\text{spurious}} \equiv 0.00\text{ nN}$).
