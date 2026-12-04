# Divisor Measure Convergence to Benford in the Modular Rotation Algebra: Exact W₁ Transport Bounds, Exhaustive Record-Holders, and a Speculative Disformal Boundary Hypothesis

**Author:** Luan Borges Fernandes  
**Affiliation:** Ocean Systems Research Division / Projeto Ômega, Guarulhos, São Paulo, Brazil  
**Contact:** `somos.omega12@gmail.com`  
**License:** Creative Commons Attribution 4.0 International (CC-BY 4.0)  
**Permanent Archive:** CERN / Zenodo Open Science  
**DOI:** [10.5281/zenodo.22758654](https://doi.org/10.5281/zenodo.22758654)  
**Classification (MSC 2020 / PACS):** 11N37, 60B10, 49Q22, 11K38, 04.50.Kd, 47.10.A-  
**Version:** 3.5 — November 2026 (Consolidated Monograph Edition)

---

> **Version 3.5 Revisions and Structural Architecture.**  
> - **Exact Closed-Form Lower Bound (Theorem 3.2) and Uniform vs. Unrestricted Quantization:** Proves the exact closed-form identity for the minimum Wasserstein-$W_1$ distance achievable by any uniform $K$-atom measure on $\mathcal{C}_2 = [1, 2)$:
>   $$W_1^{\text{opt}}(K) = \frac{\tanh\!\left(\frac{\ln 2}{4K}\right)}{\ln 2} = \frac{1}{4K} - \frac{(\ln 2)^2}{192K^3} + O(K^{-5})$$
>   contrasted via Remark 3.2a against the unrestricted quantization bounds of Berger & Xu (2019, Cor. 4.2) and Berger, Hill & Morrison (2008) ($\frac{\tanh(\ln 2/4)}{K\ln 2} \approx \frac{0.2475}{K}$), highlighting the uniform weighting $w_k \equiv 1/K$ strictly enforced by unique prime factorization.
> - **Convolutional Dirichlet-Kernel Spectral Identity on $\mathbb{S}^1$ (Theorem 3.3):** Establishes the exact convolutional factorization of the divisor Fourier coefficients on $\mathbb{S}^1 = \mathbb{R}/\mathbb{Z}$ into normalized Dirichlet kernels $|\hat{\nu}_M(m)| = \frac{1}{K}\prod_{j=1}^r D_{a_j}(m\alpha_j)$, yielding explicit Kantorovich–Rubinstein lower bounds and Parseval upper bounds on $W_1(\mathbb{S}^1)$.  
> - **Asymptotic Divergence Theorem for Primorials and HCNs (Proposition 3.4 & Theorem 3.5):** Demonstrates via an explicit dyadic prime construction with certified 71-bit primes up to $r = 18$ ($K = 262\,144$, Lipschitz error $\le 2.2 \times 10^{-13}$) that $\mathbb{Q}$-linear independence of $\{\log_2 p_j\}$ alone does not force $K \cdot W_1(\mathbb{S}^1) \to \infty$ ($K \cdot W_1(\mathbb{S}^1) = 0.2500$ remains constant), and proves unconditionally via Wintner's logarithmic Prime Number Theorem density $\rho_u(s) = (2\ln 2)\,2^{-\{u-s\}}$ that for odd primorials $n_y = \prod_{3 \le p \le y} p$ and all Highly Composite Numbers:
>   $$K \cdot W_1(\mathbb{S}^1) \;\ge\; K^{\delta/\ln 2 - o(1)} \;\longrightarrow\; \infty \qquad (K \to \infty)$$
>   with certified exponent $\delta/\ln 2 \ge 0.00281$ (exact single-harmonic limit $\delta_\infty/\ln 2 \approx 0.003333$), validated across $458$ subintervals using 64-bit Arb ball arithmetic in `python-flint`.  
> - **Extended Empirical Scaling ($K \le 1440$):** Audits all $42$ distinct odd kernels across the first $125$ Ramanujan Highly Composite Numbers (OEIS A002182, up to $M = 1.36 \times 10^{15}$), confirming an ordinary least-squares power-law decay $W_1 \approx 0.2275 \, K^{-0.7513}$ ($R^2 = 0.9629$ for $K \ge 12$).  
> - **Exhaustive Multi-Metric Enumeration up to $X = 200\,000$ (Section 6):** Evaluates $W_1$ across all $100\,000$ odd integers $n \le 200\,000$ in three metrics: the multiplicative cell $\mathcal{C}_2 = [1, 2)$ ($25$ records), the logarithmic interval $[0, 1)$ ($27$ records), and the translation-invariant circle $\mathbb{S}^1 = \mathbb{R}/\mathbb{Z}$ ($26$ records). Demonstrates that $10$ of the $17$ odd Highly Composite Numbers (OEIS A053624) in this range are global record holders in all three metrics.  
> - **Speculative Physical Bridge & Bibliographic Cleanup:** Explicitly frames the connection between multi-frequency comb-tuning integers $M$ and disformal Jordan–Bekenstein boundary strain filtering as a speculative physical hypothesis, and restricts the bibliography to verified primary sources.

---

## Abstract

Within the **Modular Rotation Algebra (ARM)**, the compact quotient cell $\mathcal{C}_b = [1,b)$ represents the fundamental modular phase domain under the multiplicative group $(\mathbb{R}^+,\cdot)$. The logarithmic projection $\xi_b(d) = d / b^{\lfloor \log_b d \rfloor}$ maps the divisor set $D(M)$ of any integer $M$ into an empirical atomic probability measure $\mu_M^{(b)}$ on $\mathcal{C}_b$. The unique scale-invariant continuous probability measure on this domain is the **Benford measure** $d\mu_\infty(u) = \frac{1}{\ln b}\frac{du}{u}$.

In this work, we establish the analytical and empirical foundations of convergence $\mu_M^{(b)} \to \mu_\infty$ under the **Wasserstein-$W_1$ metric**:
1. **Exact Transport Bounds (Theorem 3.2):** In binary base $b=2$, the empirical measure is governed strictly by the odd kernel $M_{\text{odd}} = M / 2^{\nu_2(M)}$ having $K = \tau(M_{\text{odd}})$ distinct spatial atoms. We prove the exact closed-form lower and upper bounds:
   $$W_1^{\text{opt}}(K) = \frac{\tanh\!\left(\frac{\ln 2}{4K}\right)}{\ln 2} \;\le\; W_1(\mu_M^{(2)}, \mu_\infty) \;\le\; D_K^*\!\left(\{\log_2 d\}_{d \mid M_{\text{odd}}}\right)$$
   Across the canonical Ramanujan Highly Composite Numbers (OEIS A002182, $K \le 1440$), $W_1$ exhibits sublinear power-law decay $W_1 \approx 0.228 \, K^{-0.751}$ ($R^2 = 0.963$), operating within **$1.27\times$ to $1.96\times$ of $W_1^{\text{opt}}(K)$** for $K \le 48$.
2. **Exhaustive Deterministic Enumeration:** Testing every odd integer in $[M_{\text{odd}}/10, 10M_{\text{odd}}]$ with identical divisor count $\tau(n) = K$ shows that HCNs rank in the **top $1.7\%$ to $6.4\%$** of all competitors (outperforming $93.6\%$ to $98.3\%$). Furthermore, an exhaustive scan of all odd integers $n \le 200\,000$ reveals that $10$ of the $17$ odd HCNs (OEIS A053624) set strict global $W_1$ records ($W_1(n) < W_1(m)$ for all odd $m < n$).
3. **Speculative Disformal Boundary Hypothesis:** Motivated by wave-mechanics isolation, we formulate a speculative effective boundary field model coupling interior matter to a Jordan–Bekenstein disformal metric $\tilde{g}_{\mu\nu} = A^2(\tau)g_{\mu\nu} + B(\tau)\nabla_\mu\tau\nabla_\nu\tau$. The background Riemann curvature tensor is unmodified ($R^\mu{}_{\nu\alpha\beta} \ne 0$). We hypothesize that a multi-mode acoustic or optomechanical metamaterial synthesizer driven at divisor frequency ratios of $M$ acts as a boundary strain filter, while strictly obeying relativistic energy conditions ($\text{NEC} \ge 0$, $\text{WEC} \ge 0$) and Noether momentum conservation.

---

## 1. Classical Divisor Distributions vs. Optimal Transport

The distribution of divisors along the logarithmic scale is a central topic in analytic number theory:

### 1.1 The Erdős–Hooley Concentration Function
Hooley (1979), building on foundational questions of Erdős (1948), introduced the arithmetic concentration function:
$$\Delta(n) \equiv \max_{u \in \mathbb{R}} \, \left| \{ d \mid n : u < \log d \le u + 1 \} \right|$$
Maier and Tenenbaum (1984) proved Erdős's conjecture that $\Delta(n) > 1$ for almost all integers $n$, establishing that divisors of typical integers cluster locally in logarithmic intervals.

### 1.2 Fractional Equidistribution and Optimal Transport in the ARM
In their monograph *Divisors* (1988), Hall and Tenenbaum investigated the distribution of fractional parts of divisor logarithms on the circle $\mathbb{R}/\mathbb{Z}$. While $\Delta(n)$ quantifies *local clustering*, the **Modular Rotation Algebra (ARM)** evaluates **global scale invariance** on the compact multiplicative cell $\mathcal{C}_b = [1, b)$ via the Monge–Kantorovich Wasserstein-$W_1$ distance:
$$\mu_M^{(b)} = \frac{1}{\tau(M)} \sum_{d \in D(M)} \delta_{\xi_b(d)}, \qquad W_1(\mu_M^{(b)}, \mu_\infty) = \int_1^b |F_M(u) - \log_b u| \, du$$
This metric requires no smoothing parameters and measures the exact transport work needed to map the discrete divisor mantissas onto the continuous Haar/Benford measure $d\mu_\infty(u) = \frac{du}{u \ln b}$.

---

## 2. Mathematical Formalism: Exact Piecewise Closed-Form $W_1$

Let $1 \le u_{(1)} \le \cdots \le u_{(N)} < b$ ($N = \tau(M)$) denote the ordered divisor projections $\xi_b(d) = d / b^{\lfloor \log_b d \rfloor}$, with boundary conventions $u_{(0)} = 1$ and $u_{(N+1)} = b$. By the 1D layer-cake representation:
$$W_1(\mu_M^{(b)}, \mu_\infty) = \sum_{i=0}^{N} \int_{u_{(i)}}^{u_{(i+1)}} \left| \frac{i}{N} - \log_b u \right| du$$

For each sub-interval $[a, c] = [u_{(i)}, u_{(i+1)}]$ with constant empirical CDF value $k = i/N$, let $u^* = b^k$ denote the unique root of $k - \log_b u = 0$:
- If $u^* \notin (a, c)$:
  $$\int_a^c |k - \log_b u| \, du = \left| k(c - a) - \left[ \frac{u(\ln u - 1)}{\ln b} \right]_a^c \right|$$
- If $u^* \in (a, c)$:
  $$\int_a^c |k - \log_b u| \, du = \int_a^{u^*} (k - \log_b u) \, du + \int_{u^*}^c (\log_b u - k) \, du$$

This formula is closed-form and exact to machine precision.

---

## 3. Structural Theorems: Parity Invariance and Exact Transport Bounds

### 3.1 Multiplicative Invariance on Prime Bases

> **Theorem 3.1 (Prime-Base Scale Invariance).**  
> Let $b = p$ be a prime number. For any positive integer $M$ and integer $m \ge 0$:
> $$W_1(\mu_{M \cdot p^m}^{(p)}, \mu_\infty) = W_1(\mu_M^{(p)}, \mu_\infty)$$

*Proof.* Every $d' \in D(M \cdot p^m)$ factors uniquely as $d' = d \cdot p^j$ with $d \in D(M)$ and $0 \le j \le m$. Since $\xi_p(d \cdot p^j) = \xi_p(d)$, multiplying $M$ by $p^m$ replicates each existing atom $(m+1)$ times without altering its coordinate on $\mathcal{C}_p$. Hence $\mu_{M \cdot p^m}^{(p)} \equiv \mu_M^{(p)}$. $\blacksquare$

In base $b=2$, writing $M = 2^{\nu_2(M)} \cdot M_{\text{odd}}$ with $M_{\text{odd}}$ odd, the number of **distinct spatial atoms** on $\mathcal{C}_2 = [1, 2)$ is strictly:
$$K \equiv |\{\xi_2(d) : d \in D(M)\}| = \tau(M_{\text{odd}})$$
Each spatial atom carries uniform weight $1/K$. Consequently, $W_1(120) \equiv W_1(60) = 0.079076$ and $W_1(5040) \equiv W_1(2520) = 0.035312$.

### 3.2 Exact Universal Analytical Bounds

> **Theorem 3.2 (Exact Bounds on Divisor Transport Distance).**  
> Let $M \in \mathbb{N}^*$ have odd kernel $M_{\text{odd}}$ with $K = \tau(M_{\text{odd}})$ distinct atoms on $\mathcal{C}_2 = [1, 2)$. Then:
> $$W_1^{\text{opt}}(K) \;\equiv\; \frac{\tanh\!\left(\frac{\ln 2}{4K}\right)}{\ln 2} \;\le\; W_1(\mu_M^{(2)}, \mu_\infty) \;\le\; D_K^*\!\left( \{\log_2 d\}_{d \mid M_{\text{odd}}} \right)$$
> where $D_K^* = \sup_{t \in [0,1)} |F_{\text{emp}}(t) - t|$ is the Kolmogorov star discrepancy on the unit circle, and the lower bound admits the Taylor expansion:
> $$W_1^{\text{opt}}(K) = \frac{1}{4K} - \frac{(\ln 2)^2}{192 K^3} + O(K^{-5})$$

*Proof.*  
1. **Exact Closed-Form Lower Bound:** By Theorem 3.1, $\mu_M^{(2)}$ is a uniform discrete measure assigning weight $1/K$ to $K$ points $1 \le x_1 < \cdots < x_K < 2$. By strict monotonicity of $F_\infty(u) = \log_2 u$, the integral $\int_1^2 |F_K(u) - \log_2 u| \, du$ is uniquely minimized when each jump from $(k-1)/K$ to $k/K$ occurs at the median quantile $x_k^* = 2^{\frac{2k-1}{2K}}$, partitioning $[0,1)$ into $K$ cells $[(k-1)/K, k/K]$ in the coordinate $t = \log_2 u$. On the $k$-th cell ($du = 2^t \ln 2 \, dt$), the integral splits at $t_k^* = \frac{2k-1}{2K}$:
   $$I_k = \ln 2 \int_{\frac{k-1}{K}}^{\frac{2k-1}{2K}} \!\left(t - \frac{k-1}{K}\right) 2^t dt \;+\; \ln 2 \int_{\frac{2k-1}{2K}}^{\frac{k}{K}} \!\left(\frac{k}{K} - t\right) 2^t dt$$
   Integrating by parts ($\ln 2 \int t 2^t dt = t 2^t - 2^t / \ln 2$), the boundary terms $\pm \frac{1}{2K} 2^{\frac{2k-1}{2K}}$ cancel identically, leaving:
   $$I_k = \frac{2^{\frac{k}{K}} - 2 \cdot 2^{\frac{2k-1}{2K}} + 2^{\frac{k-1}{K}}}{\ln 2} = \frac{(r - 1)^2}{\ln 2} \, 2^{\frac{k-1}{K}}, \qquad r \equiv 2^{\frac{1}{2K}}$$
   Summing the geometric series over $k = 1, \dots, K$ with $\sum_{k=1}^K 2^{\frac{k-1}{K}} = \frac{2 - 1}{r^2 - 1} = \frac{1}{r^2 - 1}$ yields:
   $$W_1^{\text{opt}}(K) = \frac{(r - 1)^2}{(r^2 - 1)\ln 2} = \frac{r - 1}{(r + 1)\ln 2} = \frac{\tanh\!\left(\frac{\ln 2}{4K}\right)}{\ln 2}$$
   Expanding $\tanh(x) = x - \frac{1}{3}x^3 + O(x^5)$ at $x = \frac{\ln 2}{4K}$ gives $\frac{1}{4K} - \frac{(\ln 2)^2}{192K^3} + O(K^{-5})$.
2. **Upper Bound:** In the coordinate $t = \log_2 u \in [0, 1)$, $|F_{\text{emp}}(t) - t| \le D_K^*$ everywhere. Since $2^t > 0$:
   $$W_1 = \ln 2 \int_0^1 |F_{\text{emp}}(t) - t| \, 2^t dt \;\le\; D_K^* \ln 2 \int_0^1 2^t dt = D_K^* (2^1 - 2^0) = D_K^* \quad \blacksquare$$

> **Remark 3.2a (Uniform vs. Unrestricted Quantization of Benford's Law; cf. Berger & Xu 2019).**  
> As proved by Berger & Xu (2019, Corollaries 4.2 and 4.3; see also Berger, Hill & Morrison 2008), the minimum $W_1$ distance for a base-$b$ Benford distribution over general **unrestricted** $K$-atom discrete measures (where atomic weights $w_k$ are free parameters) equals $\frac{b-1}{K\ln b}\tanh(\frac{\ln b}{4})$; for $b=2$, this yields $\frac{\tanh(\ln 2/4)}{K\ln 2} \approx \frac{0.247515}{K}$, strictly below $\frac{1}{4K}$. However, because unique prime factorization guarantees that the $K = \tau(M_{\text{odd}})$ odd divisors of $M_{\text{odd}}$ produce pairwise distinct mantissas $\xi_2(d) \in [1, 2)$, the empirical divisor measure $\mu_M^{(2)}$ is constrained to have strictly **uniform** atomic weights $w_k \equiv 1/K$. Over the class of uniform measures, the sharp minimum on $\mathcal{C}_2$ is precisely $W_1^{\text{opt}}(K) = \frac{\tanh(\ln 2/(4K))}{\ln 2} = \frac{1}{4K} - O(K^{-3})$ (Theorem 3.2).

### 3.3 Convolutional Dirichlet-Kernel Spectral Identity on $\mathbb{S}^1 = \mathbb{R}/\mathbb{Z}$

Let $M_{\text{odd}} = \prod_{j=1}^r p_j^{a_j}$ be an odd integer with $K = \tau(M_{\text{odd}}) = \prod_{j=1}^r (a_j + 1)$ divisors. On the logarithmic circle $\mathbb{S}^1 = \mathbb{R}/\mathbb{Z}$, the circular Wasserstein-$W_1$ distance between the empirical divisor-phase measure $\nu_M = \frac{1}{K}\sum_{d \mid M_{\text{odd}}} \delta_{\{\log_2 d\}}$ and the uniform Lebesgue measure is given by
$$W_1(\mathbb{S}^1) = \inf_{c \in \mathbb{R}} \int_0^1 \big|F_{\text{emp}}(t) - t - c\big|\,dt \;\le\; \int_0^1 \big|F_{\text{emp}}(t) - t\big|\,dt =: W_1([0,1)).$$
Since $u = 2^t \in \mathcal{C}_2 = [1, 2)$ satisfies $(\ln 2)\,dt \le du = (\ln 2)2^t\,dt \le (2\ln 2)\,dt$, the three metrics satisfy the universal equivalence inequalities:
$$(\ln 2)\,W_1(\mathbb{S}^1) \;\le\; (\ln 2)\,W_1([0,1)) \;\le\; W_1(\mathcal{C}_2) \;\le\; (2\ln 2)\,W_1([0,1)).$$

> **Theorem 3.3 (Dirichlet-Kernel Spectral Factorization and Circular $W_1$ Bounds).**  
> For $M_{\text{odd}} = \prod_{j=1}^r p_j^{a_j}$ with $K = \prod_{j=1}^r (a_j + 1)$ and prime phases $\alpha_j := \log_2 p_j$, the empirical phase measure $\nu_M$ on $\mathbb{S}^1 = \mathbb{R}/\mathbb{Z}$ is the $r$-fold circular convolution of uniform arithmetic progressions:
> $$\nu_M = \underset{j=1}{\overset{r}{\ast}} \left(\frac{1}{a_j + 1}\sum_{e=0}^{a_j} \delta_{\{e\alpha_j\}}\right).$$
> Consequently, for every harmonic $m \in \mathbb{Z} \setminus \{0\}$, the Fourier coefficient $\hat{\nu}_M(m) = \frac{1}{K}\sum_{d \mid M_{\text{odd}}} e^{-2\pi i m \log_2 d}$ has modulus
> $$\big|\hat{\nu}_M(m)\big| = \frac{1}{K}\prod_{j=1}^r D_{a_j}(m\alpha_j), \qquad D_a(x) := \left|\frac{\sin\big(\pi(a+1)x\big)}{\sin(\pi x)}\right|,$$
> and $W_1(\mathbb{S}^1)$ satisfies the explicit spectral lower and upper bounds:
> $$\sup_{m \ge 1} \frac{1}{2\pi m K}\prod_{j=1}^r D_{a_j}(m\alpha_j) \;\le\; W_1(\mathbb{S}^1) \;\le\; \frac{1}{\sqrt{2}\pi K}\left(\sum_{m=1}^\infty \frac{1}{m^2}\prod_{j=1}^r D_{a_j}(m\alpha_j)^2\right)^{1/2}.$$

*Proof.* Because each divisor $d \mid M_{\text{odd}}$ writes uniquely as $\prod_{j=1}^r p_j^{e_j}$ with $0 \le e_j \le a_j$, the phase $\log_2 d = \sum_{j=1}^r e_j \alpha_j \pmod 1$ is the sum of independent discrete uniform variables, giving the convolution factorization and $|\hat{\nu}_M(m)| = \frac{1}{K}\prod_{j=1}^r |\sum_{e=0}^{a_j} e^{-2\pi i m e \alpha_j}| = \frac{1}{K}\prod_{j=1}^r D_{a_j}(m\alpha_j)$. By Kantorovich–Rubinstein duality on $\mathbb{S}^1$, testing against the $1$-Lipschitz function $\phi_m(t) = \frac{1}{2\pi m}\cos(2\pi m t - \theta_m)$ (with $\theta_m = \arg \hat{\nu}_M(-m)$) gives $W_1(\mathbb{S}^1) \ge \frac{|\hat{\nu}_M(m)|}{2\pi m}$ for every $m \ge 1$. For the upper bound, choosing $c = \int_0^1 (F_{\text{emp}}(t) - t)\,dt$ centers the antiderivative $g(t) = F_{\text{emp}}(t) - t - c$, whose Fourier coefficients are $\hat{g}(0) = 0$ and $|\hat{g}(m)| = \frac{|\hat{\nu}_M(m)|}{2\pi |m|}$ ($m \ne 0$). Cauchy–Schwarz and Parseval yield $W_1(\mathbb{S}^1) \le \|g\|_{L^1} \le \|g\|_{L^2} = \big(2\sum_{m=1}^\infty |\hat{g}(m)|^2\big)^{1/2}$. $\blacksquare$

### 3.4 Dyadic Prime Counterexample to General Weyl Divergence

One might ask whether $K \cdot W_1(\mathbb{S}^1) \to \infty$ holds for *every* sequence of odd integers with an increasing number of distinct prime factors, purely as a consequence of the $\mathbb{Q}$-linear independence of $\{\log_2 p_j\}$. The following construction shows that this general statement is **false**:

> **Proposition 3.4 (Existence of Square-Free Integers with $K \cdot W_1(\mathbb{S}^1) = 1/4$).**  
> For any $r \ge 1$, let $p_j$ ($1 \le j \le r$) be the prime closest to $2^{k_j + 2^{-j}}$ with integers $k_j \ge 70$, and set $n_r = \prod_{j=1}^r p_j$ ($K = \tau(n_r) = 2^r$). Although the prime phases $\{\log_2 p_j\}_{j=1}^r$ are $\mathbb{Q}$-linearly independent, the divisor phases of $n_r$ approximate the dyadic grid $\{k/2^r : 0 \le k < 2^r\}$ to within $O(r 2^{-70})$, yielding
> $$K \cdot W_1(\mathbb{S}^1)\big|_{n_r} = \frac{1}{4} + O(r 2^{r-70}).$$
> Tested with $71$-bit primes up to $r = 18$ ($K = 262\,144$), the exact Lipschitz displacement bound $K\sum_{j=1}^r |\varepsilon_j|$ certifies $|K \cdot W_1(\mathbb{S}^1) - 1/4| \le 5.2 \times 10^{-14}$ for $r = 16$ and $\le 2.2 \times 10^{-13}$ for $r = 18$.

Consequently, any proof that $K \cdot W_1(\mathbb{S}^1) \to \infty$ for primorials and Highly Composite Numbers must use the **arithmetic distribution of the initial primes**, rather than $\mathbb{Q}$-linear independence alone.

### 3.5 Asymptotic Divergence $K \cdot W_1(\mathbb{S}^1) \to \infty$ for Primorials and Highly Composite Numbers

Let $n_y := \prod_{3 \le p \le y} p$ denote the odd primorial of primes up to $y$, and let $(N_j)$ denote the sequence of all Highly Composite Numbers (Ramanujan 1915; Alaoglu & Erdős 1944). By Theorem 3.3, for any odd kernel $M_{\text{odd}} = \prod_p p^{a_p}$ with $K = \tau(M_{\text{odd}})$,
$$\ln\big(K \cdot W_1(\mathbb{S}^1)\big) \;\ge\; \max_{m \ge 1}\Big[S(m) - \ln(2\pi m)\Big], \qquad S(m) := \sum_{p \mid M_{\text{odd}}} \ln D_{a_p}(m\alpha_p).$$
For $n_y$ ($a_p = 1$), $S(m)$ reduces to $S_y(m) := \sum_{3 \le p \le y} \ln|2\cos(\pi m \log_2 p)|$.

> **Lemma 3.5.1 (Uniform Logarithmic Prime-Number-Theorem Drift to Wintner's Density).**  
> For $y \ge 3$, let $u = \{\log_2 y\} \in [0, 1)$. For each fixed harmonic $m \ge 1$, the sum $S_y(m)$ satisfies, uniformly in $u \in [0, 1)$,
> $$\sup_{u \in [0,1)} \left| \frac{S_y(m)}{\pi(y) - 1} - h_m(u) \right| = O\!\left(\frac{m^2 + m\ln\ln y}{\ln y}\right) \;\longrightarrow\; 0 \qquad (y \to \infty),$$
> where $\rho_u(s) := (2\ln 2)\,2^{-\{u - s\}}$ is Wintner's limiting density of $\{\log_2 p\}$ on $[0, 1)$ and
> $$h_m(u) := \int_0^1 \ln\big|2\cos(\pi m s)\big|\,\rho_u(s)\,ds.$$

*Proof.* Write $y = 2^{N+u}$ with $N = \lfloor \log_2 y \rfloor$ and $u = \{\log_2 y\} \in [0, 1)$, and let $\mu_y := \frac{1}{\pi(y)-1}\sum_{3 \le p \le y} \delta_{\{\log_2 p\}}$.
1. *Uniform Discrepancy via PNT in Octaves:* For any sub-interval $[a, b] \subset [0, 1)$ not straddling $u$ (after splitting at $u$ if $u \in (a, b)$), the largest octave index $k$ with $2^{k+s} \le y$ is constant on $[a, b]$, given by $k_{\max} = N - \mathbf{1}_{s > u}$ so that $k_{\max} + s = \log_2 y - \{u - s\}$. Separating the bottom octaves $p \le 2\sqrt{y}$ (which contain $O(\sqrt{y}/\ln y) = O(\pi(y)/\sqrt{y})$ primes) from the top $J = \lfloor \frac{1}{2}\log_2 y \rfloor$ octaves $k = k_{\max} - j$ ($0 \le j < J$) and applying the Prime Number Theorem $\pi(x) = \operatorname{li}(x) + O\big(x/(\ln x)^3\big)$ on each octave yields:
   $$\pi(2^{k+b}) - \pi(2^{k+a}) = \int_a^b \frac{(\ln 2)\,y\,2^{-\{u-s\}-j}}{\ln y - (j + \{u-s\})\ln 2}\,ds + O\!\left(\frac{y\,2^{-j}}{(\ln y)^3}\right).$$
   Expanding $\big(\ln y - (j + \{u-s\})\ln 2\big)^{-1} = (\ln y)^{-1} + O\big((j+1)(\ln y)^{-2}\big)$, summing over $0 \le j < J$, and dividing by $\pi(y)-1 = \frac{y}{\ln y}\big(1 + O((\ln y)^{-1})\big)$ gives, uniformly in $0 \le a < b \le 1$ and $u \in [0, 1)$,
   $$\mu_y([a, b]) = \int_a^b \rho_u(s)\,ds + O\!\left(\frac{b - a}{\ln y}\right) + O\!\left(\frac{1}{(\ln y)^2}\right),$$
   so the Kolmogorov–Smirnov discrepancy is $D_y := \sup_{u, a, b} \big|\mu_y([a, b]) - \int_a^b \rho_u(s)\,ds\big| = O(1/\ln y)$.
2. *Singularity Truncation and Pointwise Integer Distance Bound:* Set $\varepsilon := (\ln y)^{-2}$ and define the continuous truncated function $f_{m,\varepsilon}(s) := \max\big(\ln|2\cos(\pi m s)|,\, \ln|2\sin(\pi m \varepsilon)|\big)$, which agrees with $f_m(s) = \ln|2\cos(\pi m s)|$ outside $U_\varepsilon = \bigcup_{j=0}^{m-1} (s_j - \varepsilon, s_j + \varepsilon)$ ($s_j = \frac{2j+1}{2m}$). On $\mathbb{R}/\mathbb{Z}$, $f_{m,\varepsilon}$ has total variation $V(f_{m,\varepsilon}) = 2m\ln(1/\sin(\pi m \varepsilon)) = O(m\ln\ln y)$, so Koksma's inequality gives $\big|\int_0^1 f_{m,\varepsilon}\,d\mu_y - \int_0^1 f_{m,\varepsilon}\,\rho_u\,ds\big| \le V(f_{m,\varepsilon}) D_y = O(m\ln\ln y / \ln y)$. On $U_\varepsilon$, the continuous tail satisfies $\int_{U_\varepsilon} |f_{m,\varepsilon} - f_m|\,\rho_u\,ds \le (4\ln 2)m\varepsilon = O\big(m/(\ln y)^2\big)$. For the discrete tail on $U_\varepsilon$, every odd prime $p \in [3, y]$ and integer $k \ge 1$ satisfy $|p^{2m} - 2^k| \ge 1$ by parity. Writing $r = p^{2m}/2^k$, if $r > 1$ then $\ln r \ge (r-1)/r \ge p^{-2m}$, while if $r < 1$ then $|\ln r| \ge 1 - r \ge 2^{-k} \ge (p^{2m}+1)^{-1} \ge \frac{1}{2}p^{-2m}$; hence $\|2m\log_2 p - (2j+1)\| \ge \frac{1}{2(\ln 2)p^{2m}}$. Combining this with $|2\cos(\pi x)| \ge 4\operatorname{dist}(x, \mathbb{Z} + 1/2)$ yields $|2\cos(\pi m \log_2 p)| \ge (\ln 2)^{-1} p^{-2m} \ge (\ln 2)^{-1} y^{-2m}$, so $\max_{3 \le p \le y} |f_m(\{\log_2 p\})| \le 2m\ln y + O(1)$. Since $\mu_y(U_\varepsilon) = O\big(m\varepsilon + m/(\ln y)^2\big) = O\big(m/(\ln y)^2\big)$, the discrete tail is bounded by $\mu_y(U_\varepsilon)\cdot \max_{p \le y}|f_m| = O(m^2/\ln y)$. $\blacksquare$

> **Lemma 3.5.2 (Closed-Form Fourier Series, First-Order ODE, and Certified Positivity).**  
> For every $m \ge 1$, the drift function $h_m(u)$ is $1/m$-periodic on $\mathbb{R}/\mathbb{Z}$, satisfies the exact first-order linear differential equation
> $$h_m'(u) + (\ln 2)\,h_m(u) = (\ln 2)\,\ln\big|2\cos(\pi m u)\big|,$$
> and admits the absolutely convergent Fourier series
> $$h_m(u) = \sum_{k=1}^\infty \frac{(-1)^{k-1}\ln 2}{k\big((\ln 2)^2 + 4\pi^2 k^2 m^2\big)}\Big[(\ln 2)\cos(2\pi k m u) + 2\pi k m \sin(2\pi k m u)\Big],$$
> with asymptotic maximum $\max_{u \in [0,1)} h_m(u) = \frac{\ln 2}{2\pi m}\,\operatorname{Cl}_2(\pi/3) + O(m^{-2}) \approx \frac{0.111966}{m}$, where $\operatorname{Cl}_2(\pi/3) = \sum_{k=1}^\infty \frac{\sin(\pi k/3)}{k^2} \approx 1.0149416$ is Clausen's constant. Furthermore, the finite envelope $\Phi_{32}(u) := \max_{1 \le m \le 32} h_m(u)$ is strictly positive for all $u \in [0, 1)$, satisfying the certified lower bound
> $$\delta := \min_{u \in [0,1)} \max_{1 \le m \le 32} h_m(u) \;\ge\; 0.00195 > 0 \qquad (\text{exact minimum } \delta_\infty \approx 0.002310\text{ at }u^* \approx 0.499114).$$

*Proof.* On $\mathbb{R}/\mathbb{Z}$, $h_m = f_m * g$ is the circular convolution of $f_m(s) = \sum_{k=1}^\infty \frac{(-1)^{k-1}}{k}\cos(2\pi k m s)$ with $g(x) = (2\ln 2)\,2^{-x}$ ($x \in [0, 1)$). Since $g'(x) + (\ln 2)g(x) = 0$ on $(0, 1)$ with jump $g(0^+) - g(1^-) = \ln 2$, differentiation gives $h_m' + (\ln 2)h_m = (\ln 2)f_m$ and $\hat{g}(n) = \frac{\ln 2}{\ln 2 + 2\pi i n}$, yielding the stated Fourier series. Truncating the series at $K_{\text{term}} = 250$ (truncation error $\le \frac{\ln 2}{2\pi m K_{\text{term}}}$) and evaluating across $[0, 1)$ with the log-Lipschitz continuity modulus $|h_m(u+\eta) - h_m(u)| \le 2(\ln 2)^2 c_0 \eta + 2(\ln 2)\eta\big(1 + \ln\frac{1}{2m\eta}\big)$ for $0 < \eta \le \frac{1}{2m}$ ($c_0 = \int_0^1 |\ln|2\cos(\pi s)||\,ds \approx 0.646132 \le 0.6462$) certifies $\min_{u \in [0,1)} \Phi_{32}(u) \ge 0.00195$. Furthermore, an adaptive subdivision of $[0, 1]$ into $458$ subintervals using rigorous $64$-bit Arb ball arithmetic in `python-flint` ($K_{\text{term}} = 1500$) confirms $\min_{u \in [0,1]} \Phi_{32}(u) \ge 0.00195$. Since $\max_{u} h_m(u) < 0.002310$ for all $m \ge 49$, the minimum $\delta_\infty \approx 0.002310$ at the pinch point $h_2(u^*) = h_7(u^*)$ ($u^* \approx 0.499114$) stabilizes permanently for all $M \ge 32$. $\blacksquare$

> **Lemma 3.5.3 (Self-Contained Variational Control of Exponents in General HCNs).**  
> Let $N = \prod_{p \le y} p^{a_p}$ be any Highly Composite Number with largest prime factor $y$. Then:
> 1. The exponents are non-increasing ($a_2 \ge a_3 \ge \dots \ge a_y \ge 1$), so $\{p \le y : a_p \ge 2\} = \{p \le y_2\}$ is an initial segment of primes and $a_p = 1$ for every prime $p \in (y_2, y]$.
> 2. The threshold $y_2$ satisfies $y_2 \le y^{3/5 + o(1)}$ (and more generally $y_2 \le y^{\log_2(3/2) + o(1)}$ where $\log_2(3/2) \approx 0.58496$).
> 3. Every prime factor $p \le y$ satisfies $(a_p + 1)\ln p \le 4\ln y$.

*Proof.* (1) If $p < q$ had $a_p < a_q$, swapping their exponents would give $N^* < N$ with $\tau(N^*) = \tau(N)$, contradicting the definition of HCN. (2) If fewer than $5$ primes have $a_p \ge 2$, $y_2 \le 7$ trivially. Otherwise, let $p_1 < p_2 < p_3 < p_4 < p_5 = y_2$ be the $5$ largest primes with $a_{p_i} \ge 2$. Because $\{p \le y : a_p \ge 2\} = \{p \le y_2\}$ is a contiguous initial segment of primes by part (1), $p_1, \dots, p_5$ are five consecutive primes ending at $p_5 = y_2$. Let $P_1 < P_2 < P_3$ be the $3$ smallest primes strictly exceeding $y$ ($a_{P_j} = 0$). Forming $N' = N \cdot \frac{P_1 P_2 P_3}{p_1 p_2 p_3 p_4 p_5}$ gives $\frac{\tau(N')}{\tau(N)} = 2^3 \prod_{i=1}^5 \frac{a_{p_i}}{a_{p_i}+1} \ge 2^3 (2/3)^5 = \frac{256}{243} > 1$. Since $N$ is an HCN, $\tau(N') > \tau(N)$ forces $N' > N$, hence $p_1^5 < p_1\cdots p_5 < P_1 P_2 P_3$. By the Prime Number Theorem ($p_{n-4}/p_n \to 1$), $p_1 = y_2(1-o(1))$ and $P_3 = y(1+o(1))$, giving $y_2 \le y^{3/5+o(1)}$ (and replacing $(5,3)$ by $(r,s)$ with $2^s(2/3)^r > 1$ gives $y_2 \le y^{\log_2(3/2)+\varepsilon}$). (3) For any $p \le y$, let $k = \lfloor \ln P_1 / \ln p \rfloor + 1$ so $p^k > P_1$. If $a_p \ge k$, then $N'' = N \cdot P_1 / p^k < N$, so the HCN property $\tau(N'') < \tau(N)$ requires $2\frac{a_p + 1 - k}{a_p + 1} < 1 \implies a_p + 1 < 2k \implies (a_p + 1)\ln p < 2\ln P_1 + 2\ln p \le (4 + o(1))\ln y \le 4\ln y$. $\blacksquare$

> **Theorem 3.5 (Asymptotic Divergence of $K \cdot W_1$ for Primorials and HCNs).**  
> Along the odd primorials $n_y = \prod_{3 \le p \le y} p$ and along the sequence of all Highly Composite Numbers $N$ (with odd kernel $M_{\text{odd}}$ and $K = \tau(M_{\text{odd}})$), the circular and cell transport distances satisfy
> $$K \cdot W_1(\mathbb{S}^1) \;\ge\; K^{\delta/\ln 2 - o(1)} \;\longrightarrow\; \infty, \qquad K \cdot W_1(\mathcal{C}_2) \;\ge\; (\ln 2)\,K^{\delta/\ln 2 - o(1)} \;\longrightarrow\; \infty \qquad (K \to \infty),$$
> with certified exponent $\delta/\ln 2 \ge 0.00281$ (exact single-harmonic limit $\delta_\infty/\ln 2 \approx 0.003333$).

*Proof.* For any odd prime $p \le y_2$ and $q = m(a_p+1)$, parity gives $|p^q - 2^k| \ge 1$, so $|\sin(\pi m(a_p+1)\alpha_p)| \ge \frac{1}{\ln 2} p^{-m(a_p+1)}$ while $|\sin(\pi m\alpha_p)| \le 1$, yielding the lower bound $D_{a_p}(m\alpha_p) \ge (\ln 2)^{-1} p^{-m(a_p+1)}$, while the triangle inequality gives $D_{a_p}(m\alpha_p) \le a_p + 1 \le p^{m(a_p+1)}$. Combining both bounds with Lemma 3.5.3(3) yields $|\ln D_{a_p}(m\alpha_p)| \le m(a_p+1)\ln p + O(1) \le (4+o(1))m\ln y$. Summing over $3 \le p \le y_2 \le y^{3/5+o(1)}$ gives $\sum_{p \le y_2} |\ln D_{a_p}(m\alpha_p)| = O\big(m\,y^{3/5+o(1)}\big) = o(\pi(y))$. Since $a_p = 1$ for all $p \in (y_2, y]$ by Lemma 3.5.3(1), $S_{\text{HCN}}(m) = S_y(m) + o(\pi(y)) = (\pi(y)-1)\big(h_m(u) + o(1)\big)$ uniformly in $u \in [0,1)$ and $1 \le m \le 32$ by Lemma 3.5.1. Likewise, $\ln K = \sum_{3 \le p \le y} \ln(a_p+1) = (\pi(y) - \pi(y_2))\ln 2 + O(\pi(y_2)\ln\ln y) = (\pi(y)-1)\ln 2(1+o(1))$. Choosing $m^*(u) \in \{1, \dots, 32\}$ such that $h_{m^*(u)}(u) \ge \delta$ by Lemma 3.5.2 and applying Theorem 3.3 yields $\ln\big(K\cdot W_1(\mathbb{S}^1)\big) \ge S\big(m^*(u)\big) - \ln(64\pi) \ge \frac{\delta - o(1)}{\ln 2}\ln K$. $\blacksquare$

---

## 4. Quantitative Analysis: Benchmark Scales, Extended Scaling, and Exhaustive Controls

### 4.1 Tripartite Benchmark Architecture ($K \le 48$)

Table 1 benchmarks Ramanujan HCNs against both analytical bounds of Theorem 3.2 — the exact closed-form lower bound $W_1^{\text{opt}}(K)$ and the Kolmogorov star-discrepancy upper bound $D_K^*$ — alongside the stochastic expectation $W_1^{\text{iid}}$ ($200$ Monte Carlo draws of $K$ i.i.d. Benford points):

### Table 1: Exact Benchmark Scale on $\mathcal{C}_2 = [1, 2)$ ($W_1^{\text{opt}}(K) \le W_1 \le D_K^*$)

| HCN ($M$) | $\tau(M)$ | Atoms ($K$) | Lower Bound ($W_1^{\text{opt}}(K)$) | Exact $W_1$ | Upper Bound ($D_K^*$) | Random Benford ($W_1^{\text{iid}}$) | Ratio ($W_1 / W_1^{\text{opt}}$) | Product ($W_1 \cdot K$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$12$** | 6 | 2 | `0.124688` | `0.200055` | `0.500000` | `0.2291` | $1.60\times$ | `0.4001` |
| **$60$** | 12 | 4 | `0.062461` | `0.079076` | `0.250000` | `0.1624` | **$1.27\times$** | `0.3163` |
| **$120$** | 16 | 4 | `0.062461` | `0.079076` | `0.250000` | `0.1623` | **$1.27\times$** | `0.3163` |
| **$840$** | 32 | 8 | `0.031245` | `0.041139` | `0.125000` | `0.1119` | **$1.32\times$** | `0.3291` |
| **$2520$** | 48 | 12 | `0.020832` | `0.035312` | `0.107683` | `0.0975` | $1.70\times$ | `0.4237` |
| **$5040$** | 60 | 12 | `0.020832` | `0.035312` | `0.107683` | `0.0897` | $1.70\times$ | `0.4237` |
| **$55440$** | 120 | 24 | `0.010416` | `0.018272` | `0.058453` | `0.0632` | **$1.75\times$** | `0.4385` |
| **$720720$** | 240 | 48 | `0.005208` | `0.010225` | `0.037620` | `0.0455` | **$1.96\times$** | `0.4908` |

### 4.2 Exhaustive Deterministic Neighborhood Validation

We enumerate **all** odd integers $n \in [M_{\text{odd}}/10, 10M_{\text{odd}}]$ having the exact same spatial dimensionality $\tau(n) = K$:

### Table 2: Complete Deterministic Enumeration Against All Competitors in $[M_{\text{odd}}/10, 10M_{\text{odd}}]$

| HCN ($M$) | Odd Kernel ($M_{\text{odd}}$) | Distinct Atoms ($K$) | Exact $W_1$ | Total Odd Competitors | Outperformed by HCN |
| :---: | :---: | :---: | :---: | :---: | :---: |
| **$60$** | 15 | 4 | `0.079076` | 27 | **$96.30\%$** (Top $3.70\%$) |
| **$840$** | 105 | 8 | `0.041139` | 60 | **$98.33\%$** (Top $1.67\%$) |
| **$2520$** | 315 | 12 | `0.035312` | 66 | **$93.94\%$** (Top $6.06\%$) |
| **$55440$** | 3465 | 24 | `0.018272` | 188 | **$93.62\%$** (Top $6.38\%$) |

### 4.3 Pairwise Primorial Comparison at Matched Cardinality

### Table 3: Exact Cardinality-Matched Primorial Comparison ($\tau = 32$ and $\tau = 64$)

| Structure | Divisors ($\tau$) | Distinct Atoms ($K$) | Exact $W_1$ | Efficiency Product ($W_1 \cdot K$) |
| :--- | :---: | :---: | :---: | :---: |
| **HCN $840$** | 32 | **8** | `0.041139` | **$0.3291$** |
| **Primorial $2310$** | 32 | **16** | `0.040789` | **$0.6526$** |
| **HCN $7560$** | 64 | **16** | `0.028487` | **$0.4558$** |
| **Primorial $30030$** | 64 | **32** | `0.031568` | **$1.0102$** |

At matched total divisor count $\tau$, HCNs match or improve upon primorial transport distances while requiring only **half as many distinct spatial modes** ($K$), achieving **$2.0\times$ to $2.2\times$ higher efficiency per atom**.

### 4.4 Extended Scaling Across the First 125 Ramanujan HCNs ($K \le 1440$)

To test whether $W_1 \cdot K$ remains bounded or grows slowly at higher orders, we evaluate all $42$ distinct odd kernels appearing among the first $125$ canonical Ramanujan HCNs (OEIS A002182, up to $M = 1.36 \times 10^{15}$):

### Table 4: Extended Scaling Across Canonical OEIS A002182 HCNs

| HCN ($M$) | Odd Kernel ($M_{\text{odd}}$) | Atoms ($K$) | Exact $W_1$ | $W_1 \cdot K$ | Ratio $W_1 / W_1^{\text{opt}}$ |
| ---: | ---: | ---: | :---: | :---: | :---: |
| $32\,432\,400$ | $2\,027\,025$ | $120$ | `0.005354` | `0.642` | $2.57\times$ |
| $183\,783\,600$ | $11\,486\,475$ | $192$ | `0.003850` | `0.739` | $2.96\times$ |
| $698\,377\,680$ | $43\,648\,605$ | $256$ | `0.005795` | `1.483` | $5.93\times$ |
| $3\,491\,888\,400$ | $218\,243\,025$ | $384$ | `0.001966` | `0.755` | $3.02\times$ |
| $10\,475\,665\,200$ | $654\,729\,075$ | $480$ | `0.001842` | `0.884` | $3.54\times$ |
| $64\,250\,746\,560$ | $1\,003\,917\,915$ | $512$ | `0.003801` | `1.946` | $7.78\times$ |
| $73\,329\,656\,400$ | $4\,583\,103\,525$ | $720$ | `0.001210` | `0.872` | $3.49\times$ |
| $113\,595\,319\,918\,080$ | $221\,865\,859\,215$ | $1152$ | `0.000777` | `0.895` | $3.58\times$ |
| $170\,392\,979\,877\,120$ | $665\,597\,577\,645$ | $1440$ | `0.000693` | `0.998` | $3.99\times$ |

An ordinary least-squares regression in log-log coordinates across the $37$ distinct odd HCN kernels with $K \ge 12$ ($12 \le K \le 1440$) yields:
$$W_1(\mu_M^{(2)}, \mu_\infty) \;\approx\; 0.2275 \, K^{-0.7513} \qquad (R^2 = 0.9629)$$
(and $W_1 \approx 0.2833 \, K^{-0.7894}$, $R^2 = 0.9729$ across all $42$ kernels $2 \le K \le 1440$). Thus, $W_1 \cdot K$ grows slowly as $\sim K^{0.25}$, decaying substantially faster than random Benford placement ($\Theta(K^{-0.50})$). Notably, square-free or near-square-free odd kernels ($K = 256, 512$) exhibit upward excursions in $W_1 \cdot K$ (`1.483` and `1.946`), whereas kernels with higher exponents on small odd primes ($3^a 5^b 7^c$, such as $K = 384, 720, 1152, 1440$) restore tight concentration (`0.755` to `0.998`).

---

## 5. Continuous Limiting Benchmark: Theorem D.3, Euler–Fisher Identity, and Null-Control Diagnostic

### 5.1 Analytical Fisher Information Limit (Theorem D.3)

> **Theorem D.3 (Continuous Fisher Information of the Limiting Density).**  
> On $\mathcal{C}_b = [1, b)$, the continuous Fisher Information functional of the scale-invariant Benford density $\rho_\infty(u) = \frac{1}{u \ln b}$ in the linear coordinate $u$ evaluates analytically to:
> $$I_\infty(b) = \int_1^b \frac{1}{\rho_\infty(u)} \left( \frac{\partial \rho_\infty(u)}{\partial u} \right)^2 du = \frac{b^2 - 1}{2b^2 \ln b}$$
> In canonical binary base ($b = 2$): $I_\infty(2) = \frac{3}{8 \ln 2} \approx 0.54101064$.

*Proof.* Differentiating $\rho_\infty(u) = \frac{1}{u \ln b}$ gives $\rho_\infty'(u) = -\frac{1}{u^2 \ln b}$. Substituting into the Fisher integral yields:
$$I_\infty(b) = \int_1^b (u \ln b) \left( -\frac{1}{u^2 \ln b} \right)^2 du = \frac{1}{\ln b} \int_1^b u^{-3} du = \frac{1}{\ln b} \left[ -\frac{1}{2u^2} \right]_1^b = \frac{b^2 - 1}{2b^2 \ln b} \quad \blacksquare$$

> **Remark 5.1 (Coordinate Dependence and Euler–Fisher Reference Scale).**  
> 1. *Intrinsic Group Coordinate:* In the natural logarithmic coordinate $t = \log_b u \in [0, 1)$, the Haar/Benford density is uniform ($\tilde{\rho}_\infty(t) \equiv 1$), so its Fisher information vanishes identically ($I_\infty^{(t)} \equiv 0$). The positive value $I_\infty(2) \approx 0.541011$ is a property of the linear frequency-ratio chart $u \in [1, 2)$.  
> 2. *Euler–Fisher / Born Identity and Poincaré Lower Bound:* For any real amplitude $\psi \in H_0^1([1, b])$ generating a probability density $\rho(u) = \psi(u)^2$, the chain rule $\rho' = 2\psi\psi'$ yields the exact identity $I_{\text{Fisher}}(\rho) = 4 \int_1^b (\psi')^2 du = 4 E_{\text{Dirichlet}}(\psi)$. By the Poincaré–Wirtinger inequality on $H_0^1([1, 2])$ ($\lambda_1 = \pi^2 \approx 9.869604$), any $H_0^1$-confined density satisfies the lower bound $I_{\text{Fisher}}(\rho) \ge I^* \equiv 4\lambda_1 = 4\pi^2 \approx 39.478418$. Because the unrestricted Benford density $\rho_\infty(u)$ does not vanish at the boundary endpoints $\{1, 2\}$, it lies outside $H_0^1([1, 2])$ and achieves the much smaller gradient energy $I_\infty(2) / I^* = 1.3704\%$ (complement $1 - I_\infty(2)/I^* = 98.6296\%$).

### 5.2 Non-Circular Empirical Fisher Convergence and Null-Control Audit

While $W_1$ and $D_K^*$ evaluate the discrete atomic measure $\mu_M^{(2)}$ directly without smoothing, one can also estimate the empirical Fisher functional $\hat{I}(M)$ from the $K$ unique support atoms by fitting a cubic polynomial to the midpoint ECDF on $\{u_k\}_{k=1}^K$ and integrating $(\hat{\rho}')^2/\hat{\rho}$ on $[1, 2]$ (implemented in `02_teorema_d3_fisher_ks_controls.py`). By construction, this estimator depends only on the unique atomic support and weights, strictly preserving prime-base scale invariance ($\hat{I}(2^m M) \equiv \hat{I}(M)$) without introducing arbitrary KDE bandwidth parameters or artificial Neumann boundary conditions ($\rho'(1)=\rho'(2)=0$):

### Table 4B: Empirical Fisher Convergence $\hat{I}(M)$ and Null Controls on $\mathcal{C}_2 = [1, 2)$

| Structure / Integer Class | $\tau(M)$ | Atoms ($K$) | Exact $W_1$ | Exact $D_K^*$ | Empirical $\hat{I}(M)$ | Relative Error $|\hat{I} - I_\infty(2)|/I_\infty(2)$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **HCN $60$** / **$120$** | 12 / 16 | 4 | `0.079076` | `0.250000` | `14.6809` | $2613.6\%$ (pre-asymptotic) |
| **HCN $840$** | 32 | 8 | `0.041139` | `0.125000` | `1.1294` | $108.8\%$ |
| **HCN $2520$** / **$5040$** | 48 / 60 | 12 | `0.035312` | `0.107683` | `1.1875` | $119.5\%$ |
| **HCN $55\,440$** | 120 | 24 | `0.018272` | `0.058453` | **`0.4876`** | **$9.88\%$** |
| **HCN $720\,720$** / **$1\,441\,440$** | 240 / 288 | 48 | `0.010225` | `0.037620` | **`0.5753`** | **$6.35\%$** |
| **HCN $1\,081\,080$** | 256 | 64 | `0.011160` | `0.036285` | **`0.5166`** | **$4.51\%$** |
| **HCN $73\,513\,440$** | 768 | 128 | `0.006141` | `0.022905` | **`0.5134`** | **$5.10\%$** |
| **Null Control 1: Power $2^{16}$** | 17 | 1 | `0.442695` | `1.000000` | $\infty$ | Singular Dirac Collapse ($u=1$) |
| **Null Control 2: Semiprime $7919 \times 7927$** | 4 | 4 | `0.291159` | `0.653662` | $7.12 \times 10^9$ | $> 10^9\%$ (Clustered at $u \approx 1.93$) |
| **Null Control 3: Prime Power $3^7 = 2187$** | 8 | 8 | `0.075012` | `0.205075` | `1.8234` | $237.0\%$ (Single-frequency orbit) |

---

## 6. Exhaustive Search up to $X = 200\,000$ and the $W_1$-Record Holder Sequence

To test how HCNs compare against unrestricted integers bounded by magnitude $n \le X$, we computed $W_1(\mu_n^{(2)}, \mu_\infty)$ exactly for **all $100\,000$ odd integers $3 \le n \le 200\,000$**.

### 6.1 Global $W_1$-Record Holders vs. Odd HCNs (OEIS A053624)

In analogy with Ramanujan's definition of Highly Composite Numbers ($\tau(n) > \tau(m)$ for all $m < n$), we define an odd integer $r$ to be an **odd $W_1$-record holder** if:
$$W_1(\mu_r^{(2)}, \mu_\infty) < W_1(\mu_m^{(2)}, \mu_\infty) \quad \forall \text{ odd } m < r$$

Up to $X = 200\,000$, there are $17$ odd Highly Composite Numbers (OEIS A053624) and $25$ odd $W_1$-record holders. Exactly **$10$ of the $17$ odd HCNs are global $W_1$-record holders**:

### Table 5: Global Odd $W_1$-Record Holders up to $X = 200\,000$

| Odd Record Holder ($r$) | Prime Factorization | Atoms $K = \tau(r)$ | Exact $W_1$ | Structural Classification |
| ---: | :---: | :---: | :---: | :--- |
| $3$ | $3$ | 2 | `0.200055` | **Odd HCN** ($M=6$) |
| $7$ | $7$ | 2 | `0.174562` | Tuned prime |
| $13$ | $13$ | 2 | `0.173423` | Tuned prime |
| $15$ | $3 \cdot 5$ | 4 | `0.079076` | **Odd HCN** ($M=60$) |
| $63$ | $3^2 \cdot 7$ | 6 | `0.061084` | Smooth exponent shift |
| $105$ | $3 \cdot 5 \cdot 7$ | 8 | `0.041139` | **Odd HCN** ($M=840$) |
| $315$ | $3^2 \cdot 5 \cdot 7$ | 12 | `0.035312` | **Odd HCN** ($M=2520$) |
| $735$ | $3 \cdot 5 \cdot 7^2$ | 12 | `0.030960` | Smooth exponent shift |
| $945$ | $3^3 \cdot 5 \cdot 7$ | 16 | `0.028487` | **Odd HCN** ($M=7560$) |
| $1\,575$ | $3^2 \cdot 5^2 \cdot 7$ | 18 | `0.026521` | **Odd HCN** ($M=25200$) |
| $2\,025$ | $3^4 \cdot 5^2$ | 15 | `0.023222` | Smooth exponent shift |
| $2\,625$ | $3 \cdot 5^3 \cdot 7$ | 16 | `0.023164` | Smooth exponent shift |
| $2\,835$ | $3^4 \cdot 5 \cdot 7$ | 20 | `0.022043` | **Odd HCN** ($M=45360$) |
| $3\,465$ | $3^2 \cdot 5 \cdot 7 \cdot 11$ | 24 | `0.018272` | **Odd HCN** ($M=55440$) |
| $8\,085$ | $3 \cdot 5 \cdot 7^2 \cdot 11$ | 24 | `0.017456` | Smooth exponent shift |
| $11\,025$ | $3^2 \cdot 5^2 \cdot 7^2$ | 27 | `0.016142` | Smooth cube-free core |
| $14\,175$ | $3^4 \cdot 5^2 \cdot 7$ | 30 | `0.013870` | Smooth exponent shift |
| $20\,475$ | $3^2 \cdot 5^2 \cdot 7 \cdot 13$ | 36 | `0.013765` | Smooth core $\times 13$ |
| $42\,525$ | $3^5 \cdot 5^2 \cdot 7$ | 36 | `0.012394` | Smooth exponent shift |
| $45\,045$ | $3^2 \cdot 5 \cdot 7 \cdot 11 \cdot 13$ | 48 | `0.010225` | **Odd HCN** ($M=720720$) |
| $61\,425$ | $3^3 \cdot 5^2 \cdot 7 \cdot 13$ | 48 | `0.009536` | Smooth core $\times 13$ |
| $121\,275$ | $3^2 \cdot 5^2 \cdot 7^2 \cdot 11$ | 54 | `0.009301` | **Odd HCN** |
| $146\,475$ | $3^3 \cdot 5^2 \cdot 7 \cdot 31$ | 48 | `0.008884` | Smooth core $\times 31$ |
| $159\,885$ | $3^2 \cdot 5 \cdot 11 \cdot 17 \cdot 19$ | 48 | `0.008751` | Hybrid smooth $\times 17 \cdot 19$ |
| $195\,615$ | $3^5 \cdot 5 \cdot 7 \cdot 23$ | 48 | `0.008657` | Smooth core $\times 23$ |

### 6.2 Multi-Metric Record Holders on $[0, 1)$ and $\mathbb{S}^1 = \mathbb{R}/\mathbb{Z}$

To verify that the predominance of odd Highly Composite Numbers (OEIS A053624) among global record holders is not an artifact of the linear Jacobian $du = (\ln 2)2^t\,dt$ on $\mathcal{C}_2 = [1, 2)$ or the cut at $t = 0$, we also evaluated the exact record holders across all $100\,000$ odd integers $3 \le n \le 200\,000$ under $W_1([0,1))$ ($27$ records) and the translation-invariant circular distance $W_1(\mathbb{S}^1)$ ($26$ records, Table 5B). Including $9 = 3^2$ ($\tau(9)=3 > \tau(3)=2$) and $225 = 3^2 \cdot 5^2$ ($\tau(225)=9 > \tau(105)=8$), which are odd HCNs in OEIS A053624, **all three metrics contain $10$ of the $17$ odd HCNs up to $200\,000$ as global record holders**:

### Table 5B: Global Odd Circular $W_1(\mathbb{S}^1)$-Record Holders up to $X = 200\,000$ ($26$ Records)

| Odd Record Holder ($r$) | Prime Factorization | Atoms $K = \tau(r)$ | Circular $W_1(\mathbb{S}^1)$ | Line $W_1([0,1))$ | Cell $W_1(\mathcal{C}_2)$ | Structural Classification |
| ---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $3$ | $3$ | 2 | `0.128609` | `0.214737` | `0.200055` | **Odd HCN** ($M=6$) |
| $9$ | $3^2$ | 3 | `0.096684` | `0.248371` | `0.234362` | **Odd HCN** ($\tau=3$) |
| $15$ | $3 \cdot 5$ | 4 | `0.074892` | `0.083562` | `0.079076` | **Odd HCN** ($M=60$) |
| $21$ | $3 \cdot 7$ | 4 | `0.073008` | `0.084604` | `0.081203` | Semiprime ($3 \cdot 7$) |
| $39$ | $3 \cdot 13$ | 4 | `0.072175` | `0.115771` | `0.115168` | Semiprime ($3 \cdot 13$) |
| $45$ | $3^2 \cdot 5$ | 6 | `0.053860` | `0.092828` | `0.090242` | **Odd HCN** ($M=180$) |
| $75$ | $3 \cdot 5^2$ | 6 | `0.053015` | `0.068749` | `0.066833` | Smooth exponent shift |
| $81$ | $3^4$ | 5 | `0.052261` | `0.130075` | `0.127070` | Prime power ($3^4$) |
| $105$ | $3 \cdot 5 \cdot 7$ | 8 | `0.040302` | `0.042859` | `0.041139` | **Odd HCN** ($M=840$) |
| $225$ | $3^2 \cdot 5^2$ | 9 | `0.033747` | `0.045789` | `0.045055` | **Odd HCN** ($\tau=9$) |
| $315$ | $3^2 \cdot 5 \cdot 7$ | 12 | `0.033436` | `0.036247` | `0.035312` | **Odd HCN** ($M=2520$) |
| $405$ | $3^4 \cdot 5$ | 10 | `0.030725` | `0.069639` | `0.068562` | Smooth exponent shift |
| $525$ | $3 \cdot 5^2 \cdot 7$ | 12 | `0.023907` | `0.065249` | `0.063629` | Smooth exponent shift |
| $675$ | $3^3 \cdot 5^2$ | 12 | `0.021914` | `0.050665` | `0.050319` | Smooth exponent shift |
| $1\,575$ | $3^2 \cdot 5^2 \cdot 7$ | 18 | `0.019118` | `0.026909` | `0.026521` | **Odd HCN** ($M=25200$) |
| $2\,475$ | $3^2 \cdot 5^2 \cdot 11$ | 18 | `0.018594` | `0.031920` | `0.031530` | Smooth core $\times 11$ |
| $3\,465$ | $3^2 \cdot 5 \cdot 7 \cdot 11$ | 24 | `0.018516` | `0.018792` | `0.018272` | **Odd HCN** ($M=55440$) |
| $4\,725$ | $3^3 \cdot 5^2 \cdot 7$ | 24 | `0.014053` | `0.023510` | `0.023116` | Smooth exponent shift |
| $7\,425$ | $3^3 \cdot 5^2 \cdot 11$ | 24 | `0.012585` | `0.029346` | `0.029429` | Smooth core $\times 11$ |
| $17\,325$ | $3^2 \cdot 5^2 \cdot 7 \cdot 11$ | 36 | `0.011861` | `0.017643` | `0.017459` | **Odd HCN** ($M=277200$) |
| $29\,925$ | $3^2 \cdot 5^2 \cdot 7 \cdot 19$ | 36 | `0.011350` | `0.013994` | `0.013934` | Smooth core $\times 19$ |
| $33\,075$ | $3^3 \cdot 5^2 \cdot 7^2$ | 36 | `0.010257` | `0.021333` | `0.020955` | Smooth exponent shift |
| $51\,975$ | $3^3 \cdot 5^2 \cdot 7 \cdot 11$ | 48 | `0.008389` | `0.021439` | `0.021365` | Smooth core $\times 11$ |
| $96\,525$ | $3^3 \cdot 5^2 \cdot 11 \cdot 13$ | 48 | `0.008363` | `0.013555` | `0.013635` | Smooth core $\times 11 \cdot 13$ |
| $126\,225$ | $3^3 \cdot 5^2 \cdot 11 \cdot 17$ | 48 | `0.007979` | `0.009420` | `0.009535` | Smooth core $\times 11 \cdot 17$ |
| $141\,075$ | $3^3 \cdot 5^2 \cdot 11 \cdot 19$ | 48 | `0.007886` | `0.030283` | `0.030246` | Smooth core $\times 11 \cdot 19$ |

### 6.3 Structural Interpretation and Open Problem

Tables 5 and 5B clarify two distinct mechanisms:
1. **Threshold Optimality of Odd HCNs:** Because any even multiple $2^{a_2} M_{\text{odd}}$ has the exact same reduced divisor measure as $M_{\text{odd}}$ (Theorem 3.1) at a larger integer value, every unrestricted record holder is necessarily odd (or first achieved at its odd kernel). Among odd integers, an odd HCN $M_{\text{odd}}$ is the smallest odd integer unlocking $K = \tau(M_{\text{odd}})$ divisors while distributing prime exponents across small odd primes $3, 5, 7, 11$ without large single-prime gaps. Within the immediate threshold window $n \le 2 M_{\text{odd}}$ at fixed $K$, $M_{\text{odd}}$ is the `#1` absolute minimizer on $\mathcal{C}_2$ for $K \in \{4, 8, 12, 16, 20, 24\}$.
2. **Interleaved Refinements at $X \gg M_{\text{odd}}$:** When $K$ is held fixed and $X$ increases, integers of the form $r = m_{\text{smooth}} \cdot p$ or higher powers of $3$ (which has $\log_2 3 \approx 1.58496$, close to the golden conjugate) overtake the HCN by shifting a copy of the smooth sub-lattice into the largest gaps of $m_{\text{smooth}}$.

> **Open Problem 6.1 (Asymptotic Lower Envelope of $W_1$ and Gap Between Single-Harmonic and Empirical Exponents).**  
> Theorem 3.5 establishes unconditionally that $K \cdot W_1(\mathbb{S}^1) \ge K^{\delta/\ln 2 - o(1)}$ with $\delta/\ln 2 \ge 0.00281$ along primorials and HCNs using a single harmonic $m \le 32$, whereas the empirical regression across finite HCNs (Section 4.4) follows $K \cdot W_1 \propto K^{0.25}$ due to the root-mean-square superposition of harmonics $m \lesssim \sqrt{K}$ in the Parseval sum of Theorem 3.3. Closing the gap between the single-harmonic lower bound exponent $\delta/\ln 2$ and the multi-harmonic $L^2$ exponent $\approx 0.25$ remains an open problem in analytic number theory.

---

## 7. Speculative Physical Hypothesis: Effective Disformal Boundary Filtering

> **Reader Advisory:** Sections 1–6 establish verified mathematical results in number theory and optimal transport. The present section formulates a **speculative physical hypothesis** motivated by mechanical and optomechanical resonator isolation. No first-principles derivation connecting integer divisor sets to gravitational field equations is claimed.

### 7.1 Effective Action and Disformal Coupling
In the conceptual framework of the **Harmonic Tidal Damper**, we consider an interior test domain $\Omega$ coupled to an effective Jordan–Bekenstein metric (Bekenstein 1993):
$$\tilde{g}_{\mu\nu} = A^2(\tau) g_{\mu\nu} + B(\tau) \nabla_\mu \tau \nabla_\nu \tau$$
where $g_{\mu\nu}$ is the background spacetime metric and $\tau$ is an auxiliary scalar field governed on each spatial slice $\Sigma_t$ by an elliptic boundary-value problem with convex potential $V(\tau) \ge 0$.

### 7.2 Physical Scope and Explicit Definition of $M$
To avoid ambiguity regarding what is mathematical identity versus physical conjecture:
1. **Unmodified Background Curvature:** The spacetime Riemann tensor $R^\mu{}_{\nu\alpha\beta}[g]$ is not altered or shielded. Center-of-mass kinematics obeys $F = ma$ and the Equivalence Principle ($a_{\text{int}} = a_{\text{ext}}$).
2. **Dirichlet Homogenization Identity:** For a harmonic scalar field satisfying $\Delta\tau = 0$ in $\Omega$ with constant boundary condition $\left.\tau\right|_{\partial\Omega} = \tau_0$, the maximum principle implies $\tau(\mathbf{x}) \equiv \tau_0$ and $\nabla_i\nabla_j\tau_0 \equiv 0$ in $\Omega$. This is a standard elliptic PDE identity (Evans 2010), not a standalone physical isolation proof.
3. **Conjectured Physical Bridge for $M$:** Unlike a bare two-mirror Fabry–Pérot cavity (whose longitudinal modes are uniformly spaced at $n \cdot \text{FSR}$), we consider a **driven multi-tone acoustic/piezoelectric metamaterial boundary** (or electro-optic frequency-comb modulator) synthesized specifically with harmonic drive ratios $\{f_d = d \cdot f_0 : d \in D(M)\}$ for a chosen tuning integer $M$.
4. **Falsifiable Prediction:** We conjecture that driving the boundary transducer array with an HCN divisor comb ($M = 55\,440$, $K = 24$ octave-folded modes) distributes acoustic impedance gradients across octave bands more uniformly than a sparse or random divisor comb of equal mode count $K$, reducing differential mechanical strain transfer $|\Delta\epsilon_{ij}|$ between two interior reference accelerometers under broadband external vibration ($10\text{ Hz}–10\text{ kHz}$). If no statistically significant reduction in differential strain transfer is observed relative to a random $K$-tone drive, this physical conjecture is falsified while leaving the mathematical results of Sections 1–6 intact.
5. **Conservation Compliance:** The scalar energy-momentum tensor satisfies $\text{NEC} \ge 0$ and $\text{WEC} \ge 0$, and Noether's theorem enforces identically zero net anomalous thrust ($F_{\text{spurious}} \equiv 0.00\text{ nN}$).

---

## 8. Conclusion

This monograph (v3.5) establishes:
1. **Exact Closed-Form and Spectral Bounds (Theorems 3.2 & 3.3):** The minimum $W_1$ distance for any $K$-atom uniform divisor measure on $\mathcal{C}_2$ is $\frac{\tanh(\ln 2 / (4K))}{\ln 2} = \frac{1}{4K} - O(K^{-3})$, and the circular distance $W_1(\mathbb{S}^1)$ is bounded explicitly from below and above via the Dirichlet-kernel factorization $|\hat{\nu}_M(m)| = \frac{1}{K}\prod_{j=1}^r D_{a_j}(m\alpha_j)$.
2. **Asymptotic Divergence for Primorials and HCNs vs. Dyadic Counterexample (Proposition 3.4 & Theorem 3.5):** While engineered square-free integers with $p_j \approx 2^{k_j + 2^{-j}}$ maintain $K \cdot W_1(\mathbb{S}^1) = 1/4$, Wintner's logarithmic Prime Number Theorem density $\rho_u(s) = (2\ln 2)\,2^{-\{u-s\}}$ forces $K \cdot W_1(\mathbb{S}^1) \ge K^{\delta/\ln 2 - o(1)} \to \infty$ ($\delta/\ln 2 \ge 0.00281$, exact single-harmonic limit $\approx 0.003333$) along all odd primorials and Highly Composite Numbers.
3. **Extended Power-Law Decay:** Across all $42$ distinct odd HCN kernels in OEIS A002182 ($K \le 1440$), $W_1$ decays empirically as $0.228 \, K^{-0.751}$ ($R^2 = 0.963$).
4. **Exhaustive Multi-Metric Enumeration ($n \le 200\,000$):** HCNs outperform $93.6\%–98.3\%$ of equal-$K$ competitors in $[M_{\text{odd}}/10, 10M_{\text{odd}}]$, and $10$ of the $17$ odd HCNs up to $200\,000$ are global record holders across all three metrics ($\mathcal{C}_2$, $[0, 1)$, and $\mathbb{S}^1$).
5. **Falsifiable Physical Hypothesis:** The disformal boundary strain-filter hypothesis is clearly separated from the proved mathematical theorems and equipped with an explicit multi-tone metamaterial falsification test.

---

## References

1. Ramanujan, S. (1915). *Highly Composite Numbers*. Proceedings of the London Mathematical Society, s2-14(1), 347–409.
2. Wintner, A. (1935). *On the cyclical distribution of the logarithms of the prime numbers*. Quarterly Journal of Mathematics, os-6(1), 65–68.
3. Alaoglu, L., & Erdős, P. (1944). *On highly composite and similar numbers*. Transactions of the American Mathematical Society, 56(3), 448–469.
4. Erdős, P. (1948). *On the density of some sequences of integers*. Bulletin of the American Mathematical Society, 54(8), 685–692.
5. Hooley, C. (1979). *On a new technique and its applications to the theory of numbers*. Proceedings of the London Mathematical Society, s3-38(1), 115–151.
6. Maier, H., & Tenenbaum, G. (1984). *On the set of divisors of an integer*. Inventiones Mathematicae, 76(1), 121–128.
7. Hall, R. R., & Tenenbaum, G. (1988). *Divisors*. Cambridge Tracts in Mathematics, Vol. 90, Cambridge University Press.
8. Kuipers, L., & Niederreiter, H. (1974). *Uniform Distribution of Sequences*. Pure and Applied Mathematics, Wiley-Interscience.
9. Villani, C. (2009). *Optimal Transport: Old and New*. Grundlehren der mathematischen Wissenschaften, Vol. 338, Springer-Verlag.
10. Evans, L. C. (2010). *Partial Differential Equations* (2nd ed.). Graduate Studies in Mathematics, Vol. 19, American Mathematical Society.
11. Bekenstein, J. D. (1993). *The relation between relativistic and nonrelativistic gravitation*. Physical Review D, 48(8), 3641–3655.
12. Fernandes, L. B. (2026). *The Modular Rotation Algebra: Scale-Invariant Measures and Wasserstein Convergence*. Zenodo Archive, DOI: [10.5281/zenodo.22779943](https://doi.org/10.5281/zenodo.22779943).
13. Berger, A., & Xu, Y. (2019). *Asymptotic optimal quantization of Benford's law*. Journal of Mathematical Analysis and Applications, 477(1), 748–777.
14. Berger, A., Hill, T. P., & Morrison, K. E. (2008). *Scale-invariance and distributions of first significant digits*. Journal of Theoretical Probability, 21(1), 97–117.
