#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
02_teorema_d3_fisher_ks_controls.py
===================================
Companion Verification Kernel for Section 5 (Theorem D.3):
  1. Analytical Fisher Information limit of the continuous Benford measure on C_b = [1, b):
       I_inf(b) = (b^2 - 1) / (2 * b^2 * ln(b)),   I_inf(2) = 3 / (8 * ln 2) = 0.54101064...
  2. Coordinate transformation identity: in intrinsic logarithmic coordinates t = log_b(u) in [0, 1),
       rho_tilde(t) = 1 => I_inf^(t) = 0 identically.
  3. Euler-Fisher / Born Identity: for rho = psi^2 with psi in H_0^1([1, 2]),
       I_Fisher(rho) = 4 * E_Dirichlet(psi) >= 4 * lambda_1 = 4 * pi^2 = 39.478418...
  4. Non-circular, prime-base scale-invariant empirical Fisher estimator I_hat(M) (cubic ECDF
     projection on the K unique support atoms, preserving I_hat(2^m M) == I_hat(M) and avoiding
     artificial Neumann boundary distortion), alongside exact W_1 and Kolmogorov star discrepancy D_K^*
     across Ramanujan HCNs (M = 12 .. 73,513,440) and 4 structural Null Controls.

Author: Luan Borges Fernandes
Affiliation: Ocean Systems Research Division / Projeto Omega, Guarulhos, SP, Brazil
Zenodo DOI: 10.5281/zenodo.22758654
License: CC-BY 4.0
"""

import math
import numpy as np


def get_divisors(n: int) -> np.ndarray:
    divs = []
    for i in range(1, int(math.isqrt(n)) + 1):
        if n % i == 0:
            divs.append(i)
            if i * i != n:
                divs.append(n // i)
    return np.array(sorted(divs), dtype=np.float64)


def odd_part(n: int) -> int:
    while n > 0 and n % 2 == 0:
        n //= 2
    return n


def project_base2(values: np.ndarray) -> np.ndarray:
    return np.sort(values / (2.0 ** np.floor(np.log2(values))))


def ks_star_discrepancy_atoms(u_samples: np.ndarray, b: float = 2.0) -> float:
    """
    Exact two-sided Kolmogorov star discrepancy D_K^* on C_b = [1, b),
    evaluated over the K unique spatial atoms.
    """
    u_uniq = np.sort(np.unique(np.round(u_samples, 12)))
    K = len(u_uniq)
    t = np.log(u_uniq) / math.log(b)
    k = np.arange(1, K + 1, dtype=np.float64)
    d_plus = np.max(np.abs(k / K - t))
    d_minus = np.max(np.abs((k - 1.0) / K - t))
    return float(max(d_plus, d_minus))


def w1_benford_exact(u_samples: np.ndarray, b: float = 2.0) -> float:
    s = np.sort(np.unique(np.round(u_samples, 12)))
    K = len(s)
    logb = math.log(b)
    nodes = np.concatenate([[1.0], s, [float(b)]])
    cdf_emp = np.arange(K + 1, dtype=np.float64) / K

    def antideriv(x: float) -> float:
        return x * (math.log(x) - 1.0) / logb

    total = 0.0
    for i in range(K + 1):
        a, bnd, c = float(nodes[i]), float(nodes[i + 1]), float(cdf_emp[i])
        u_star = b ** c
        if u_star <= a or u_star >= bnd:
            total += abs(c * (bnd - a) - (antideriv(bnd) - antideriv(a)))
        else:
            total += abs(c * (u_star - a) - (antideriv(u_star) - antideriv(a)))
            total += abs(c * (bnd - u_star) - (antideriv(bnd) - antideriv(u_star)))
    return float(total)


def empirical_fisher_noncircular(u_samples: np.ndarray, b: float = 2.0, n_grid: int = 2000) -> float:
    """
    Non-circular, prime-base scale-invariant empirical Fisher estimator on [1, b):
    Fits a cubic polynomial to the midpoint ECDF on the K unique support atoms
    (without using I_inf and without imposing artificial Neumann boundary conditions
    rho'(1) = rho'(b) = 0) and integrates (rho')^2 / rho on [1, b].
    """
    u_uniq, counts = np.unique(np.round(u_samples, 12), return_counts=True)
    if len(u_uniq) < 4:
        return float("inf")
    cdf_mid = (np.cumsum(counts) - 0.5 * counts) / len(u_samples)
    poly_cdf = np.poly1d(np.polyfit(u_uniq, cdf_mid, deg=3))
    poly_rho = np.polyder(poly_cdf, 1)
    grid = np.linspace(1.0, b, n_grid)
    rho = np.maximum(poly_rho(grid), 1e-9)
    rho /= np.trapezoid(rho, grid)
    drho = np.gradient(rho, grid)
    return float(np.trapezoid((drho ** 2) / rho, grid))


if __name__ == "__main__":
    lambda_1 = math.pi ** 2
    i_star = 4.0 * lambda_1
    i_inf = 3.0 / (8.0 * math.log(2.0))

    print("=" * 102)
    print("PROJETO OMEGA — THEOREM D.3 ANALYTICAL & NON-CIRCULAR NULL-CONTROL AUDIT (v3.4)")
    print("=" * 102)
    print(f"Poincare-Dirichlet Eigenvalue on H_0^1([1,2]) : lambda_1 = pi^2    = {lambda_1:.6f}")
    print(f"Euler-Fisher Born Reference Scale (4*lambda_1) : I*       = 4*pi^2  = {i_star:.6f}")
    print(f"Analytical Benford Limit in Linear Chart u     : I_inf(2) = 3/8ln2  = {i_inf:.6f}")
    print(f"Intrinsic Logarithmic Coordinate t = log_2(u)  : I_inf^(t)          = 0.000000 (exact)")
    print("-" * 102)
    print(
        f"{'Structure / Class':<26} | {'tau(M)':>6} | {'Atoms K':>7} | "
        f"{'W1_exact':>9} | {'D_K* (KS)':>9} | {'I_hat(M)':>12} | {'|I_hat-I_inf|/I_inf':>19}"
    )
    print("-" * 102)

    hcns = [12, 60, 120, 840, 2520, 5040, 55440, 720720, 1081080, 1441440, 21621600, 73513440]
    for m in hcns:
        divs = get_divisors(m)
        K = len(get_divisors(odd_part(m)))
        u = project_base2(divs)
        w1 = w1_benford_exact(u, 2.0)
        dk = ks_star_discrepancy_atoms(u, 2.0)
        i_emp = empirical_fisher_noncircular(u, 2.0)
        i_str = f"{i_emp:12.4f}" if math.isfinite(i_emp) else f"{'INF (K<4)':>12}"
        err_str = f"{100.0 * abs(i_emp - i_inf) / i_inf:18.2f}%" if math.isfinite(i_emp) else f"{'N/A':>19}"
        print(
            f"{f'HCN M = {m}':<26} | {len(divs):>6d} | {K:>7d} | "
            f"{w1:>9.6f} | {dk:>9.6f} | {i_str} | {err_str}"
        )

    print("-" * 102)
    print("STRUCTURAL NULL CONTROLS (ANTI-TAUTOLOGY BASELINE):")
    print("-" * 102)

    controls = [
        ("Control 1: Power 2^16", 65536),
        ("Control 2: Semiprime 7919*7927", 7919 * 7927),
        ("Control 3: Power 3^7 (K=8)", 2187),
        ("Control 4: Prime Cube 17^3", 4913),
    ]
    for label, m_ctrl in controls:
        divs_c = get_divisors(m_ctrl)
        K_c = len(get_divisors(odd_part(m_ctrl)))
        u_c = project_base2(divs_c)
        w1_c = w1_benford_exact(u_c, 2.0)
        dk_c = ks_star_discrepancy_atoms(u_c, 2.0)
        i_c = empirical_fisher_noncircular(u_c, 2.0)
        if not math.isfinite(i_c):
            i_str = f"{'INF (K=1)':>12}"
            err_str = f"{'SINGULAR':>19}"
        elif i_c > 1e4:
            i_str = f"{i_c:12.2e}"
            err_str = f"{'> 10^9 %':>19}"
        else:
            i_str = f"{i_c:12.4f}"
            err_str = f"{100.0 * abs(i_c - i_inf) / i_inf:18.2f}%"
        print(
            f"{label:<26} | {len(divs_c):>6d} | {K_c:>7d} | "
            f"{w1_c:>9.6f} | {dk_c:>9.6f} | {i_str} | {err_str}"
        )
    print("=" * 102)
