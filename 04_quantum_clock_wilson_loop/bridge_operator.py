"""
Implementação do Operador Ponte B(H) e do Funcional de Memória Causal Gamma(H).
Projeto Ômega — Paper 3B.
"""

import numpy as np
from typing import Dict, Any, Tuple
try:
    from .constants import H0_SI, HBAR_OMEGA
except ImportError:
    from constants import H0_SI, HBAR_OMEGA


class BridgeOperator:
    """
    Operador Ponte B(H) = exp(i * Gamma(H) / hbar_Omega).
    Homomorfismo unitário do monoide de históricos orbitais para o grupo de Lie compacto U(1).

    Nota Metodológica sobre Unidades e Parametrização:
    ---------------------------------------------------
    1. No tratado formal, o funcional de memória é formulado sobre acelerações lineares a(t):
          [Gamma] = [int a(t)^2 dt] = [L]^2 [T]^-3
       com a escala de ação do vácuo informacional hbar_Omega definida dimensionalmente como:
          [hbar_Omega] = c^2 * H_0  ([L]^2 [T]^-3)
       garantindo que a fase Gamma / hbar_Omega seja estritamente adimensional.

    2. Na implementação computacional, utiliza-se a parametrização em frequência angular
       orbital instantânea omega(t) = v(t) / r(t), com dimensão [T]^-1, de modo que:
          omega^2 tem dimensão [T]^-2 e int omega^2 dt tem dimensão [T]^-1.
       Dividindo pela taxa de relaxação cosmológica H_0 ([T]^-1), a razão (omega^2 / H_0)
       já é intrinsecamente adimensionalizada na métrica do grande círculo do horizonte.

    3. Isomorfismo Físico no Horizonte de Cauchy:
       Para uma órbita circular assintótica no raio do horizonte aparente (r = R_H = c / H_0):
          a = omega * c  ==>  a^2 / (c^2 * H_0) = (omega^2 * c^2) / (c^2 * H_0) = omega^2 / H_0.
       Portanto, a representação em velocidade angular orbital omega adotada no código é
       rigorosamente isomórfica à formulação em aceleração linear a(t) com a escala dimensional
       c^2 implicitamente normalizada pela geometria do horizonte de Cauchy.
    """

    def __init__(self, h0: float = H0_SI, hbar_omega: float = HBAR_OMEGA):
        self.h0 = h0
        self.hbar_omega = hbar_omega

    def memory_functional(self, t_arr: np.ndarray, omega_sq_arr: np.ndarray) -> np.ndarray:
        """
        Calcula o funcional de memória Gamma(H_t) para uma série temporal:
        Gamma(H_t) = int_0^t exp(-H0 * (t - s)) * ||omega(s)||^2 ds
        """
        n = len(t_arr)
        gamma = np.zeros(n, dtype=np.float64)

        if n <= 1:
            return gamma

        # Integração causal via convolução trapezoidal com decaimento exponencial
        for i in range(1, n):
            dt = t_arr[i] - t_arr[i - 1]
            decay = np.exp(-self.h0 * dt)
            trap = 0.5 * (omega_sq_arr[i - 1] * decay + omega_sq_arr[i]) * dt
            gamma[i] = gamma[i - 1] * decay + trap

        return gamma

    def evaluate_bridge(self, gamma_val: float) -> complex:
        """
        Retorna o número complexo unitário B(H) = exp(i * Gamma / hbar_Omega).
        """
        phase = gamma_val / self.hbar_omega
        return np.exp(1j * phase)

    def analyze_two_halves(self, period_s: float, omega_val: float) -> Dict[str, Any]:
        """
        Analisa a bipartição da revolução orbital em duas metades (H1 e H2):
        H1: t in [0, T/2]
        H2: t in [T/2, T]
        Retorna as fases e a holonomia residual Delta phi_hol.
        """
        omega_sq = omega_val**2
        t_half = period_s / 2.0

        # Analítico para omega constante:
        # Gamma(H1) = (omega^2 / H0) * (1 - exp(-H0 * T/2))
        # Gamma(H_total) = (omega^2 / H0) * (1 - exp(-H0 * T))
        gamma_h1 = (omega_sq / self.h0) * (1.0 - np.exp(-self.h0 * t_half))
        gamma_total = (omega_sq / self.h0) * (1.0 - np.exp(-self.h0 * period_s))

        b_h1 = self.evaluate_bridge(gamma_h1)
        b_total = self.evaluate_bridge(gamma_total)

        # Holonomia: diferença entre o ciclo completo e a soma direta simples sem acoplamento
        # Delta Gamma = Gamma(T) - 2 * Gamma(T/2) = - (omega^2 / H0) * (1 - exp(-H0*T/2))^2
        delta_gamma_hol = gamma_total - 2.0 * gamma_h1
        delta_phi_hol = delta_gamma_hol / self.hbar_omega

        # Aproximação analítica de primeira ordem não-trivial:
        # 1 - exp(-x) ≈ x, com x = H0 * T / 2
        # Delta Gamma ≈ - (omega^2 / H0) * (H0 * T / 2)^2 = - (omega^2 * T^2 * H0) / 4
        # Para órbita completa omega * T = 2*pi:
        # Delta phi_hol ≈ - (pi^2 * H0) / hbar_Omega
        taylor_pred = -(np.pi**2 * self.h0) / self.hbar_omega

        return {
            "period_s": period_s,
            "h0_t_epsilon": self.h0 * period_s,
            "gamma_h1": gamma_h1,
            "gamma_total": gamma_total,
            "delta_gamma_hol": delta_gamma_hol,
            "b_h1": b_h1,
            "b_total": b_total,
            "unitarity_b_total": float(np.abs(b_total)),
            "delta_phi_hol_exact": float(delta_phi_hol),
            "delta_phi_hol_taylor": float(taylor_pred),
            "taylor_relative_error": float(np.abs((delta_phi_hol - taylor_pred) / delta_phi_hol))
        }
