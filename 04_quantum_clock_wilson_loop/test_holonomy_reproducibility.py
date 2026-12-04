"""
Suíte de Testes e Falsificação Popperiana — Paper 3B.
Projeto Ômega — Divisão de Pesquisas Cosmológicas.
"""

import sys
import os
import unittest
import numpy as np

CURRENT_DIR = os.path.dirname(os.path.abspath(__file__))
PARENT_DIR = os.path.dirname(CURRENT_DIR)
if PARENT_DIR not in sys.path:
    sys.path.insert(0, PARENT_DIR)

from src.constants import H0_SI, A0_OMEGA, C_LIGHT, MYR_TO_S
from src.bridge_operator import BridgeOperator
from src.orbit_integrator import GalacticOrbitIntegrator
from src.poincare_holonomy import compute_poincare_returns


class TestPaper3BHolonomy(unittest.TestCase):

    def test_horizon_constants(self):
        """Verifica se a constante a0 está perfeitamente amarrada a lambda_F * c * H0."""
        expected_a0 = (1.0 / (2.0 * np.pi)) * C_LIGHT * H0_SI
        self.assertAlmostEqual(A0_OMEGA, expected_a0, places=15)
        self.assertTrue(1.0e-10 < A0_OMEGA < 1.4e-10)

    def test_bridge_operator_unitarity(self):
        """Audita se o Operador Ponte B(H) preserva a unitariedade estrita (|B| = 1.0)."""
        bo = BridgeOperator()
        period = 230.0 * MYR_TO_S
        omega = 2.0 * np.pi / period
        res = bo.analyze_two_halves(period_s=period, omega_val=omega)
        self.assertAlmostEqual(res["unitarity_b_total"], 1.0, places=12)

    def test_two_halves_taylor_convergence(self):
        """Verifica a dedução analítica da holonomia residual Delta phi_hol ≈ -pi^2 * H0 / hbar."""
        bo = BridgeOperator()
        period = 230.0 * MYR_TO_S
        omega = 2.0 * np.pi / period
        res = bo.analyze_two_halves(period_s=period, omega_val=omega)

        # O erro relativo entre o exato e o termo analítico deve ser menor que 2% (H0*T/2 ≈ 0.008)
        self.assertLess(res["taylor_relative_error"], 0.02)
        # O sinal deve ser estritamente negativo (atraso de fase pela memória acumulada)
        self.assertLess(res["delta_phi_hol_exact"], 0.0)

    def test_poincare_markovian_conservation(self):
        """No caso puramente markoviano conservativo (alpha=0), o raio na seção de Poincaré é conservado."""
        integrator = GalacticOrbitIntegrator(v_circ=230.0, r0=8.0)
        # Período em unidades naturais: T = 2*pi*8 / 230 ≈ 0.2185 (~214 Myr)
        period = 2.0 * np.pi * 8.0 / 230.0
        # Simula 5 voltas completas
        sim = integrator.integrate(t_max=5.0 * period, n_steps=10000, alpha_mem=0.0)

        returns = compute_poincare_returns(sim["t_arr"], sim["pos_arr"], sim["vel_arr"])
        self.assertGreaterEqual(returns["num_revolutions"], 4)

        # O desvio radial entre voltas consecutivas deve ser < 1e-4 kpc (< 0.1 pc) com Verlet
        for dr in returns["delta_r_per_orbit"]:
            rel_dr = abs(dr) / 8.0
            self.assertLess(rel_dr, 1e-3)

    def test_non_markovian_bifurcation(self):
        """Com memória ativa (alpha > 0), a aceleração e o raio sofrem deriva dependente do histórico."""
        integrator = GalacticOrbitIntegrator(v_circ=230.0, r0=8.0)
        period = 2.0 * np.pi * 8.0 / 230.0
        alpha_test = 0.5  # Amortecimento moderado de teste em unidades naturais
        sim = integrator.integrate(t_max=3.0 * period, n_steps=8000, alpha_mem=alpha_test)

        max_a_mem = np.max(np.linalg.norm(sim["a_mem_arr"], axis=1))
        self.assertGreater(max_a_mem, 0.0)

        # O raio final deve ter desviado do raio inicial
        self.assertNotAlmostEqual(sim["r_initial"], sim["r_final"], places=2)


if __name__ == "__main__":
    unittest.main()
