# -*- coding: utf-8 -*-
"""
OMEGA PROJECT: QUMOND DUAL ACTION & VARIATIONAL KERNEL VERIFICATION
Author: Luan Borges Fernandes (Omega Project / Ocean Systems)
License: CC-BY-NC 4.0 International (Commercial Rights Reserved)
Zenodo Permanent DOI: 10.5281/zenodo.22695598

Description:
This module verifies the analytical closed-form kinetic action potential Q(Y)
based on the Spence Dilogarithm Li_2(z). It confirms that the Euler-Lagrange
equations of the dual covariant scalar action strictly reproduce the RAR
interpolation function under the canonical Milgrom (2010) convention:
    nu(Y) = dQ/dY = 1 / (1 - exp(-sqrt(2*Y)))
where Y = |\\nabla\\chi|^2 / (2 a_0^2), with u = sqrt(2*Y) = |\\nabla\\chi| / a_0.
"""

import sys
import io
import numpy as np
import mpmath

if sys.stdout.encoding != 'utf-8':
    try:
        sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
    except Exception:
        pass


class OmegaQUMONDAction:
    """
    Representação da Ação Covariante Dual de QUMOND para o Projeto Ômega.
    
    Ação Galáctica (Convenção Canônica de Milgrom 2010):
      S = \\int d^4x \\sqrt{-g} [ R/(16\\pi G) - 1/(8\\pi G) \\nabla\\Phi \\cdot \\nabla\\chi + a0^2/(8\\pi G) Q(Y) ]
      onde Y = |\\nabla\\chi|^2 / (2 a0^2).
      
    Função de resposta da RAR:
      nu(Y) = 1 / (1 - exp(-sqrt(2Y))) = 1 / (1 - exp(-|\\nabla\\chi|/a0))
    """

    @staticmethod
    def polylog2(z: float) -> float:
        """Dilogaritmo Li_2(z) de alta precisão."""
        if z <= 0.0:
            return 0.0
        return float(mpmath.polylog(2, z))

    @classmethod
    def Q_potential(cls, Y: float) -> float:
        """
        Potencial cinético analítico fechado Q(Y) consistente com Y = |\\nabla\\chi|^2 / (2 a0^2):
        Q(Y) = u * ln(exp(u) - 1) - Y - Li_2(exp(-u)) + pi^2/6
        onde u = sqrt(2*Y) = |\\nabla\\chi| / a0.
        
        Garante exatamente: dQ/dY = 1 / (1 - exp(-sqrt(2*Y))).
        """
        if Y <= 0.0:
            return 0.0
        u = np.sqrt(2.0 * Y)
        exp_u = np.exp(u)
        exp_neg_u = np.exp(-u)
        
        term1 = u * np.log(exp_u - 1.0)
        term2 = Y
        term3 = cls.polylog2(exp_neg_u)
        term4 = np.pi**2 / 6.0
        
        return (term1 - term2 - term3 + term4)

    @staticmethod
    def nu_response(Y: float) -> float:
        """
        Função de amplificação variacional nu(Y) = dQ/dY:
        nu(Y) = 1 / (1 - exp(-sqrt(2*Y)))
        """
        if Y <= 0.0:
            return 1e12
        u = np.sqrt(2.0 * Y)
        return 1.0 / (1.0 - np.exp(-u))

    @classmethod
    def verify_variational_derivative(cls, Y_val: float, h_rel: float = 1e-7) -> dict:
        """
        Verifica numericamente que dQ/dY coincide identicamente com nu(Y).
        """
        Y_mp = mpmath.mpf(Y_val)
        h = Y_mp * h_rel
        
        # Derivada numérica central
        Q_plus = cls.Q_potential(float(Y_mp + h))
        Q_minus = cls.Q_potential(float(Y_mp - h))
        dQ_dY_num = (Q_plus - Q_minus) / float(2 * h)
        
        nu_ana = cls.nu_response(float(Y_mp))
        rel_diff = abs(dQ_dY_num - nu_ana) / nu_ana
        
        return {
            'Y': Y_val,
            'dQ_dY_num': dQ_dY_num,
            'nu_analytical': nu_ana,
            'relative_error': rel_diff,
            'is_pass': rel_diff < 1e-5
        }


def run_test_variacional():
    print("=" * 80)
    print("TESTE UNITÁRIO: AÇÃO COVARIANTE DUAL QUMOND (DILOGARITMO Li2)")
    print("=" * 80)
    
    test_points = [1e-4, 1e-2, 0.1, 0.464, 1.0, 5.0, 10.0, 100.0, 1000.0]
    all_pass = True
    
    for y in test_points:
        res = OmegaQUMONDAction.verify_variational_derivative(y)
        status = "PASS 🟢" if res['is_pass'] else "FAIL 🔴"
        if not res['is_pass']:
            all_pass = False
        print(f"Y = {res['Y']:10.4f} | dQ/dY = {res['dQ_dY_num']:12.6f} | nu(Y) = {res['nu_analytical']:12.6f} | Err: {res['relative_error']:.2e} | [{status}]")
        
    print("-" * 80)
    if all_pass:
        print("RESULTADO: 100% PASS — Equações de Euler-Lagrange da Ação coincidem com o Kernel Omega.")
    else:
        print("RESULTADO: Houve falhas na convergência variacional.")
    print("=" * 80)
    return all_pass


if __name__ == '__main__':
    run_test_variacional()
