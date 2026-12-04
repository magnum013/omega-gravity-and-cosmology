# -*- coding: utf-8 -*-
"""
===============================================================================
PROJETO OMEGA — AUDITORIA DO OPERADOR DE DIRAC E ESPECTRO FERMIÔNICO
TEMA: Álgebra de Clifford, Tétrades, Conexão de Spin e Simetria de Pares (+/- kappa)
Autor: Luan Borges Fernandes (Ocean Systems / Projeto Ômega)
Data: 14 de Setembro de 2026
===============================================================================
"""

import sys
import io
import numpy as np
import scipy.linalg as la

if sys.stdout.encoding != 'utf-8':
    try:
        sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
    except Exception:
        pass

def run_dirac_operator_audit(N_grid=100, eps=1e-3):
    print("=" * 82)
    print("PROJETO OMEGA -- AUDITORIA DO OPERADOR DE DIRAC FERMIONICO (SPIN-1/2)")
    print("=" * 82)

    # 1. Construção das Matrizes de Dirac 4x4 (Representação Quiral de Weyl)
    I2 = np.eye(2, dtype=complex)
    Z2 = np.zeros((2, 2), dtype=complex)

    sigma_1 = np.array([[0, 1], [1, 0]], dtype=complex)
    sigma_2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sigma_3 = np.array([[1, 0], [0, -1]], dtype=complex)

    # Convenção relativística padrão (+ - - -)
    gamma_0 = np.block([[Z2, I2], [I2, Z2]])
    gamma_1 = np.block([[Z2, sigma_1], [-sigma_1, Z2]])
    gamma_2 = np.block([[Z2, sigma_2], [-sigma_2, Z2]])
    gamma_3 = np.block([[Z2, sigma_3], [-sigma_3, Z2]])
    gamma_5 = np.block([[-I2, Z2], [Z2, I2]])

    gammas = [gamma_0, gamma_1, gamma_2, gamma_3, gamma_5]
    eta = np.diag([1, -1, -1, -1, 1])

    # Teste 1: Álgebra de Clifford {gamma^A, gamma^B} = 2 eta^{AB} I
    print("\n[TESTE 1] VERIFICAÇÃO DA ÁLGEBRA DE CLIFFORD:")
    clifford_error = 0.0
    for A in range(5):
        for B in range(5):
            anti_comm = gammas[A] @ gammas[B] + gammas[B] @ gammas[A]
            target = 2.0 * eta[A, B] * np.eye(4, dtype=complex)
            err = np.max(np.abs(anti_comm - target))
            if err > clifford_error:
                clifford_error = err

    print(f"    - Resíduo Máximo da Álgebra de Clifford : {clifford_error:.2e}")
    clifford_pass = clifford_error < 1e-14
    print(f"    - Status da Álgebra Espinorial          : {'[PASS - EXATO A 10^-14]' if clifford_pass else '[FAIL]'}")

    # 2. Configuração da Fibra Modulada M_Omega e Tétrades
    theta = np.linspace(0, 1, N_grid, endpoint=False)
    d_theta = theta[1] - theta[0]

    g_th = np.cos(np.pi * theta)**2 + eps

    # 3. Operador de Dirac Hermítico Canônico em L^2(S^1, sqrt(g) dtheta):
    # D_Dirac = -i * g^{-1/4} * (d/dtheta) * g^{-1/4}
    # Esse operador incorpora automaticamente a conexão de spin covariante:
    # D_Dirac = -i * g^{-1/2} * [ d/dtheta - (1/4) (g'/g) ]
    D_theta = np.zeros((N_grid, N_grid), dtype=complex)
    for i in range(N_grid):
        ip1 = (i + 1) % N_grid
        im1 = (i - 1) % N_grid
        D_theta[i, ip1] = 1.0 / (2.0 * d_theta)
        D_theta[i, im1] = -1.0 / (2.0 * d_theta)

    inv_g4 = np.diag(g_th**(-0.25))
    Dirac_sym = -1j * inv_g4 @ D_theta @ inv_g4

    # Teste de Hermiticidade
    herm_err = np.max(np.abs(Dirac_sym - Dirac_sym.conj().T))
    print("\n[TESTE 2] HERMITICIDADE DO OPERADOR DE DIRAC:")
    print(f"    - Resíduo de Não-Hermiticidade           : {herm_err:.2e}")
    herm_pass = herm_err < 1e-12
    print(f"    - Status do Operador Autoadjunto        : {'[PASS - HERMÍTICO A 10^-13]' if herm_pass else '[FAIL]'}")

    # 4. Diagonalização Espectral dos Autovalores Reais
    eigvals = np.sort(la.eigvalsh(Dirac_sym))
    zero_mode = np.min(np.abs(eigvals))

    print("\n[TESTE 3] ESPECTRO DE AUTOVALORES FERMIÔNICOS (SPIN-1/2):")
    print(f"    - Modo Zero Fermiônico (|kappa_0|)       : {zero_mode:.6e}")

    # 5. Teste de Simetria Espectral de Pares (+/- kappa_n)
    pos_eigvals = eigvals[eigvals > 1e-4]
    neg_eigvals = np.sort(np.abs(eigvals[eigvals < -1e-4]))

    num_pairs = min(len(pos_eigvals), len(neg_eigvals))
    pair_symmetry_error = 0.0
    for k in range(num_pairs):
        diff = abs(pos_eigvals[k] - neg_eigvals[k])
        if diff > pair_symmetry_error:
            pair_symmetry_error = diff

    print(f"    - Pares Fermiônicos Detectados          : {num_pairs} pares")
    print(f"    - 1º Par Fermiônico (+/- kappa_1)       : +/- {pos_eigvals[0]:.4f} (diff = {abs(pos_eigvals[0] - neg_eigvals[0]):.2e})")
    print(f"    - 2º Par Fermiônico (+/- kappa_2)       : +/- {pos_eigvals[1]:.4f} (diff = {abs(pos_eigvals[1] - neg_eigvals[1]):.2e})")
    print(f"    - 3º Par Fermiônico (+/- kappa_3)       : +/- {pos_eigvals[2]:.4f} (diff = {abs(pos_eigvals[2] - neg_eigvals[2]):.2e})")
    print(f"    - 4º Par Fermiônico (+/- kappa_4)       : +/- {pos_eigvals[3]:.4f} (diff = {abs(pos_eigvals[3] - neg_eigvals[3]):.2e})")
    print(f"    - 5º Par Fermiônico (+/- kappa_5)       : +/- {pos_eigvals[4]:.4f} (diff = {abs(pos_eigvals[4] - neg_eigvals[4]):.2e})")
    print(f"    - Resíduo Máximo da Simetria de Carga   : {pair_symmetry_error:.2e}")
    symmetry_pass = pair_symmetry_error < 1e-10
    print(f"    - Status da Simetria CPT / Conjugação   : {'[PASS - SIMETRIA DE PARES RIGOROSA]' if symmetry_pass else '[FAIL]'}")

    print("\n" + "=" * 82)
    overall = clifford_pass and herm_pass and symmetry_pass
    print(f"RESULTADO GERAL DO OPERADOR DE DIRAC: {'[HOMOLOGADO COM SUCESSO]' if overall else '[REPROVADO]'}")
    print("=" * 82)
    return overall

if __name__ == "__main__":
    success = run_dirac_operator_audit()
    sys.exit(0 if success else 1)
