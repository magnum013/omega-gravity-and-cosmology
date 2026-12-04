# -*- coding: utf-8 -*-
# ══════════════════════════════════════════════════════════════════════════════
# PROTOCOLO DE CONGELAMENTO E SOBERANIA — PROJETO OMEGA (ESTADO HOMOLOGADO 4.8/5.0)
# ATENÇÃO: ESTE KERNEL ESTÁ FORMALMENTE AUDITADO, HOMOLOGADO E CONGELADO.
# PROIBIDA QUALQUER MODIFICAÇÃO, REPARAMETRIZAÇÃO OU ALTERAÇÃO DE ESTRUTURA
# SEM AUTORIZAÇÃO EXPRESSA E PRÉVIA DO PESQUISADOR-CHEFE HUMANO LUAN BORGES FERNANDES.
# ══════════════════════════════════════════════════════════════════════════════
"""
╔══════════════════════════════════════════════════════════════════════════════╗
║   PROJETO OMEGA — SUÍTE DE TESTES UNITÁRIOS DE TODOS OS REGIMES DE GRAVIDADE ║
║   Execução Independente de 01 a 05 na pasta core_gravidade_unificada         ║
╚══════════════════════════════════════════════════════════════════════════════╝
"""

import sys
import subprocess
import os

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

SCRIPTS = [
    ("01_solar_omega1_screening.py", "Regime Omega 1 (Sistema Solar & Triagem)"),
    ("02_gal_omega5_sparc.py", "Regime Omega 5 (Dinamica Galactica & SPARC)"),
    ("03_cluster_omega6_lensing.py", "Regime Omega 6 (Aglomerados & Lensing)"),
    ("04_cosmo_omega34_cmb.py", "Regimes Omega 3/4 (Cosmologia de Fundo & CMB)"),
    ("05_metric_omega7_structural.py", "Regime Omega 7 (Metrica d_Omega & Fidelidade)"),
    ("08_acao_variacional_qumond.py", "Acao Covariante Dual QUMOND (Dilogaritmo Li2)"),
    ("09_acao_global_unificada.py", "Acao Global Unificada (Acoplamento Cosmo <-> Galactico)"),
    ("10_llr_gdot_cassini_ppn.py", "Testes de Campo Forte (LLR dot_G/G & Cassini PPN)"),
    ("11_chameleon_screening_axion_llr.py", "Screening Chameleon & Thin-Shell (Primeiros Principios)"),
    ("12_cmb_acoustic_peaks_sigma_condensate.py", "Fisica Acustica da CMB & 3o Pico (Condensado Sigma)"),
    ("13_igm_lyman_alpha_qumond_boost.py", "Lyman-Alpha IGM & Boost Gravitacional QUMOND"),
    ("14_camb_boltzmann_cmb_pk_lyman_alpha.py", "Solver de Boltzmann CAMB (CMB D_l & Lyman-Alpha)"),
    ("15_nbody_pm_qumond_lyman_alpha.py", "Simulador N-Body QUMOND PM (Lyman-Alpha)")
]

def rodar_todos():
    current_dir = os.path.dirname(os.path.abspath(__file__))
    print("=" * 80)
    print("SUITE DE AUDITORIA UNITARIA: CORE DE GRAVIDADE UNIFICADA DO PROJETO OMEGA")
    print(f"Diretorio Soberano: {current_dir}")
    print("=" * 80)

    total = len(SCRIPTS)
    passed = 0

    for script_name, desc in SCRIPTS:
        script_path = os.path.join(current_dir, script_name)
        res = subprocess.run([sys.executable, script_path], capture_output=True, text=True, encoding='utf-8', errors='ignore')
        status = "100% PASS" if res.returncode == 0 else "FAIL"
        if res.returncode == 0:
            passed += 1
        print(f"[*] {desc:<45} : [{status}]")

    print("-" * 80)
    print(f"RESULTADO: {passed}/{total} MICRO-KERNELS UNITARIOS APROVADOS ({passed/total*100:.1f}%)")
    print("=" * 80)
    return passed == total

if __name__ == "__main__":
    ok = rodar_todos()
    sys.exit(0 if ok else 1)
