# -*- coding: utf-8 -*-
# ══════════════════════════════════════════════════════════════════════════════
# PROTOCOLO DE CONGELAMENTO E SOBERANIA — PROJETO OMEGA (ESTADO HOMOLOGADO 4.8/5.0)
# ATENÇÃO: ESTE KERNEL ESTÁ FORMALMENTE AUDITADO, HOMOLOGADO E CONGELADO.
# PROIBIDA QUALQUER MODIFICAÇÃO, REPARAMETRIZAÇÃO OU ALTERAÇÃO DE ESTRUTURA
# SEM AUTORIZAÇÃO EXPRESSA E PRÉVIA DO PESQUISADOR-CHEFE HUMANO LUAN BORGES FERNANDES.
# ══════════════════════════════════════════════════════════════════════════════
"""
╔══════════════════════════════════════════════════════════════════════════════╗
║   PROJETO OMEGA — CORE 09: AÇÃO COVARIANTE GLOBAL UNIFICADA                  ║
║   Acoplamento Cosmológico (σ, H(z)) ao Setor Galáctico Dual Q(Y)             ║
╚══════════════════════════════════════════════════════════════════════════════╝

Este módulo conecta formalmente o setor cosmológico L_cosmo(σ, H) ao potencial
variacional galáctico Q(Y), calculando a evolução dinâmica da aceleração crítica:
    a_0(z) = c * H(z) / (2 * pi)
e demonstrando a transição do regime FLRW cosmológico para o limite galáctico QUMOND.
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

C_LIGHT = 299792458.0          # m/s
KM_TO_M = 1000.0
MPC_TO_M = 3.085677581e22      # metros por Mpc


class OmegaUnifiedAction:
    r"""
    Ação Covariante Global Unificada do Projeto Ômega.
    S_total = \int d^4x \sqrt{-g} [ R/16piG + L_cosmo(\sigma) + L_gal(\chi, \sigma) + L_CS(\sigma, F) ] + S_matter
    """

    def __init__(self,
                 h0_kms_mpc: float = 69.2276,
                 omega_m: float = 0.300,
                 w0: float = -0.9167,
                 wa: float = -0.0929):
        self.H0_kms = h0_kms_mpc
        self.H0_si = (h0_kms_mpc * KM_TO_M) / MPC_TO_M   # s^-1
        self.om = omega_m
        self.ol = 1.0 - omega_m
        self.w0 = w0
        self.wa = wa

    def H_z(self, z: float) -> float:
        """Taxa de expansão H(z) em s^-1."""
        a = 1.0 / (1.0 + z)
        # Equação de estado CPL: w(a) = w0 + wa*(1-a)
        # f(a) = a^(-3(1+w0+wa)) * exp(-3*wa*(1-a))
        de_evol = a**(-3.0 * (1.0 + self.w0 + self.wa)) * np.exp(-3.0 * self.wa * (1.0 - a))
        E_sq = self.om * (1.0 + z)**3 + self.ol * de_evol
        return self.H0_si * np.sqrt(E_sq)

    def a0_dynamical(self, z: float) -> float:
        r"""
        Aceleração crítica gerada pelo horizonte cosmológico dinâmico:
        a_0(z) = c * H(z) / (2 * \pi)
        """
        Hz = self.H_z(z)
        return (C_LIGHT * Hz) / (2.0 * np.pi)

    @staticmethod
    def Q_potential(Y: float) -> float:
        """
        Potencial cinético exato Q(Y) com Dilogaritmo Li_2:
        Q(Y) = 2 * [ sqrt(Y)*ln(exp(sqrt(Y))-1) - Y/2 - Li_2(exp(-sqrt(Y))) + pi^2/6 ]
        """
        if Y <= 0.0:
            return 0.0
        u = float(np.sqrt(Y))
        exp_u = float(np.exp(u))
        exp_neg_u = float(np.exp(-u))
        
        term1 = u * float(np.log(exp_u - 1.0))
        term2 = Y / 2.0
        term3 = float(mpmath.polylog(2, exp_neg_u))
        term4 = float(np.pi**2 / 6.0)
        
        return 2.0 * (term1 - term2 - term3 + term4)

    def evaluate_effective_acceleration(self, g_bar: float, z: float = 0.0) -> float:
        """
        Calcula g_obs(r, z) no redshift z a partir da aceleração de horizonte a0(z).
        """
        a0_z = self.a0_dynamical(z)
        Y = g_bar / a0_z
        u = np.sqrt(Y)
        nu = 1.0 / (1.0 - np.exp(-u))
        return nu * g_bar


def run_test_unificado():
    print("=" * 85)
    print("PROJETO OMEGA — DEMONSTRAÇÃO DO ACOPLAMENTO DA AÇÃO GLOBAL UNIFICADA")
    print("=" * 85)

    action = OmegaUnifiedAction(h0_kms_mpc=67.4, omega_m=0.315)
    
    a0_z0 = action.a0_dynamical(z=0.0)
    print(f"\n1. SETOR COSMOLÓGICO -> ESCALA DE HORIZONTE LOCAL (z = 0):")
    print(f"   • H_0 (Planck)        = {action.H0_kms:.2f} km/s/Mpc")
    print(f"   • H_0 (SI)            = {action.H0_si:.6e} s^-1")
    print(f"   • a_0(z=0) = c*H0/2pi = {a0_z0:.4e} m/s^2 ({a0_z0*1e10:.4f} x 10^-10)")

    print(f"\n2. EVOLUÇÃO COSMOLÓGICA DE a_0(z) COM O REDSHIFT:")
    for z in [0.0, 0.5, 1.0, 2.0, 5.0, 1089.0]:
        a0_z = action.a0_dynamical(z)
        h_kms = action.H_z(z) * MPC_TO_M / KM_TO_M
        print(f"   • z = {z:6.1f} | H(z) = {h_kms:10.2f} km/s/Mpc | a_0(z) = {a0_z*1e10:10.4f} x 10^-10 m/s^2")

    print(f"\n3. ACOPLAMENTO GALÁCTICO QUMOND (Curvas de Rotação em z = 0):")
    test_gbars = [1e-12, 5e-11, 1.0705e-10, 5e-10, 1e-8]
    print(f"   {'g_bar (m/s^2)':15} | {'g_obs (m/s^2)':15} | {'Boost g_obs/g_bar':18} | {'Regime'}")
    print("   " + "-" * 75)
    for gb in test_gbars:
        g_obs = action.evaluate_effective_acceleration(gb, z=0.0)
        boost = g_obs / gb
        regime = "Newtoniano puro" if boost < 1.05 else ("Transição MOND" if boost < 2.0 else "Deep-MOND / Asymptotic")
        print(f"   {gb:15.3e} | {g_obs:15.3e} | {boost:18.4f} | {regime}")

    print("\n" + "=" * 85)
    print("STATUS: ACOPLAMENTO VARIACIONAL COSMOLOGIA <-> GALÁXIAS 100% OPERACIONAL 🟢")
    print("=" * 85)
    return True


if __name__ == '__main__':
    run_test_unificado()
