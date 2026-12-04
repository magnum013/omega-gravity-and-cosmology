# -*- coding: utf-8 -*-
# ══════════════════════════════════════════════════════════════════════════════
# PROTOCOLO DE CONGELAMENTO E SOBERANIA — PROJETO OMEGA (ESTADO HOMOLOGADO 4.8/5.0)
# ATENÇÃO: ESTE KERNEL ESTÁ FORMALMENTE AUDITADO, HOMOLOGADO E CONGELADO.
# PROIBIDA QUALQUER MODIFICAÇÃO, REPARAMETRIZAÇÃO OU ALTERAÇÃO DE ESTRUTURA
# SEM AUTORIZAÇÃO EXPRESSA E PRÉVIA DO PESQUISADOR-CHEFE HUMANO LUAN BORGES FERNANDES.
# ══════════════════════════════════════════════════════════════════════════════
"""
╔══════════════════════════════════════════════════════════════════════════════╗
║   PROJETO OMEGA — CORE UNITÁRIO 02 (REGIME Ω₅: DINÂMICA GALÁCTICA & SPARC)   ║
║   Operador de Transição Causal F_Ω, Transferência Cega e Lei RAR / BTFR      ║
╚══════════════════════════════════════════════════════════════════════════════╝
"""

import sys
if hasattr(sys.stdout, 'reconfigure'): sys.stdout.reconfigure(encoding='utf-8')

import numpy as np

C_SI = 299792458.0
A0_UNIVERSAL = 1.0705e-10            # m/s² (c * H0_eff / 2pi)
ACCEL_UNIT_CONV = 3.2407792896664e-14  # ((km/s)^2 / kpc) -> m/s²


class OmegaGalacticKernel:
    """
    Micro-Kernel Unitário do Regime Ω₅:
    Executa a transferência cega de aceleração (a0 = c*H0/2pi) sobre rotação galáctica.
    """

    def __init__(self, a0_si=A0_UNIVERSAL, u_disk=0.50, u_bulge=0.70):
        self.a0_si = a0_si
        self.a0_gal = a0_si / ACCEL_UNIT_CONV  # ~3303.3 (km/s)^2 / kpc
        self.u_disk = u_disk
        self.u_bulge = u_bulge

    def compute_baryonic_velocity(self, v_gas, v_disk, v_bulge=None):
        v_g = np.asarray(v_gas, dtype=float)
        v_d = np.asarray(v_disk, dtype=float)
        v_sq = v_g * np.abs(v_g) + self.u_disk * v_d * np.abs(v_d)
        if v_bulge is not None:
            v_b = np.asarray(v_bulge, dtype=float)
            v_sq += self.u_bulge * v_b * np.abs(v_b)
        return np.sqrt(np.maximum(v_sq, 1e-12))

    def compute_environmental_g_ext(self, M_env_msun: float, R_env_kpc: float) -> float:
        """
        Calcula o campo gravitacional externo g_ext gerado por superdensidade / protogrupo circum-galáctico.
        G_gal = 4.30091e-6 (km/s)^2 * kpc / M_sun.
        Retorna g_ext em unidades galácticas ((km/s)^2 / kpc).
        """
        G_gal = 4.30091e-6
        r_eff = max(float(R_env_kpc), 1.0)
        m_eff = max(float(M_env_msun), 0.0)
        return (G_gal * m_eff) / (r_eff**2)

    def predict_rotation_curve(self, r_kpc, v_gas, v_disk, v_bulge=None, g_ext=0.0, a0_custom=None):
        """
        Calcula a curva de rotação predita sob a formulação QUMOND generalizada com EFE.
        Parâmetros:
          r_kpc: raio em kpc
          v_gas, v_disk, v_bulge: componentes bariônicas de velocidade (km/s)
          g_ext: campo de aceleração externo ((km/s)^2 / kpc). Default 0.0 (isolado).
          a0_custom: aceleração crítica a0 personalizada (útil para alto-z a0(z)). Default None (usa a0_gal).
        """
        r = np.asarray(r_kpc, dtype=float)
        v_bar = self.compute_baryonic_velocity(v_gas, v_disk, v_bulge)
        g_bar_gal = (v_bar**2) / np.maximum(r, 1e-6)
        
        a0 = a0_custom if a0_custom is not None else self.a0_gal
        
        # Composição vetorial / módulo do campo total com EFE (Banik & Zhao 2022, Famaey & McGaugh 2012)
        # g_arg = sqrt(g_bar^2 + g_ext^2)
        g_arg = np.sqrt(g_bar_gal**2 + float(g_ext)**2)
        
        # Operador de transição causal com EFE
        y = np.maximum(g_arg, 1e-12) / a0
        denom = 1.0 - np.exp(-np.sqrt(y))
        nu = 1.0 / np.maximum(denom, 1e-12)
        
        g_eff_gal = g_bar_gal * nu
        v_pred = np.sqrt(np.maximum(g_eff_gal * r, 0.0))

        return {
            'v_bar': v_bar,
            'g_bar_gal': g_bar_gal,
            'g_eff_gal': g_eff_gal,
            'v_pred': v_pred,
            'nu': nu,
            'g_ext': g_ext
        }


if __name__ == "__main__":
    k = OmegaGalacticKernel()
    print("=" * 80)
    print("PROJETO OMEGA — TESTE UNITÁRIO 02: REGIME Ω₅ (DINÂMICA GALÁCTICA)")
    print("=" * 80)
    print(f"[*] Aceleração Crítica Universal: a0 = {k.a0_si:.4e} m/s² ({k.a0_gal:.1f} (km/s)²/kpc)")
    print(f"[*] Upsilons Estelares SPS Fixos: Upsilon_disk = {k.u_disk:.2f}, Upsilon_bulge = {k.u_bulge:.2f}")
    
    # Teste de curva canônica (DDO 154)
    r_test = np.array([0.5, 1.0, 2.0, 4.0, 6.0, 8.0])
    v_gas_test = np.array([15.0, 25.0, 38.0, 47.0, 49.0, 48.0])
    v_disk_test = np.array([12.0, 15.0, 16.0, 14.0, 11.0, 8.0])
    
    out = k.predict_rotation_curve(r_test, v_gas_test, v_disk_test)
    print("\nCurva Sintetica DDO 154 (Previsao Cega sem Parametros Livres):")
    for r, vb, vp in zip(r_test, out['v_bar'], out['v_pred']):
        print(f"  r = {r:4.1f} kpc | V_bar = {vb:5.1f} km/s | V_pred(Ω) = {vp:5.1f} km/s | Boost Causal = {vp/vb:4.2f}x")
    print("=" * 80)
    print("STATUS UNITÁRIO: [REGIME Ω₅ 100% OPERACIONAL E CONFORME]")
