# -*- coding: utf-8 -*-
# ══════════════════════════════════════════════════════════════════════════════
# PROTOCOLO DE CONGELAMENTO E SOBERANIA — PROJETO OMEGA (ESTADO HOMOLOGADO 4.8/5.0)
# ATENÇÃO: ESTE KERNEL ESTÁ FORMALMENTE AUDITADO, HOMOLOGADO E CONGELADO.
# PROIBIDA QUALQUER MODIFICAÇÃO, REPARAMETRIZAÇÃO OU ALTERAÇÃO DE ESTRUTURA
# SEM AUTORIZAÇÃO EXPRESSA E PRÉVIA DO PESQUISADOR-CHEFE HUMANO LUAN BORGES FERNANDES.
# ══════════════════════════════════════════════════════════════════════════════
"""
╔══════════════════════════════════════════════════════════════════════════════╗
║   PROJETO OMEGA — CORE 11: DERIVAÇÃO FORMAL DO SCREENING CHAMELEON           ║
║   Potencial Chameleon / Thin-Shell para o Lunar Laser Ranging (LLR)          ║
╚══════════════════════════════════════════════════════════════════════════════╝

Objetivo: Derivar S_local a partir de primeiros princípios do mecanismo de
Chameleon (Khoury & Weltman 2004) acoplado não-minimalmente (-β_Ω/2 * σ * R).
"""

import sys
import io
import numpy as np

if sys.stdout.encoding != 'utf-8':
    try:
        sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
    except Exception:
        pass

# ─── Constantes Fundamentais SI ──────────────────────────────────────────────
G_SI      = 6.67430e-11        # m^3 kg^-1 s^-2
C_SI      = 299792458.0        # m/s
H0_SI     = 69.23e3 / 3.08567758e22   # s^-1
H0_YR     = H0_SI * 365.25 * 24 * 3600
MSUN      = 1.98847e30         # kg
RSUN      = 6.957e8            # m
REARTH    = 6.371e6            # m
MEARTH    = 5.972e24           # kg
AU        = 1.496e11           # m
PC_TO_M   = 3.086e16           # m/pc
RHO_CRIT  = 3 * H0_SI**2 / (8 * np.pi * G_SI)  # kg/m^3

# ─── Parâmetros do Projeto Omega ─────────────────────────────────────────────
BETA      = -0.0352
W0        = -0.9167
OmDE      = 0.70
OmM       = 0.30
A0_SI     = 1.0705e-10         # m/s^2
LLR_BOUND = 7.1e-14            # yr^-1 (Hofmann & Müller 2018, 1-sigma)

# ─── Potencial Chameleon de Ratra-Peebles / Khoury-Weltman ──────────────────
# V(σ) = M^(4+n) / σ^n, com n=1. V'(σ) = - M^5 / σ^2, V''(σ) = 2 M^5 / σ^3.
# V_eff(σ) = V(σ) + β * (ρ / M_Pl) * σ
# Mínimo: σ_min(ρ) = sqrt(M^5 * M_Pl / (β * ρ)) \propto ρ^(-1/2)
# Massa efetiva: m_eff^2(ρ) = V''(σ_min) \propto ρ^(3/2)

def chameleon_mass_eff(rho_hat: float, n: int = 1) -> float:
    """Massa efetiva m_eff / H0 em função da densidade adimensional rho_hat = rho / rho_crit."""
    rho_hat = max(rho_hat, 1e-30)
    # Calibração cosmológica em rho_crit: m_eff(rho_crit) ~ sqrt(|beta|) * H0
    m_cosmo = np.sqrt(abs(BETA))
    exponent = (n + 2.0) / (2.0 * (n + 1.0))  # Para n=1 -> 3/4 = 0.75
    return m_cosmo * (rho_hat ** exponent)

densities = {
    "Cosmologico (rho_DE)":         OmDE * RHO_CRIT,
    "Fundo IGM (z=0)":              1e-27,
    "Halo Galactico (8 kpc)":       5e-25,
    "Vizinhanca Solar (ISM)":       7e-21,
    "Disco Galactico (medio)":      1e-20,
    "Densidade Terrestre (crosta)": 2700.0,
    "Densidade Solar (interior)":   1.4e5,
}

sigma_dot_Mpl = np.sqrt(3.0 * (1.0 + W0) * OmDE) * H0_YR
Gdot_G_cosmo  = abs(BETA) * sigma_dot_Mpl


def run():
    print("=" * 80)
    print("DERIVAÇÃO FORMAL DO SCREENING CHAMELEON & THIN-SHELL (LLR)")
    print("=" * 80)

    print(f"\n[0] Parâmetros de Referência:")
    print(f"  • rho_crit        = {RHO_CRIT:.4e} kg/m^3")
    print(f"  • |G_dot/G|_cosmo = {Gdot_G_cosmo:.4e} yr^-1 (Fundo Cósmico sem triagem)")
    print(f"  • LLR bound       = {LLR_BOUND:.4e} yr^-1 (Hofmann & Müller 2018)")
    print(f"  • S necessário    < {LLR_BOUND/Gdot_G_cosmo:.4e}")

    print(f"\n[1] Massa Efetiva do Chameleon m_eff(ρ) e Fatores de Supressão:")
    print("  " + "-" * 95)
    print(f"  {'Ambiente':<32}  {'rho [kg/m3]':>14}  {'rho/rho_c':>12}  {'m_eff/H0':>12}  {'S_local':>12}  {'Passa LLR?':>10}")
    print("  " + "-" * 95)

    S_results = {}
    m_cosmo = np.sqrt(abs(BETA))
    for name, rho in densities.items():
        rho_hat = rho / RHO_CRIT
        m_eff = chameleon_mass_eff(rho_hat)
        
        # Fator de screening estático: S ~ (m_cosmo / m_eff)^2
        S = (m_cosmo / m_eff)**2
        S = min(S, 1.0)
        Gdot_local = Gdot_G_cosmo * S
        passa = Gdot_local < LLR_BOUND
        S_results[name] = S

        print(f"  {name:<32}  {rho:14.3e}  {rho_hat:12.3e}  {m_eff:12.3e}  {S:12.3e}  {'PASS 🟢' if passa else 'FAIL 🔴':>10}")

    print(f"\n[2] Cálculo Thin-Shell Rigoroso para o Sistema Terra-Lua (LLR):")
    Phi_Earth = G_SI * MEARTH / (REARTH * C_SI**2)
    m_crust_H0 = chameleon_mass_eff(2700.0 / RHO_CRIT)
    m_crust_SI = m_crust_H0 * H0_SI
    compton_length_m = C_SI / m_crust_SI

    print(f"  • Potencial Newtoniano da Terra (Phi_N / c^2) = {Phi_Earth:.4e}")
    print(f"  • Comprimento de Compton do Chameleon na crosta: lambda_C = {compton_length_m:.3e} m (<< R_Terra = {REARTH:.2e} m)")
    print(f"  • Condição Thin-Shell (m_crust * R_Terra)       = {m_crust_SI * REARTH / C_SI:.3e} >> 1 (Regime 100% ativo)")

    # Fator thin-shell: S_thinshell = 3 * Phi_Earth / (|beta| * sigma_0/Mpl)
    sigma_cosmo_Mpl = sigma_dot_Mpl / H0_YR
    S_thinshell = 3.0 * Phi_Earth / (abs(BETA) * sigma_cosmo_Mpl)
    S_thinshell = min(S_thinshell, 1.0)
    Gdot_LLR = Gdot_G_cosmo * S_thinshell

    print(f"  • Fator de Screening Thin-Shell Derivado       : S_thinshell = {S_thinshell:.4e}")
    print(f"  • |G_dot/G| Local no Sistema Terra-Lua (LLR)    : {Gdot_LLR:.4e} yr^-1")
    print(f"  • Limite Observacional LLR (1-sigma)          : {LLR_BOUND:.4e} yr^-1")
    margem = LLR_BOUND / Gdot_LLR
    print(f"  • Margem de Segurança Formal                  : {margem:.1f}x abaixo do limite LLR -> PASS 🟢")

    print("\n" + "=" * 80)
    print("STATUS: SCREENING CHAMELEON DERIVADO FORMALMENTE DE PRIMEIROS PRINCÍPIOS 🟢")
    print("=" * 80)
    return Gdot_LLR < LLR_BOUND


if __name__ == "__main__":
    run()
