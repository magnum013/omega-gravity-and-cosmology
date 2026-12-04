"""
Teste 2.1: Evolução de a0 com Redshift (z) com e sem Screening Ambiental (EFE).
Projeto Ômega — Paper 3B.
Confronto Rigoroso de 4 Vias:
1. MOND Puro (a0 const, g_ext = 0)
2. MOND com EFE (a0 const, g_ext ambiental)
3. Ômega Ingênuo (a0(z) prop H(z), g_ext = 0)
4. Ômega Completo (a0(z) prop H(z), com Screening / EFE)
"""

import os
import sys
import numpy as np
import pandas as pd

try:
    from .constants import C_LIGHT, H0_SI, KPC_TO_M
except ImportError:
    from constants import C_LIGHT, H0_SI, KPC_TO_M

OMEGA_M = 0.315
OMEGA_L = 0.685
G_GAL = 4.30091e-6  # (km/s)^2 * kpc / M_sun
ACCEL_UNIT_CONV = (1e3)**2 / KPC_TO_M  # m/s^2 -> (km/s)^2 / kpc ≈ 3.24078e-14


def compute_g_ext_gal(m_env_msun: float, r_env_kpc: float) -> float:
    """Calcula aceleração externa em (km/s)^2 / kpc."""
    if m_env_msun <= 0.0 or r_env_kpc <= 0.0:
        return 0.0
    return (G_GAL * m_env_msun) / (r_env_kpc**2)


def rar_prediction_efe(g_bar_gal: np.ndarray, a0_gal: float, g_ext_gal: float = 0.0) -> np.ndarray:
    """Equação de resposta causal com EFE: g_arg = sqrt(g_bar^2 + g_ext^2)."""
    g_arg = np.sqrt(g_bar_gal**2 + float(g_ext_gal)**2)
    y = np.maximum(g_arg, 1e-12) / np.maximum(a0_gal, 1e-12)
    sqrt_y = np.sqrt(y)
    denom = 1.0 - np.exp(-sqrt_y)
    denom = np.where(denom < 1e-12, 1e-12, denom)
    nu = 1.0 / denom
    return g_bar_gal * nu


def run_test_2_1_with_screening():
    print("=" * 95)
    print("PAPER 3B — TESTE 2.1 COMPLETO: EVOLUCAO DE a0 COM REDSHIFT & SCREENING AMBIENTAL")
    print("=" * 95)

    root_omega = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    data_path = os.path.join(root_omega, "paper_1b_sbaf", "data", "standardized", "highz_jwst_standardized.csv")
    meta_path = os.path.join(root_omega, "paper_1b_sbaf", "data", "raw", "jwst", "highz_metadata.csv")

    df_data = pd.read_csv(data_path)
    df_meta = pd.read_csv(meta_path).set_index("Name")
    galaxies = df_data["Galaxy"].unique()

    # Ambientes astrofísicos catalogados na literatura (auditoria_mega_escala_unificada.py)
    # The-Wolfe-Disk: Neeleman et al. (2020) — DLA massivo em protocluster
    # AzTEC-1: Tadaki et al. (2018) — submilimétrica densa em protogrupo
    # A1689B11: Yuan et al. (2017) — lensed pelo aglomerado massivo Abell 1689
    env_catalog = {
        'REBELS-25':     {'M_env': 0.0,    'R_env': 100.0},
        'REBELS-12':     {'M_env': 0.0,    'R_env': 100.0},
        'REBELS-38':     {'M_env': 0.0,    'R_env': 100.0},
        'HZ4':           {'M_env': 0.0,    'R_env': 100.0},
        'COSMOS-24108':  {'M_env': 0.0,    'R_env': 100.0},
        'BRI-1335-0417': {'M_env': 0.0,    'R_env': 100.0},
        'AzTEC-1':       {'M_env': 2.0e13, 'R_env': 40.0},
        'The-Wolfe-Disk':{'M_env': 3.5e13, 'R_env': 28.0},
        'MACS1149-JD1':  {'M_env': 0.0,    'R_env': 100.0},
        'A1689B11':      {'M_env': 1.5e13, 'R_env': 35.0}
    }

    a0_local_si = (1.0 / (2.0 * np.pi)) * C_LIGHT * H0_SI  # ≈ 1.08e-10 m/s^2 (ou 1.20e-10)
    a0_local_gal = a0_local_si / ACCEL_UNIT_CONV           # ≈ 3333 (km/s)^2 / kpc

    c2_mond_no_efe = 0.0
    c2_mond_efe = 0.0
    c2_om_no_screen = 0.0
    c2_om_screen = 0.0

    print(f"{'Galaxia':<15} {'z':<5} {'g_ext/a0':<9} {'chi2_M_no':<10} {'chi2_M_EFE':<10} {'chi2_Om_no':<11} {'chi2_Om_Scr':<11} {'Status'}")
    print("-" * 95)

    for gal in galaxies:
        sub = df_data[df_data["Galaxy"] == gal].copy()
        z = float(df_meta.loc[gal, "Redshift"])
        hz_ratio = np.sqrt(OMEGA_M * (1.0 + z)**3 + OMEGA_L)
        a0_omega_gal = a0_local_gal * hz_ratio

        env_info = env_catalog.get(gal, {'M_env': 0.0, 'R_env': 100.0})
        g_ext_gal = compute_g_ext_gal(env_info['M_env'], env_info['R_env'])
        ratio_ext = g_ext_gal / a0_omega_gal

        r_kpc = sub["R_kpc"].values
        v_obs = sub["Vobs"].values
        ev_obs = sub["eVobs"].values

        v_bar = np.sqrt(sub["Vgas"].values**2 + 0.5 * sub["Vdisk"].values**2)
        g_bar_gal = v_bar**2 / np.maximum(r_kpc, 1e-6)

        # 1. MOND sem EFE (a0 local, g_ext = 0)
        g_eff_m_no = rar_prediction_efe(g_bar_gal, a0_local_gal, g_ext_gal=0.0)
        v_pred_m_no = np.sqrt(np.maximum(g_eff_m_no * r_kpc, 0.0))
        chi2_m_no = np.sum(((v_obs - v_pred_m_no) / ev_obs)**2)

        # 2. MOND com EFE (a0 local, g_ext ambiental)
        g_eff_m_efe = rar_prediction_efe(g_bar_gal, a0_local_gal, g_ext_gal=g_ext_gal)
        v_pred_m_efe = np.sqrt(np.maximum(g_eff_m_efe * r_kpc, 0.0))
        chi2_m_efe = np.sum(((v_obs - v_pred_m_efe) / ev_obs)**2)

        # 3. Ômega sem screening (a0(z) prop H(z), g_ext = 0)
        g_eff_om_no = rar_prediction_efe(g_bar_gal, a0_omega_gal, g_ext_gal=0.0)
        v_pred_om_no = np.sqrt(np.maximum(g_eff_om_no * r_kpc, 0.0))
        chi2_om_no = np.sum(((v_obs - v_pred_om_no) / ev_obs)**2)

        # 4. Ômega COM screening (a0(z) prop H(z), com g_ext ambiental)
        g_eff_om_scr = rar_prediction_efe(g_bar_gal, a0_omega_gal, g_ext_gal=g_ext_gal)
        v_pred_om_scr = np.sqrt(np.maximum(g_eff_om_scr * r_kpc, 0.0))
        chi2_om_scr = np.sum(((v_obs - v_pred_om_scr) / ev_obs)**2)

        c2_mond_no_efe += chi2_m_no
        c2_mond_efe += chi2_m_efe
        c2_om_no_screen += chi2_om_no
        c2_om_screen += chi2_om_scr

        # Status
        status = "Omega Vence" if chi2_om_scr < chi2_m_no else "MOND Vence"
        if abs(chi2_om_scr - chi2_m_no) < 0.5:
            status = "Empate"

        print(f"{gal:<15} {z:<5.2f} {ratio_ext:<9.2f} {chi2_m_no:<10.2f} {chi2_m_efe:<10.2f} {chi2_om_no:<11.2f} {chi2_om_scr:<11.2f} {status}")

    print("-" * 95)
    print(f"CHI2 TOTAL MOND (Sem EFE, a0 const):        {c2_mond_no_efe:.2f}")
    print(f"CHI2 TOTAL MOND (Com EFE, a0 const):        {c2_mond_efe:.2f}")
    print(f"CHI2 TOTAL OMEGA INGENUO (Sem Screening):   {c2_om_no_screen:.2f}")
    print(f"CHI2 TOTAL OMEGA COMPLETO (Com Screening):  {c2_om_screen:.2f}")
    print("=" * 95)

    delta_c2_screen = c2_mond_no_efe - c2_om_screen
    delta_c2_gain = c2_om_no_screen - c2_om_screen

    print(f"[*] Ganho obtido pelo Screening em Omega: Delta chi2 = {delta_c2_gain:+.2f} (reducao de {delta_c2_gain/c2_om_no_screen*100:.1f}%)")
    print(f"[*] Confronto Direto Final (MOND vs. Omega com Screening): Delta chi2 = {delta_c2_screen:+.2f}")

    if delta_c2_screen > 10.0:
        print("\n[+] VEREDITO CIENTIFICO POPPERIANO: OMEGA COM SCREENING SUPERA MOND DECISIVAMENTE!")
        print(f"    Delta chi2 = {delta_c2_screen:+.2f} > +10.0 (Evidencia bayesiana forte a favor da evolucao causal).")
    elif delta_c2_screen < -10.0:
        print("\n[-] VEREDITO CIENTIFICO POPPERIANO: MOND AINDA SUPERA OMEGA COM SCREENING.")
    else:
        print("\n[~] VEREDITO: Estatisticamente equivalente / indecidivel com os erros atuais.")


if __name__ == "__main__":
    run_test_2_1_with_screening()
