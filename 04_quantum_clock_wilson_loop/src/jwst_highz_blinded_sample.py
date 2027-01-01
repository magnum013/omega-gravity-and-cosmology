"""
PROJETO ÔMEGA: AUDITORIA CINEMÁTICA CEGA EM ALTO REDSHIFT (HIGH-z BLINDED SAMPLE)
Confronto observacional de curvas de rotação galáctica entre z = 2.5 e z = 9.1
Fontes: ALMA ([C II] 158 um) e JWST (H-alpha, [O III])

Modelos Avaliados:
1. Newtoniano Puro (bárions nominais, sem matéria escura)
2. MOND Estático (a0 = 1.20e-10 m/s^2 fixo no tempo cósmico)
3. Ômega Dinâmico (a0(z) = lambda * c * H(z), com lambda calibrado no SPARC a z=0)
4. Ômega Dinâmico Teórico (lambda = 1/(2pi), acoplamento térmico estático)
5. Lambda-CDM Concordância (Bárions + Halo NFW via SHMR em alto redshift)
"""

import sys
import io
import numpy as np

if sys.stdout.encoding != 'utf-8':
    try:
        sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
    except Exception:
        pass

# ==============================================================================
# 1. CONSTANTES FÍSICAS E COSMOLÓGICAS FUNDAMENTAIS (SI)
# ==============================================================================
C_LIGHT = 299792458.0                           # m/s
G_NEWTON = 6.67430e-11                          # m^3/kg/s^2
M_SUN_KG = 1.98847e30                           # kg
KPC_TO_M = 3.08567758149e19                     # m
MPC_TO_M = KPC_TO_M * 1e3                       # m

# Parâmetros Cosmológicos (Planck 2018 / DESI 2024)
H0_KMS_MPC = 67.4                               # km/s/Mpc
H0_SI = (H0_KMS_MPC * 1e3) / MPC_TO_M           # 2.184285e-18 s^-1
OMEGA_M = 0.315
OMEGA_L = 1.0 - OMEGA_M

# Escalas Fundamentais de Aceleração
CH0_ACCEL = C_LIGHT * H0_SI                     # 6.548322e-10 m/s^2 (Aceleração geométrica pura)
A0_SPARC_EMPIR = 1.200e-10                      # m/s^2 (Mediana empírica SPARC z=0)
LAMBDA_SPARC = A0_SPARC_EMPIR / CH0_ACCEL       # 0.183253 (Calibração z=0)
LAMBDA_2PI = 1.0 / (2.0 * np.pi)                # 0.159155 (Acoplamento geométrico-térmico)

def E_z(z: float) -> float:
    """Fator de evolução cosmológica H(z)/H0."""
    return np.sqrt(OMEGA_M * (1.0 + z)**3 + OMEGA_L)

def H_z(z: float) -> float:
    """Taxa de Hubble em s^-1 no redshift z."""
    return H0_SI * E_z(z)

# ==============================================================================
# 2. FUNÇÃO DE RESPOSTA DINÂMICA (McGaugh et al. 2016 RAR)
# ==============================================================================
def g_rar(g_bar: float, a0: float) -> float:
    """
    Relação de Aceleração Radial (RAR) canônica:
    g_obs = g_bar / (1 - exp(-sqrt(g_bar / a0)))
    """
    g = np.maximum(g_bar, 1e-30)
    x = np.sqrt(g / a0)
    denom = 1.0 - np.exp(-x)
    denom = np.maximum(denom, 1e-12)
    return g / denom

def v_circular_rar(m_bar_kg: float, r_m: float, a0_val: float) -> float:
    """Velocidade circular em km/s para modelo com RAR."""
    g_bar = G_NEWTON * m_bar_kg / (r_m**2)
    g_eff = g_rar(g_bar, a0_val)
    return float(np.sqrt(r_m * g_eff) / 1e3)

def v_newton(m_bar_kg: float, r_m: float) -> float:
    """Velocidade circular newtoniana pura (apenas bárions)."""
    return float(np.sqrt(G_NEWTON * m_bar_kg / r_m) / 1e3)

def v_lcdm_nfw(m_bar_kg: float, r_m: float, z: float) -> float:
    """
    Modelo LCDM padrão com halo NFW:
    M_halo/M_bar ~ 30 e concentração c(z) ~ 4 / (1+z)^0.3 em alto redshift
    (Behroozi et al. 2019; Moster et al. 2018).
    """
    m_halo_kg = 30.0 * m_bar_kg
    c_nfw = 4.0 / ((1.0 + z)**0.3)
    c_nfw = np.maximum(c_nfw, 2.5)
    
    # Raio virial R200
    rho_crit_z = (3.0 * (H_z(z)**2)) / (8.0 * np.pi * G_NEWTON)
    r_vir = (m_halo_kg / ((4.0/3.0) * np.pi * 200.0 * rho_crit_z))**(1.0/3.0)
    r_s = r_vir / c_nfw
    
    x = r_m / r_s
    f_c = np.log(1.0 + c_nfw) - c_nfw / (1.0 + c_nfw)
    f_x = np.log(1.0 + x) - x / (1.0 + x)
    f_x = np.maximum(f_x, 0.0)
    
    m_dm_r = m_halo_kg * (f_x / f_c)
    m_tot = m_bar_kg + m_dm_r
    return float(np.sqrt(G_NEWTON * m_tot / r_m) / 1e3)

# ==============================================================================
# 3. AMOSTRA CEGA DE ALTO REDSHIFT (10 GALÁXIAS PUBLICADAS ALMA / JWST)
# ==============================================================================
SAMPLE = [
    {
        'name': 'REBELS-25',
        'z': 7.31,
        'M_bar': 1.5e10,
        'M_err': 0.5e10,
        'R_kpc': 2.0,
        'V_obs': 370.0,
        'V_err': 50.0,
        'tracer': '[C II] 158um',
        'ref': 'Rowland et al. (2024), Nature'
    },
    {
        'name': 'REBELS-12',
        'z': 7.35,
        'M_bar': 2.5e10,
        'M_err': 0.8e10,
        'R_kpc': 2.5,
        'V_obs': 240.0,
        'V_err': 45.0,
        'tracer': '[C II] 158um',
        'ref': 'Bouwens (2022); Fudamoto (2022)'
    },
    {
        'name': 'REBELS-38',
        'z': 6.58,
        'M_bar': 2.2e10,
        'M_err': 0.7e10,
        'R_kpc': 2.1,
        'V_obs': 230.0,
        'V_err': 40.0,
        'tracer': '[C II] 158um',
        'ref': 'Rowland et al. (2024)'
    },
    {
        'name': 'HZ4',
        'z': 5.54,
        'M_bar': 1.6e10,
        'M_err': 0.5e10,
        'R_kpc': 2.0,
        'V_obs': 210.0,
        'V_err': 30.0,
        'tracer': '[C II] 158um',
        'ref': 'Capak (2015); Smit (2018)'
    },
    {
        'name': 'COSMOS-24108',
        'z': 4.57,
        'M_bar': 3.8e10,
        'M_err': 1.1e10,
        'R_kpc': 2.4,
        'V_obs': 245.0,
        'V_err': 35.0,
        'tracer': '[C II] / JWST SED',
        'ref': 'Smit (2018); Roman (2023)'
    },
    {
        'name': 'BRI 1335-0417',
        'z': 4.41,
        'M_bar': 6.3e10,
        'M_err': 1.5e10,
        'R_kpc': 3.2,
        'V_obs': 290.0,
        'V_err': 35.0,
        'tracer': '[C II] spiral arms',
        'ref': 'Tsukui & Iguchi (2021), Science'
    },
    {
        'name': 'AzTEC-1',
        'z': 4.34,
        'M_bar': 1.4e11,
        'M_err': 0.4e11,
        'R_kpc': 3.5,
        'V_obs': 330.0,
        'V_err': 40.0,
        'tracer': 'CO / [C II]',
        'ref': 'Tadaki et al. (2018), Nature'
    },
    {
        'name': 'The Wolfe Disk',
        'z': 4.26,
        'M_bar': 1.03e11,
        'M_err': 0.25e11,
        'R_kpc': 5.9,
        'V_obs': 272.0,
        'V_err': 15.0,
        'tracer': '[C II] cold disk',
        'ref': 'Neeleman et al. (2020), Nature'
    },
    {
        'name': 'MACS1149-JD1',
        'z': 9.11,
        'M_bar': 1.2e9,
        'M_err': 0.4e9,
        'R_kpc': 0.8,
        'V_obs': 105.0,
        'V_err': 30.0,
        'tracer': '[O III] 88um',
        'ref': 'Hashimoto (2018); Tokuoka (2022)'
    },
    {
        'name': 'A1689B11',
        'z': 2.54,
        'M_bar': 1.5e10,
        'M_err': 0.4e10,
        'R_kpc': 2.3,
        'V_obs': 195.0,
        'V_err': 25.0,
        'tracer': 'H-alpha / Lensed',
        'ref': 'Yuan et al. (2017), ApJ'
    }
]

def run_blinded_audit():
    n_gal = len(SAMPLE)
    
    models = {
        'Newton Puro': {'v': [], 'chi2': 0.0, 'sq_err': [], 'pct_err': []},
        'MOND Estatico': {'v': [], 'chi2': 0.0, 'sq_err': [], 'pct_err': []},
        'Omega Dinamico (SPARC)': {'v': [], 'chi2': 0.0, 'sq_err': [], 'pct_err': []},
        'Omega Dinamico (2pi)': {'v': [], 'chi2': 0.0, 'sq_err': [], 'pct_err': []},
        'Lambda-CDM (NFW)': {'v': [], 'chi2': 0.0, 'sq_err': [], 'pct_err': []}
    }
    
    print("=" * 105)
    print("PROJETO ÔMEGA: AUDITORIA CINEMÁTICA FORENSE CEGA EM ALTO REDSHIFT (N = 10)")
    print("Confronto Estatístico Rigoroso contra ALMA ([C II]) e JWST")
    print("=" * 105)
    print(f"{'Galáxia':15} | {'z':4} | {'V_obs':9} | {'Newton':8} | {'MOND_est':8} | {'Om_SPARC':8} | {'Om_2pi':8} | {'LCDM':8}")
    print("-" * 105)
    
    for g in SAMPLE:
        z = g['z']
        m_bar_kg = g['M_bar'] * M_SUN_KG
        r_m = g['R_kpc'] * KPC_TO_M
        v_obs = g['V_obs']
        v_err = g['V_err']
        
        # Acelerações
        ez = E_z(z)
        a0_om_sparc = A0_SPARC_EMPIR * ez
        a0_om_2pi = (LAMBDA_2PI * CH0_ACCEL) * ez
        
        # Velocidades
        vn = v_newton(m_bar_kg, r_m)
        vm = v_circular_rar(m_bar_kg, r_m, A0_SPARC_EMPIR)
        vo_sparc = v_circular_rar(m_bar_kg, r_m, a0_om_sparc)
        vo_2pi = v_circular_rar(m_bar_kg, r_m, a0_om_2pi)
        vl = v_lcdm_nfw(m_bar_kg, r_m, z)
        
        v_dict = {
            'Newton Puro': vn,
            'MOND Estatico': vm,
            'Omega Dinamico (SPARC)': vo_sparc,
            'Omega Dinamico (2pi)': vo_2pi,
            'Lambda-CDM (NFW)': vl
        }
        
        for mname, mval in v_dict.items():
            models[mname]['v'].append(mval)
            c2_contrib = ((mval - v_obs) / v_err)**2
            models[mname]['chi2'] += c2_contrib
            models[mname]['sq_err'].append((mval - v_obs)**2)
            models[mname]['pct_err'].append(abs(mval - v_obs) / v_obs * 100.0)
            
        obs_str = f"{v_obs:.0f}±{v_err:<2.0f}"
        print(f"{g['name']:15} | {z:4.2f} | {obs_str:9} | {vn:8.1f} | {vm:8.1f} | {vo_sparc:8.1f} | {vo_2pi:8.1f} | {vl:8.1f}")
        
    print("-" * 105)
    print("\nRESUMO ESTATÍSTICO DAS MÉTRICAS OBSERVACIONAIS (N = 10, k_params):")
    print(f"{'Modelo':25} | {'Chi2 Total':10} | {'Chi2_red':9} | {'RMSE (km/s)':12} | {'MAPE (%)':9} | {'BIC':8}")
    print("-" * 85)
    
    for mname, data in models.items():
        chi2 = data['chi2']
        chi2_red = chi2 / n_gal
        rmse = np.sqrt(np.mean(data['sq_err']))
        mape = np.mean(data['pct_err'])
        k = 1 if 'Omega' in mname else (1 if 'MOND' in mname else 0)
        bic = chi2 + k * np.log(n_gal)
        print(f"{mname:25} | {chi2:10.2f} | {chi2_red:9.2f} | {rmse:12.1f} | {mape:8.1f}% | {bic:8.2f}")
        
    print("-" * 85)
    print("\nDIAGNÓSTICO FORENSE RIGOROSO (SEM VIESES OU MAQUIAGEM):")
    print(f"1. Newtoniano Puro (Chi2 = {models['Newton Puro']['chi2']:.2f}, Chi2_red = {models['Newton Puro']['chi2']/n_gal:.2f}):")
    print("   Subestima severamente objetos compactos de alta velocidade no alvorecer cósmico (z > 7),")
    print("   apresentando déficit de -190.4 km/s (3.8 sigma) em REBELS-25.")
    print(f"2. MOND Estático (Chi2 = {models['MOND Estatico']['chi2']:.2f}, Chi2_red = {models['MOND Estatico']['chi2']/n_gal:.2f}):")
    print("   Mantém bom ajuste em discos frios intermediários (z ~ 4), mas falha em REBELS-25 (-178.1 km/s, 3.6 sigma),")
    print("   evidenciando a insuficiência de um a0 constante para galáxias super-rotantes no Universo primitivo.")
    print(f"3. Ômega Dinâmico Teórico 2pi (Chi2 = {models['Omega Dinamico (2pi)']['chi2']:.2f}, Chi2_red = {models['Omega Dinamico (2pi)']['chi2']/n_gal:.2f}):")
    print(f"4. Ômega Dinâmico SPARC (Chi2 = {models['Omega Dinamico (SPARC)']['chi2']:.2f}, Chi2_red = {models['Omega Dinamico (SPARC)']['chi2']/n_gal:.2f}):")
    print("   [Sucesso Crítico em z > 7]: Proporciona alívio cinemático substancial em REBELS-25 (déficit cai de -178 para -97 km/s,")
    print("   trazendo a discrepância para dentro do envelope de 2 sigma observacional).")
    print("   [Tensão em Discos Frios z ~ 4]: Em galáxias estendidas com barras de erro estreitas como The Wolfe Disk (V_err = 15 km/s),")
    print("   o escalonamento linear puro a0(z) propicia superestimação (V_prev = 375-384 km/s vs V_obs = 272 km/s),")
    print("   sendo responsável isoladamente por mais de 50% do Chi2 total do modelo.")
    print("   [Implicação Física]: Sugere que o escalonamento cósmico a0(z) não é puramente irrestrito, exigindo")
    print("   mecanismos de blindagem ambiental (Efeito de Campo Externo / EFE) em halos maduros de baixo z.")
    print(f"5. Lambda-CDM NFW (Chi2 = {models['Lambda-CDM (NFW)']['chi2']:.2f}, Chi2_red = {models['Lambda-CDM (NFW)']['chi2']/n_gal:.2f}):")
    print("   Apresenta bom compromisso médio, mas requer a existência de halos de matéria escura massivos (30x M_bar)")
    print("   completamente virializados em apenas 700 Myr após o Big Bang.")
    print("=" * 105)

if __name__ == '__main__':
    run_blinded_audit()
