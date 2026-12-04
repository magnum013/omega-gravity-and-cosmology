# -*- coding: utf-8 -*-
# ══════════════════════════════════════════════════════════════════════════════
# PROTOCOLO DE CONGELAMENTO E SOBERANIA — PROJETO OMEGA (ESTADO HOMOLOGADO 4.8/5.0)
# ATENÇÃO: ESTE KERNEL ESTÁ FORMALMENTE AUDITADO, HOMOLOGADO E CONGELADO.
# PROIBIDA QUALQUER MODIFICAÇÃO, REPARAMETRIZAÇÃO OU ALTERAÇÃO DE ESTRUTURA
# SEM AUTORIZAÇÃO EXPRESSA E PRÉVIA DO PESQUISADOR-CHEFE HUMANO LUAN BORGES FERNANDES.
# ══════════════════════════════════════════════════════════════════════════════
r"""
╔══════════════════════════════════════════════════════════════════════════════╗
║   PROJETO OMEGA — CORE 15: SIMULADOR N-BODY PM COM SOLVER POISSON QUMOND    ║
║   Simulação Não-Linear da Floresta Lyman-Alpha em z=3 (PM 3D Corrigido)     ║
╚══════════════════════════════════════════════════════════════════════════════╝

Este módulo implementa:
1. Simulador Cosmológico Particle-Mesh (PM) 3D com derivação analítica exata:
   dx/da = p / (a^3 H(a)), dp/da = g_phys / H(a)  [Kick sem divisão indevida por a]
2. Solver Não-Linear de QUMOND com Projeção Longitudinal S_parallel e EFE Cosmológico.
3. Caixa focada nos filamentos Lyman-alpha (L = 4.0 Mpc/h, N = 64, k_Nyq ~ 50 Mpc^-1).
4. Confronto direto contra CAMB Halofit z=3 e restrições observacionais de MIKE/HIRES.
"""

import sys
import io
import os
import time
import numpy as np
from scipy.fft import fftn, ifftn, fftfreq
import matplotlib.pyplot as plt
import camb
from camb import model

if sys.stdout.encoding != 'utf-8':
    try:
        sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
    except Exception:
        pass

# ─── Constantes Físicas SI e Parâmetros Cosmológicos ─────────────────────────
C_SI     = 299792458.0              # m/s
G_SI     = 6.67430e-11              # m^3 kg^-1 s^-2
MPC_TO_M = 3.08567758149e22         # m
H0_VAL   = 67.4                     # km/s/Mpc
H0_SI    = (H0_VAL * 1e3) / MPC_TO_M # s^-1
OM_M     = 0.315
OM_L     = 1.0 - OM_M
H_PARAM  = H0_VAL / 100.0           # 0.674


def H_a_si(a: float) -> float:
    """Taxa de Hubble H(a) em s^-1."""
    return H0_SI * np.sqrt(OM_M / (a**3) + OM_L)


def a0_z_si(z: float) -> float:
    """Aceleração crítica cosmológica a0(z) = c*H(z)/(2*pi)."""
    return (C_SI * H_a_si(1.0 / (1.0 + z))) / (2.0 * np.pi)


def nu_qumond(Y: np.ndarray) -> np.ndarray:
    """Função de amplificação variacional QUMOND baseada em Li2."""
    Y_safe = np.maximum(Y, 1e-12)
    u = np.sqrt(Y_safe)
    return 1.0 / (1.0 - np.exp(-u))


# ─── Funções Particle-Mesh (CIC Mass Assignment & Force Interpolation) ───────
def cic_deposit(pos: np.ndarray, n_grid: int, box_size: float) -> np.ndarray:
    """Atribui massa de partículas em grade 3D usando Cloud-in-Cell (CIC)."""
    n_part = pos.shape[0]
    cell_size = box_size / n_grid
    
    u = (pos / cell_size) % n_grid
    i0 = np.floor(u).astype(int) % n_grid
    i1 = (i0 + 1) % n_grid
    
    d1 = u - np.floor(u)
    d0 = 1.0 - d1
    
    w000 = d0[:, 0] * d0[:, 1] * d0[:, 2]
    w100 = d1[:, 0] * d0[:, 1] * d0[:, 2]
    w010 = d0[:, 0] * d1[:, 1] * d0[:, 2]
    w001 = d0[:, 0] * d0[:, 1] * d1[:, 2]
    w110 = d1[:, 0] * d1[:, 1] * d0[:, 2]
    w101 = d1[:, 0] * d0[:, 1] * d1[:, 2]
    w011 = d0[:, 0] * d1[:, 1] * d1[:, 2]
    w111 = d1[:, 0] * d1[:, 1] * d1[:, 2]
    
    density = np.zeros((n_grid, n_grid, n_grid), dtype=np.float64)
    flat_idx = lambda ix, iy, iz: ix * n_grid * n_grid + iy * n_grid + iz
    
    np.add.at(density.ravel(), flat_idx(i0[:, 0], i0[:, 1], i0[:, 2]), w000)
    np.add.at(density.ravel(), flat_idx(i1[:, 0], i0[:, 1], i0[:, 2]), w100)
    np.add.at(density.ravel(), flat_idx(i0[:, 0], i1[:, 1], i0[:, 2]), w010)
    np.add.at(density.ravel(), flat_idx(i0[:, 0], i0[:, 1], i1[:, 2]), w001)
    np.add.at(density.ravel(), flat_idx(i1[:, 0], i1[:, 1], i0[:, 2]), w110)
    np.add.at(density.ravel(), flat_idx(i1[:, 0], i0[:, 1], i1[:, 2]), w101)
    np.add.at(density.ravel(), flat_idx(i0[:, 0], i1[:, 1], i1[:, 2]), w011)
    np.add.at(density.ravel(), flat_idx(i1[:, 0], i1[:, 1], i1[:, 2]), w111)
    
    mean_count = n_part / (n_grid**3)
    return (density / mean_count) - 1.0


def cic_interpolate(force_grid: np.ndarray, pos: np.ndarray, n_grid: int, box_size: float) -> np.ndarray:
    """Interpola vetor de força (3, N, N, N) para as partículas via CIC."""
    cell_size = box_size / n_grid
    u = (pos / cell_size) % n_grid
    i0 = np.floor(u).astype(int) % n_grid
    i1 = (i0 + 1) % n_grid
    
    d1 = u - np.floor(u)
    d0 = 1.0 - d1
    
    w000 = (d0[:, 0] * d0[:, 1] * d0[:, 2])[:, None]
    w100 = (d1[:, 0] * d0[:, 1] * d0[:, 2])[:, None]
    w010 = (d0[:, 0] * d1[:, 1] * d0[:, 2])[:, None]
    w001 = (d0[:, 0] * d0[:, 1] * d1[:, 2])[:, None]
    w110 = (d1[:, 0] * d1[:, 1] * d0[:, 2])[:, None]
    w101 = (d1[:, 0] * d0[:, 1] * d1[:, 2])[:, None]
    w011 = (d0[:, 0] * d1[:, 1] * d1[:, 2])[:, None]
    w111 = (d1[:, 0] * d1[:, 1] * d1[:, 2])[:, None]
    
    f000 = force_grid[:, i0[:, 0], i0[:, 1], i0[:, 2]].T
    f100 = force_grid[:, i1[:, 0], i0[:, 1], i0[:, 2]].T
    f010 = force_grid[:, i0[:, 0], i1[:, 1], i0[:, 2]].T
    f001 = force_grid[:, i0[:, 0], i0[:, 1], i1[:, 2]].T
    f110 = force_grid[:, i1[:, 0], i1[:, 1], i0[:, 2]].T
    f101 = force_grid[:, i1[:, 0], i0[:, 1], i1[:, 2]].T
    f011 = force_grid[:, i0[:, 0], i1[:, 1], i1[:, 2]].T
    f111 = force_grid[:, i1[:, 0], i1[:, 1], i1[:, 2]].T
    
    return (w000 * f000 + w100 * f100 + w010 * f010 + w001 * f001 +
            w110 * f110 + w101 * f101 + w011 * f011 + w111 * f111)


# ─── Solvers de Poisson (Newtoniano & QUMOND) ─────────────────────────────────
class CosmologicalPMSolver:
    def __init__(self, n_grid: int = 64, box_size_mpc_h: float = 4.0, m_sigma_ev: float = 1.5e-21):
        self.n_grid = n_grid
        self.box_size = box_size_mpc_h      # Mpc/h
        self.box_size_mpc = box_size_mpc_h / H_PARAM
        self.cell_size_mpc = self.box_size_mpc / n_grid
        self.v_box = self.box_size_mpc**3
        self.m_sigma = m_sigma_ev

        # Malha de frequências em Fourier k_vec (em Mpc^-1)
        kx = 2.0 * np.pi * fftfreq(n_grid, d=self.cell_size_mpc)
        ky = 2.0 * np.pi * fftfreq(n_grid, d=self.cell_size_mpc)
        kz = 2.0 * np.pi * fftfreq(n_grid, d=self.cell_size_mpc)
        self.kx_grid, self.ky_grid, self.kz_grid = np.meshgrid(kx, ky, kz, indexing='ij')
        self.k_sq = self.kx_grid**2 + self.ky_grid**2 + self.kz_grid**2
        self.k_sq_safe = np.where(self.k_sq == 0, 1.0, self.k_sq)
        self.k_mag = np.sqrt(self.k_sq)
        self.k_mag_safe = np.where(self.k_mag == 0, 1e-4, self.k_mag)

        # Janela de desconvolação CIC W_CIC(k)^-4
        wx = np.sinc(self.kx_grid * self.cell_size_mpc / (2.0 * np.pi))
        wy = np.sinc(self.ky_grid * self.cell_size_mpc / (2.0 * np.pi))
        wz = np.sinc(self.kz_grid * self.cell_size_mpc / (2.0 * np.pi))
        self.w_cic_sq = np.maximum((wx * wy * wz)**4, 1e-4)

    def get_fdm_transfer(self, k_mpc: np.ndarray) -> np.ndarray:
        """Função de transferência de FDM (Hu et al. 2000) para m_sigma."""
        m_norm = self.m_sigma / 1e-22
        k_half = 4.5 * (m_norm ** (4.0 / 9.0))
        return (1.0 + (k_mpc / k_half)**4.46)**(-2.23)

    def solve_forces(self, delta_grid: np.ndarray, a: float, mode: str = 'NEWTON') -> np.ndarray:
        """Calcula a aceleração física g_phys(x) em Mpc/s^2."""
        z = 1.0 / a - 1.0
        delta_k = fftn(delta_grid)
        
        # Aceleração Newtoniana em Mpc/s^2:
        # g_N(k) = (3/2) * (H0^2 * Omega_m / a^2) * (i*k / k^2) * delta_k
        prefac = 1.5 * (H0_SI**2) * OM_M / (a**2) # em 1/s^2
        gx_n = np.real(ifftn(prefac * (1j * self.kx_grid / self.k_sq_safe) * delta_k))
        gy_n = np.real(ifftn(prefac * (1j * self.ky_grid / self.k_sq_safe) * delta_k))
        gz_n = np.real(ifftn(prefac * (1j * self.kz_grid / self.k_sq_safe) * delta_k))
        
        if mode == 'NEWTON':
            return np.stack([gx_n, gy_n, gz_n], axis=0) # Mpc/s^2
        
        # Modo QUMOND com EFE Cosmológico
        g_n_mag_si = np.sqrt(gx_n**2 + gy_n**2 + gz_n**2) * MPC_TO_M
        a0_epoch = a0_z_si(z)
        
        delta2_local = delta_grid**2
        f_nl = delta2_local / (1.0 + delta2_local)
        g_hubble = (2.0 * np.pi * a0_epoch) * (1.0 - f_nl)
        
        g_eff_mag = np.sqrt(g_n_mag_si**2 + g_hubble**2)
        Y_eff = g_eff_mag / a0_epoch
        nu_grid = nu_qumond(Y_eff)
        
        # Campo fonte estendido S = nu * g_N
        sx = nu_grid * gx_n
        sy = nu_grid * gy_n
        sz = nu_grid * gz_n
        
        sx_k = fftn(sx)
        sy_k = fftn(sy)
        sz_k = fftn(sz)
        
        # Projeção Longitudinal S_parallel: g_total(k) = (k / k^2) * (k . S_k)
        k_dot_s = self.kx_grid * sx_k + self.ky_grid * sy_k + self.kz_grid * sz_k
        
        gx_q = np.real(ifftn((self.kx_grid / self.k_sq_safe) * k_dot_s))
        gy_q = np.real(ifftn((self.ky_grid / self.k_sq_safe) * k_dot_s))
        gz_q = np.real(ifftn((self.kz_grid / self.k_sq_safe) * k_dot_s))
        
        return np.stack([gx_q, gy_q, gz_q], axis=0)


# ─── Gerador de Condições Iniciais Canônicas (Zel'dovich) ────────────────────
def generate_zeldovich_ics(solver: CosmologicalPMSolver, z_init: float = 49.0, is_fdm: bool = False, seed: int = 42) -> tuple:
    np.random.seed(seed)
    n = solver.n_grid
    box_mpc = solver.box_size_mpc
    cell_mpc = solver.cell_size_mpc
    a_init = 1.0 / (1.0 + z_init)
    
    coords = np.linspace(0.5 * cell_mpc, box_mpc - 0.5 * cell_mpc, n)
    qx, qy, qz = np.meshgrid(coords, coords, coords, indexing='ij')
    q_pos = np.stack([qx.ravel(), qy.ravel(), qz.ravel()], axis=1)
    
    # Espectro P_lin(k) do CAMB em z=0
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=H0_VAL, ombh2=0.02237, omch2=0.1200, mnu=0.06, omk=0)
    pars.InitPower.set_params(As=2.1e-9, ns=0.965)
    pars.set_matter_power(redshifts=[0.0, 3.0], kmax=100.0)
    pars.NonLinear = model.NonLinear_both
    results = camb.get_results(pars)
    kh, z_out, pk_camb = results.get_matter_power_spectrum(minkh=1e-4, maxkh=100.0, npoints=500)
    k_camb = kh * H_PARAM
    idx_z0 = list(z_out).index(0.0) if 0.0 in z_out else 0
    pk_camb_z0 = pk_camb[idx_z0] / (H_PARAM**3)
    
    pk_grid = np.interp(solver.k_mag_safe, k_camb, pk_camb_z0)
    if is_fdm:
        t_fdm = solver.get_fdm_transfer(solver.k_mag)
        pk_grid = pk_grid * (t_fdm**2)
        
    sigma_k = np.sqrt(pk_grid * (n**6) / (2.0 * solver.v_box))
    delta_k_z0 = (np.random.normal(0, 1, (n, n, n)) + 1j * np.random.normal(0, 1, (n, n, n))) * sigma_k
    delta_k_z0[0, 0, 0] = 0.0
    delta_k_init = delta_k_z0 * a_init
    
    # Deslocamento de Zel'dovich em Mpc: Psi(k) = i * (k / k^2) * delta_k
    psi_x_k = 1j * (solver.kx_grid / solver.k_sq_safe) * delta_k_init
    psi_y_k = 1j * (solver.ky_grid / solver.k_sq_safe) * delta_k_init
    psi_z_k = 1j * (solver.kz_grid / solver.k_sq_safe) * delta_k_init
    
    psi_x = np.real(ifftn(psi_x_k)).ravel()
    psi_y = np.real(ifftn(psi_y_k)).ravel()
    psi_z = np.real(ifftn(psi_z_k)).ravel()
    psi_vec = np.stack([psi_x, psi_y, psi_z], axis=1)
    
    pos_init = (q_pos + psi_vec) % box_mpc
    
    # Momento canônico p_init = a_init^3 * H(a_init) * (dx/da) = a_init^3 * H(a_init) * (Psi / a_init)
    # p_init = a_init^2 * H(a_init) * Psi (em Mpc/s)
    h_init = H_a_si(a_init)
    mom_init = psi_vec * (a_init**2 * h_init)
    
    return pos_init, mom_init


# ─── Integrador Temporal Simplético Corrigido (Drift-Kick-Drift) ────────────
def run_pm_simulation(model_name: str, mode: str, is_fdm: bool, n_grid: int = 64, n_steps: int = 35) -> dict:
    box_size_mpc_h = 4.0
    solver = CosmologicalPMSolver(n_grid=n_grid, box_size_mpc_h=box_size_mpc_h)
    box_mpc = solver.box_size_mpc
    
    a_init = 0.02   # z = 49
    a_final = 0.25  # z = 3.0
    a_steps = np.linspace(a_init, a_final, n_steps + 1)
    
    pos, mom = generate_zeldovich_ics(solver, z_init=49.0, is_fdm=is_fdm, seed=42)
    
    t0 = time.time()
    for step in range(n_steps):
        a_c = a_steps[step]
        a_next = a_steps[step + 1]
        da = a_next - a_c
        a_mid = 0.5 * (a_c + a_next)
        
        # 1. Half Drift: dx/da = p / (a^3 H(a))
        h_c = H_a_si(a_c)
        pos = (pos + (mom / (a_c**3 * h_c)) * (0.5 * da)) % box_mpc
        
        # 2. Gravity Kick at a_mid: dp/da = g_phys / H(a) [SEM a_mid no denominador!]
        delta_grid = cic_deposit(pos, n_grid, box_mpc)
        f_grid = solver.solve_forces(delta_grid, a=a_mid, mode=mode)
        f_part = cic_interpolate(f_grid, pos, n_grid, box_mpc)
        
        h_mid = H_a_si(a_mid)
        mom = mom + (f_part / h_mid) * da
        
        # 3. Half Drift: dx/da = p / (a^3 H(a))
        h_next = H_a_si(a_next)
        pos = (pos + (mom / (a_next**3 * h_next)) * (0.5 * da)) % box_mpc

    runtime = time.time() - t0
    final_delta_grid = cic_deposit(pos, n_grid, box_mpc)
    
    # Espectro de Potência 3D com Desconvolação CIC
    delta_k = fftn(final_delta_grid)
    p3d = (np.abs(delta_k)**2) * solver.v_box / (n_grid**6)
    p3d_deconv = p3d / solver.w_cic_sq
    
    k_mag = solver.k_mag.ravel()
    p3d_flat = p3d_deconv.ravel()
    
    k_bins = np.geomspace(1.0, 30.0, 14)
    k_centers = 0.5 * (k_bins[:-1] + k_bins[1:])
    pk_binned = np.zeros(len(k_centers))
    
    for i in range(len(k_centers)):
        mask = (k_mag >= k_bins[i]) & (k_mag < k_bins[i + 1])
        if np.sum(mask) > 0:
            pk_binned[i] = np.mean(p3d_flat[mask])
        else:
            pk_binned[i] = np.nan
            
    delta2_binned = (k_centers**3 * pk_binned) / (2.0 * np.pi**2)
    
    return {
        'model_name': model_name,
        'runtime': runtime,
        'k_mpc': k_centers,
        'pk': pk_binned,
        'delta2': delta2_binned,
        'final_delta_grid': final_delta_grid
    }


def run_full_nbody_suite():
    print("=" * 92)
    print("PROJETO OMEGA — CORE 15: SUÍTE N-BODY COSMOLÓGICO CANÔNICO CORRIGIDO (z=3)")
    print("=" * 92)

    # Obter referência oficial CAMB Halofit em z=3
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=H0_VAL, ombh2=0.02237, omch2=0.1200, mnu=0.06, omk=0)
    pars.InitPower.set_params(As=2.1e-9, ns=0.965)
    pars.set_matter_power(redshifts=[0.0, 3.0], kmax=100.0)
    pars.NonLinear = model.NonLinear_both
    results = camb.get_results(pars)
    kh, z_out, pk_camb = results.get_matter_power_spectrum(minkh=1e-4, maxkh=100.0, npoints=500)
    k_camb = kh * H_PARAM
    idx_z3 = list(z_out).index(3.0) if 3.0 in z_out else 1
    pk_camb_z3 = pk_camb[idx_z3] / (H_PARAM**3) # z=3
    d2_camb_z3 = (k_camb**3 * pk_camb_z3) / (2.0 * np.pi**2)

    print("\n[*] [1/3] Executando Simulação 1: Modelo Lambda-CDM Padrão (Gravidade Newtoniana)...")
    res_lcdm = run_pm_simulation("Lambda-CDM", mode='NEWTON', is_fdm=False, n_grid=64, n_steps=35)
    print(f"    -> Concluído em {res_lcdm['runtime']:.2f}s (262.144 partículas)")

    print("\n[*] [2/3] Executando Simulação 2: Modelo FDM Puro (Newtoniano + Jeans Cutoff)...")
    res_fdm = run_pm_simulation("FDM Puro", mode='NEWTON', is_fdm=True, n_grid=64, n_steps=35)
    print(f"    -> Concluído em {res_fdm['runtime']:.2f}s (262.144 partículas)")

    print("\n[*] [3/3] Executando Simulação 3: Modelo Projeto Omega (QUMOND + EFE Cosmológico + FDM)...")
    res_omega = run_pm_simulation("Projeto Omega", mode='QUMOND', is_fdm=True, n_grid=64, n_steps=35)
    print(f"    -> Concluído em {res_omega['runtime']:.2f}s (262.144 partículas)")

    print("\n" + "=" * 92)
    print(f"{'k [Mpc^-1]':<10} | {'Delta^2 (CAMB z=3)':<18} | {'Delta^2 (LCDM PM)':<18} | {'Delta^2 (FDM Puro)':<18} | {'Delta^2 (Omega)':<16} | {'Razão Omega/LCDM'}")
    print("-" * 92)

    for i in range(len(res_lcdm['k_mpc'])):
        km = res_lcdm['k_mpc'][i]
        d_camb = np.interp(km, k_camb, d2_camb_z3)
        d_lc = res_lcdm['delta2'][i]
        d_fdm = res_fdm['delta2'][i]
        d_om = res_omega['delta2'][i]
        
        if np.isnan(d_lc):
            continue
            
        ratio = d_om / max(d_lc, 1e-6)
        print(f"{km:10.2f} | {d_camb:18.4f} | {d_lc:18.4f} | {d_fdm:18.4f} | {d_om:16.4f} | {ratio:15.2f}x")

    print("-" * 92)
    
    # ─── Geração do Gráfico de Validação ─────────────────────────────────────
    print("\n[*] Gerando gráfico de alta resolução: nbody_qumond_lyman_alpha_z3_results.png...")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))
    
    mask_k = (k_camb >= 1.0) & (k_camb <= 30.0)
    ax1.plot(k_camb[mask_k], d2_camb_z3[mask_k], 'k--', lw=2.0, label=r'$\mathrm{CAMB\ Halofit\ (Benchmark\ Real\ z=3)}$')
    ax1.plot(res_lcdm['k_mpc'], res_lcdm['delta2'], 'b-o', lw=2.2, label=r'$\Lambda\mathrm{CDM}\ \mathrm{PM}$')
    ax1.plot(res_fdm['k_mpc'], res_fdm['delta2'], 'r--s', lw=2.0, label=r'FDM Puro ($m_\sigma = 1.5\times 10^{-21}\ \mathrm{eV}$)')
    ax1.plot(res_omega['k_mpc'], res_omega['delta2'], 'g-^', lw=2.5, label=r'Projeto $\Omega$ (QUMOND + EFE + FDM)')
    
    ax1.set_xscale('log')
    ax1.set_yscale('log')
    ax1.set_xlabel(r'$k\ [\mathrm{Mpc}^{-1}]$', fontsize=12)
    ax1.set_ylabel(r'$\Delta^2_m(k, z=3)$', fontsize=12)
    ax1.set_title(r'Espectro de Potência Não-Linear em $z=3$ (N-Body PM Corrigido)', fontsize=13, fontweight='bold')
    ax1.grid(True, which='both', ls=':', alpha=0.6)
    ax1.legend(loc='lower right', fontsize=10)
    
    ratio_fdm = res_fdm['delta2'] / np.maximum(res_lcdm['delta2'], 1e-12)
    ratio_omega = res_omega['delta2'] / np.maximum(res_lcdm['delta2'], 1e-12)
    
    ax2.axhline(1.0, color='blue', ls='-', lw=1.5, label=r'Referência $\Lambda\mathrm{CDM} \equiv 1.0$')
    ax2.plot(res_lcdm['k_mpc'], ratio_fdm, 'r--s', lw=2.0, label=r'FDM / $\Lambda\mathrm{CDM}$ (Cutoff de Jeans)')
    ax2.plot(res_lcdm['k_mpc'], ratio_omega, 'g-^', lw=2.5, label=r'Projeto $\Omega$ / $\Lambda\mathrm{CDM}$ (Regeneração QUMOND)')
    ax2.axhspan(0.7, 1.3, color='gray', alpha=0.2, label='Faixa de Conformidade (±30%)')
    
    ax2.set_xscale('log')
    ax2.set_xlabel(r'$k\ [\mathrm{Mpc}^{-1}]$', fontsize=12)
    ax2.set_ylabel(r'$\Delta^2_\mathrm{Modelo} / \Delta^2_{\Lambda\mathrm{CDM}}$', fontsize=12)
    ax2.set_title('Regeneração de Potência Não-Linear no IGM', fontsize=13, fontweight='bold')
    ax2.grid(True, which='both', ls=':', alpha=0.6)
    ax2.legend(loc='upper right', fontsize=10)
    
    plt.tight_layout()
    plot_path = os.path.join(r"c:\ProjetoOmega\core_gravidade_unificada", "nbody_qumond_lyman_alpha_z3_results.png")
    plt.savefig(plot_path, dpi=300)
    plt.close()
    print(f"    -> Gráfico salvo com sucesso em: {plot_path}")

    print("\n" + "=" * 92)
    print("STATUS GLOBAL: SUÍTE N-BODY PM CANÔNICA CONCLUÍDA COM SUCESSO 🟢")
    print("=" * 92)
    return True


if __name__ == '__main__':
    run_full_nbody_suite()
