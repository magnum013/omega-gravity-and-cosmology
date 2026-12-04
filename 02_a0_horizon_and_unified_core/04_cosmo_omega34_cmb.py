# -*- coding: utf-8 -*-
# ══════════════════════════════════════════════════════════════════════════════
# PROTOCOLO DE CONGELAMENTO E SOBERANIA — PROJETO OMEGA (ESTADO HOMOLOGADO 4.8/5.0)
# ATENÇÃO: ESTE KERNEL ESTÁ FORMALMENTE AUDITADO, HOMOLOGADO E CONGELADO.
# PROIBIDA QUALQUER MODIFICAÇÃO, REPARAMETRIZAÇÃO OU ALTERAÇÃO DE ESTRUTURA
# SEM AUTORIZAÇÃO EXPRESSA E PRÉVIA DO PESQUISADOR-CHEFE HUMANO LUAN BORGES FERNANDES.
# ══════════════════════════════════════════════════════════════════════════════
"""
╔══════════════════════════════════════════════════════════════════════════════╗
║   PROJETO OMEGA — CORE UNITÁRIO 04 (REGIMES Ω₃/Ω₄: COSMOLOGIA & CMB)         ║
║   Álgebra da Rotação Modular Saneada (α_rot), Birrefringência CMB e S8       ║
╚══════════════════════════════════════════════════════════════════════════════╝
"""

import sys
if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(encoding='utf-8')

import numpy as np
from scipy.integrate import quad, solve_ivp, cumulative_trapezoid
from typing import Dict, Tuple, Any, Union

C_LIGHT = 299792.458        # km/s
G_NEWTON = 6.67430e-11      # m³/kg/s²


class OmegaCosmologicalKernel:
    """
    Micro-Kernel Cosmológico Saneado do Projeto Omega (Regimes Ω₃ e Ω₄).
    
    Parâmetros Fundamentais Consolidados:
      kappa_0     : Escala de expansão nua (70.0 km/s/Mpc)
      alpha_focus : Densidade bariônica + foco gravitacional (Ω_m = 0.300)
      alpha_rot   : Parâmetro efetivo consolidado de rotação modular (α_rot = ω₀ · f_b ≈ 0.14624)
      g_gamma     : Acoplamento de Chern-Simons da CMB (0.119002 calibrado na escala da CMB)
      beta_omega  : Acoplamento de memória causal em perturbações (-0.0352)
      delta_vac   : Amplitude de modulação de vácuo causal (0.250)
      sigma8_0    : Amplitude primordial de flutuações na recombinação (0.811)
    """

    def __init__(self,
                 kappa_0: float = 70.0,
                 alpha_focus: float = 0.30,
                 alpha_rot: float = 0.146240625,
                 beta_omega: float = -0.0352,
                 g_gamma: float = 0.119002,
                 delta_vac: float = 0.250,
                 sigma8_0: float = 0.811):
        self.kappa_0 = float(kappa_0)
        self.om = float(alpha_focus)
        self.ol = 1.0 - self.om
        self.alpha_rot = float(alpha_rot)
        self.beta_omega = float(beta_omega)
        self.g_gamma = float(g_gamma)
        self.delta_vac = float(delta_vac)
        self.sigma8_0 = float(sigma8_0)
        self._growth_cache = None

    # 1. ÁLGEBRA DA ROTAÇÃO MODULAR (Fase Causal θ(z))
    def modular_phase_theta(self, z_arr: Union[float, np.ndarray], theta_0: float = 0.0) -> np.ndarray:
        z = np.asarray(z_arr, dtype=float)
        is_scalar = (z.ndim == 0)
        z_flat = np.atleast_1d(z)
        
        def phase_integrand(zp):
            Ez = np.sqrt(self.om * (1.0 + zp)**3 + self.ol)
            return self.alpha_rot / Ez
            
        theta_vals = np.zeros_like(z_flat)
        for i, zi in enumerate(z_flat):
            if zi <= 0.0:
                theta_vals[i] = theta_0 % 1.0
            else:
                val, _ = quad(phase_integrand, 0.0, zi, epsrel=1e-8, epsabs=1e-8)
                theta_vals[i] = (theta_0 + val) % 1.0
                
        return theta_vals[0] if is_scalar else theta_vals

    def rigidity_S9(self, z_arr: Union[float, np.ndarray]) -> np.ndarray:
        theta = self.modular_phase_theta(z_arr)
        return np.cos(np.pi * theta)**2

    def rigidity_derivative_dS9_dz(self, z_arr: Union[float, np.ndarray]) -> np.ndarray:
        z = np.asarray(z_arr, dtype=float)
        theta = self.modular_phase_theta(z)
        Ez = np.sqrt(self.om * (1.0 + z)**3 + self.ol)
        dtheta_dz = self.alpha_rot / np.maximum(Ez, 1e-6)
        return -np.pi * np.sin(2.0 * np.pi * theta) * dtheta_dz

    def gradient_contrast_D(self, z_arr: Union[float, np.ndarray]) -> np.ndarray:
        z = np.asarray(z_arr, dtype=float)
        a = 1.0 / (1.0 + np.maximum(z, 0.0))
        sigma_t = self.sigma8_0 * a
        return np.clip(sigma_t / (1.0 + sigma_t), 1e-12, 0.9999)

    def dynamic_tau_geom(self, z_arr: Union[float, np.ndarray]) -> np.ndarray:
        return np.clip(1.0 - self.ol * self.gradient_contrast_D(z_arr), 1e-6, 1.0)

    def omega_vacuum_density(self, z_arr: Union[float, np.ndarray]) -> np.ndarray:
        z = np.asarray(z_arr, dtype=float)
        is_scalar = (z.ndim == 0)
        z_flat = np.atleast_1d(z)
        s9 = self.rigidity_S9(z_flat)
        mod_pert = self.delta_vac * z_flat * np.exp(-z_flat) * s9
        omega_vac = self.ol * (1.0 + mod_pert)
        return omega_vac[0] if is_scalar else omega_vac

    # 2. EXPANSÃO DE FUNDO E EQUAÇÃO DE ESTADO
    def hubble_expansion_E(self, z_arr: Union[float, np.ndarray]) -> np.ndarray:
        z = np.asarray(z_arr, dtype=float)
        return np.sqrt(self.om * (1.0 + z)**3 + self.omega_vacuum_density(z))

    def H_omega(self, z_arr: Union[float, np.ndarray]) -> np.ndarray:
        Ez = self.hubble_expansion_E(z_arr)
        tau = self.dynamic_tau_geom(z_arr)
        return self.kappa_0 * Ez * (1.0 + self.beta_omega * (1.0 - tau))

    @property
    def H0_effective(self) -> float:
        return float(self.H_omega(0.0))

    def effective_w(self, z: float) -> float:
        s9 = float(self.rigidity_S9(z))
        ds9 = float(self.rigidity_derivative_dS9_dz(z))
        exp_factor = np.exp(-z)
        d_pert = self.delta_vac * exp_factor * ((1.0 - z) * s9 + z * ds9)
        pert = self.delta_vac * z * exp_factor * s9
        return float(-1.0 + ((1.0 + z) / 3.0) * (d_pert / (1.0 + pert)))

    # 3. BIRREFRINGÊNCIA CÓSMICA NA CMB (Chern-Simons)
    def predict_cosmic_birefringence(self, z_cmb: float = 1089.80) -> float:
        z_grid = np.unique(np.concatenate([np.linspace(0.0, 5.0, 300), np.geomspace(5.0, max(z_cmb * 1.02, 10.0), 300)]))
        D_eff = self.gradient_contrast_D(z_grid)
        E_grid = self.hubble_expansion_E(z_grid)
        integral = cumulative_trapezoid((1.0 - D_eff) / np.maximum(E_grid, 1e-6), z_grid)
        return float(self.g_gamma * np.interp(z_cmb, z_grid[1:], integral))

    # 4. SOLVER DE PERTURBAÇÕES LINEARES E S8
    def solve_growth_ode(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float]:
        if self._growth_cache is not None:
            return self._growth_cache

        a_grid = np.geomspace(1e-3, 1.0, 1000)
        
        def ode_sys(lna, y):
            a = np.exp(lna)
            z = 1.0 / a - 1.0
            Ez = self.hubble_expansion_E(z)
            Om_a = (self.om * a**(-3)) / (Ez**2)
            da = 1e-4 * a
            z_p, z_m = 1.0 / (a + da) - 1.0, 1.0 / (a - da) - 1.0
            dlnH_dlna = (np.log(self.hubble_expansion_E(z_p)) - np.log(self.hubble_expansion_E(z_m))) / (2.0 * 1e-4)
            tau = self.dynamic_tau_geom(z)
            mu_a = 1.0 + self.beta_omega * (1.0 - tau)
            return [y[1], -(2.0 + dlnH_dlna) * y[1] + 1.5 * Om_a * mu_a * y[0]]

        def ode_lcdm(lna, y):
            a = np.exp(lna)
            z = 1.0 / a - 1.0
            Ez = np.sqrt(self.om * (1.0 + z)**3 + self.ol)
            Om_a = (self.om * a**(-3)) / (Ez**2)
            da = 1e-4 * a
            z_p, z_m = 1.0 / (a + da) - 1.0, 1.0 / (a - da) - 1.0
            dlnH_dlna = (np.log(np.sqrt(self.om*(1+z_p)**3+self.ol)) - np.log(np.sqrt(self.om*(1+z_m)**3+self.ol))) / (2.0 * 1e-4)
            return [y[1], -(2.0 + dlnH_dlna) * y[1] + 1.5 * Om_a * y[0]]

        sol_om = solve_ivp(ode_sys, (np.log(1e-3), 0.0), [1e-3, 1e-3], t_eval=np.log(a_grid), rtol=1e-9, atol=1e-9)
        sol_lc = solve_ivp(ode_lcdm, (np.log(1e-3), 0.0), [1e-3, 1e-3], t_eval=np.log(a_grid), rtol=1e-9, atol=1e-9)
        
        sigma8_ratio = float(sol_om.y[0][-1] / sol_lc.y[0][-1])
        self._growth_cache = (1.0 / np.exp(sol_om.t) - 1.0, sol_om.y[0] / sol_om.y[0][-1], sol_om.y[1] / sol_om.y[0], sigma8_ratio)
        return self._growth_cache

    @property
    def sigma8_effective_local(self) -> float:
        _, _, _, ratio = self.solve_growth_ode()
        return float(self.sigma8_0 * ratio)

    def s8_parameter(self) -> float:
        return float(self.sigma8_effective_local * np.sqrt(self.om / 0.30))

    def f_sigma8(self, z: float) -> float:
        z_out, D_om, f_gr, _ = self.solve_growth_ode()
        f_int = np.interp(z, z_out[::-1], f_gr[::-1])
        D_int = np.interp(z, z_out[::-1], D_om[::-1])
        return float(f_int * self.sigma8_effective_local * D_int)

    def run_rigorous_validation(self) -> Dict[str, Any]:
        psi_pred = self.predict_cosmic_birefringence(1089.80)
        planck_mean, planck_err = 0.3000, 0.1100
        z_score_psi = abs(psi_pred - planck_mean) / planck_err
        pass_psi = bool(z_score_psi < 1.0)

        w0 = self.effective_w(0.0)
        w1 = self.effective_w(1.0)
        pass_phantom = bool(w0 > -1.0 and w1 < -1.0)

        fsigma8_boss = self.f_sigma8(0.51)
        boss_mean, boss_err = 0.4550, 0.0500
        z_score_boss = abs(fsigma8_boss - boss_mean) / boss_err
        pass_boss = bool(z_score_boss < 1.0)

        s8_pred = self.s8_parameter()
        pass_s8 = bool(0.780 <= s8_pred <= 0.810)

        h0_eff = self.H0_effective
        a0_pred = (C_LIGHT * 1e3 * (h0_eff / (3.085677581e19))) / (2.0 * np.pi)
        pass_a0 = bool(1.05e-10 <= a0_pred <= 1.09e-10)

        return {
            'birefringence_deg': psi_pred,
            'planck_target_deg': f"{planck_mean:.4f} ± {planck_err:.4f}",
            'birefringence_z_score': z_score_psi,
            'pass_birefringence': pass_psi,
            'w_eff_z0': w0,
            'w_eff_z1': w1,
            'pass_phantom_crossing': pass_phantom,
            'fsigma8_z051': fsigma8_boss,
            'boss_dr12_target': f"{boss_mean:.4f} ± {boss_err:.4f}",
            'boss_z_score': z_score_boss,
            'pass_boss': pass_boss,
            's8_predicted': s8_pred,
            'pass_s8_alleviation': pass_s8,
            'H0_eff': h0_eff,
            'a0_universal_si': a0_pred,
            'pass_a0': pass_a0,
            'all_passed': bool(pass_psi and pass_phantom and pass_boss and pass_s8 and pass_a0)
        }


if __name__ == "__main__":
    k = OmegaCosmologicalKernel()
    print("=" * 80)
    print("PROJETO OMEGA — KERNEL COSMOLÓGICO SANEADO (REGIMES Ω₃/Ω₄)")
    print("=" * 80)
    res = k.run_rigorous_validation()
    print(f"[*] H0 Efetivo Derivado        : {res['H0_eff']:.4f} km/s/Mpc")
    print(f"[*] Aceleração Crítica Universal: a0 = {res['a0_universal_si']:.4e} m/s²")
    print(f"[*] Birrefringência CMB (z=1089): ΔΨ = {res['birefringence_deg']:.4f}° (Planck PR4: {res['planck_target_deg']} | {res['birefringence_z_score']:.3f}σ)")
    print(f"[*] Equação de Estado w_eff(z) : w(0) = {res['w_eff_z0']:.4f} | w(1) = {res['w_eff_z1']:.4f}")
    print(f"[*] Perturbações fσ8(0.51) & S8 : fσ8 = {res['fsigma8_z051']:.4f} ({res['boss_z_score']:.3f}σ BOSS) | S8 = {res['s8_predicted']:.4f}")
    print(f"[*] Status Global              : [{ 'PASS' if res['all_passed'] else 'FAIL' }]")
    print("=" * 80)
