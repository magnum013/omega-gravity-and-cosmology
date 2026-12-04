"""
Integrador Simplético de Órbitas Galácticas em Unidades Naturais (kpc, km/s, Gyr).
Projeto Ômega — Paper 3B.
"""

import numpy as np
from typing import Dict, Any


class GalacticOrbitIntegrator:
    """
    Integra a dinâmica orbital em potencial galáctico em unidades galácticas naturais:
    - Comprimento: 1 kpc
    - Velocidade: 1 km/s
    - Tempo: 1 unit = 1 kpc / (1 km/s) ≈ 0.9778 Gyr ≈ 977.8 Myr
    - H0 ≈ 70 km/s/Mpc = 0.070 (km/s)/kpc = 0.070 unit^-1
    """

    def __init__(self, v_circ: float = 230.0, r0: float = 8.0, h0_nat: float = 0.070):
        self.v_circ = v_circ  # km/s
        self.r0 = r0          # kpc
        self.h0 = h0_nat      # 1/unit_time (≈ 0.070)

    def acceleration(self, pos: np.ndarray, vel: np.ndarray, mem_state: np.ndarray, alpha_mem: float) -> np.ndarray:
        """
        Calcula a aceleração total: gravitação local + termo de memória causal
        """
        r = np.linalg.norm(pos)
        if r < 1e-6:
            a_loc = np.zeros_like(pos)
        else:
            # Curva plana padrão: nabla Phi = (v_circ^2 / r^2) * pos
            a_loc = -(self.v_circ**2 / r**2) * pos

        a_mem = -alpha_mem * mem_state if alpha_mem > 0.0 else np.zeros_like(pos)
        return a_loc + a_mem

    def integrate(self, t_max: float, n_steps: int = 4000, alpha_mem: float = 0.0) -> Dict[str, Any]:
        """
        Integração simplética via Velocity-Verlet com evolução de memória:
        """
        dt = t_max / n_steps
        t_arr = np.linspace(0, t_max, n_steps)

        pos_arr = np.zeros((n_steps, 2), dtype=np.float64)
        vel_arr = np.zeros((n_steps, 2), dtype=np.float64)
        a_mem_arr = np.zeros((n_steps, 2), dtype=np.float64)

        # Condições iniciais circulares
        pos_arr[0] = np.array([self.r0, 0.0])
        vel_arr[0] = np.array([0.0, self.v_circ])

        decay = np.exp(-self.h0 * dt)
        mem_state = np.zeros(2, dtype=np.float64)

        # Aceleração inicial
        a_current = self.acceleration(pos_arr[0], vel_arr[0], mem_state, alpha_mem)

        for i in range(n_steps - 1):
            pos = pos_arr[i]
            vel = vel_arr[i]

            # 1. Meio-passo de velocidade
            v_half = vel + 0.5 * a_current * dt

            # 2. Passo completo de posição
            pos_next = pos + v_half * dt

            # 3. Atualização do estado de memória
            if alpha_mem > 0.0:
                mem_state = mem_state * decay + 0.5 * (vel + v_half) * dt
                a_mem_arr[i + 1] = -alpha_mem * mem_state

            # 4. Nova aceleração
            a_next = self.acceleration(pos_next, v_half, mem_state, alpha_mem)

            # 5. Segundo meio-passo de velocidade
            vel_next = v_half + 0.5 * a_next * dt

            pos_arr[i + 1] = pos_next
            vel_arr[i + 1] = vel_next
            a_current = a_next

        radii = np.linalg.norm(pos_arr, axis=1)

        return {
            "t_arr": t_arr,
            "pos_arr": pos_arr,
            "vel_arr": vel_arr,
            "radii": radii,
            "a_mem_arr": a_mem_arr,
            "r_initial": float(radii[0]),
            "r_final": float(radii[-1]),
            "delta_r_total": float(radii[-1] - radii[0])
        }
