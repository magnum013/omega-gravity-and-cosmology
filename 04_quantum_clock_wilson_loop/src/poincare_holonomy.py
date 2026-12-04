"""
Seção de Poincaré e Cálculo da Holonomia Secular.
Projeto Ômega — Paper 3B.
"""

import numpy as np
from typing import List, Dict, Any


def compute_poincare_returns(t_arr: np.ndarray, pos_arr: np.ndarray, vel_arr: np.ndarray) -> Dict[str, Any]:
    """
    Calcula as passagens pela seção transversal de Poincaré Sigma:
    Sigma = { (x, y) | y = 0, x > 0, vy > 0 } (cruzamento do semi-eixo x positivo no sentido anti-horário).
    """
    n = len(t_arr)
    crossings = []

    for i in range(1, n):
        # Condição de cruzamento de y = 0 de baixo para cima (y_{i-1} < 0 <= y_i) com x > 0
        if pos_arr[i - 1, 1] < 0.0 and pos_arr[i, 1] >= 0.0 and pos_arr[i, 0] > 0.0:
            # Interpolação linear precisa do instante de cruzamento
            y0, y1 = pos_arr[i - 1, 1], pos_arr[i, 1]
            frac = -y0 / (y1 - y0 + 1e-30)

            t_cross = t_arr[i - 1] + frac * (t_arr[i] - t_arr[i - 1])
            x_cross = pos_arr[i - 1, 0] + frac * (pos_arr[i, 0] - pos_arr[i - 1, 0])
            vx_cross = vel_arr[i - 1, 0] + frac * (vel_arr[i, 0] - vel_arr[i - 1, 0])
            vy_cross = vel_arr[i - 1, 1] + frac * (vel_arr[i, 1] - vel_arr[i - 1, 1])

            crossings.append({
                "index": i,
                "t": t_cross,
                "r": x_cross,
                "vr": vx_cross,
                "vphi": vy_cross
            })

    if len(crossings) < 2:
        return {
            "num_revolutions": len(crossings),
            "crossings": crossings,
            "delta_r_per_orbit": [],
            "mean_delta_r": 0.0
        }

    # Calcula a diferença entre revoluções consecutivas Delta r_k = r_{k+1} - r_k
    delta_r_list = []
    periods_list = []
    for k in range(len(crossings) - 1):
        dr = crossings[k + 1]["r"] - crossings[k]["r"]
        period = crossings[k + 1]["t"] - crossings[k]["t"]
        delta_r_list.append(dr)
        periods_list.append(period)

    return {
        "num_revolutions": len(crossings),
        "crossings": crossings,
        "delta_r_per_orbit": delta_r_list,
        "periods": periods_list,
        "mean_delta_r": float(np.mean(delta_r_list)),
        "std_delta_r": float(np.std(delta_r_list))
    }
