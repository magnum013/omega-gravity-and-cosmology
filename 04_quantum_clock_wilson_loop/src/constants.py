"""
Constantes físicas e parâmetros de horizonte do Paper 3B.
Projeto Ômega — Divisão de Pesquisas Cosmológicas.
"""

import numpy as np

# Velocidade da luz no vácuo (m/s)
C_LIGHT = 299792458.0

# Constante gravitacional de Newton (m^3 kg^-1 s^-2)
G_NEWTON = 6.67430e-11

# Parâmetro de Hubble canônico (H0 = 70 km/s/Mpc em s^-1)
# 70 km/s / (3.085677581e19 km) ≈ 2.268e-18 s^-1
H0_SI = 70.0 * 1e3 / (3.085677581e22)

# Tempo de horizonte cósmico tau_H = 1/H0 (segundos e anos)
TAU_HORIZON_S = 1.0 / H0_SI
TAU_HORIZON_YR = TAU_HORIZON_S / (365.25 * 86400.0)

# Fator de acoplamento geométrico de Fernandes (Volume IV, Cap. 6)
LAMBDA_F = 1.0 / (2.0 * np.pi)

# Aceleração crítica de horizonte (m/s^2)
# a0 = lambda_F * c * H0 ≈ 1.20e-10 m/s^2
A0_OMEGA = LAMBDA_F * C_LIGHT * H0_SI
A0_SI = A0_OMEGA

# Conversões astronômicas
KPC_TO_M = 3.085677581e19
MSUN_TO_KG = 1.98847e30
MYR_TO_S = 1e6 * 365.25 * 86400.0
GYR_TO_S = 1e9 * 365.25 * 86400.0

# Constante de escala reduzida do vácuo informacional hbar_Omega (adimensionalizada ou J.s)
HBAR_OMEGA = 1.0  # Normalização unitária canônica no grupo U(1)
