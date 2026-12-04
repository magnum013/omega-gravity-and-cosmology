"""
Paper 3B: Non-Markovian Galactic Dynamics & Cosmic Horizon Coupling.
Projeto Ômega — Ocean Systems Research Division.
"""

from .constants import H0_SI, A0_OMEGA, C_LIGHT, G_NEWTON, LAMBDA_F
from .bridge_operator import BridgeOperator
from .orbit_integrator import GalacticOrbitIntegrator
from .poincare_holonomy import compute_poincare_returns

__all__ = [
    "H0_SI",
    "A0_OMEGA",
    "C_LIGHT",
    "G_NEWTON",
    "LAMBDA_F",
    "BridgeOperator",
    "GalacticOrbitIntegrator",
    "compute_poincare_returns",
]
