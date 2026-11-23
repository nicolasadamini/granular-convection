"""N_f law v2 (note 06) as a function, for plotting without rerunning scaling2.py."""
import numpy as np
from bball import flight


def J_qs(G):
    f = flight(G)
    if f is None:
        return 1.0
    if not f["period1"]:
        return 0.0
    return float(np.clip(1 + f["u_land"] / (2 * np.pi), 0, 1))


def Nf_model(G, H, S):
    """S: dict from results/scaling_law_v2.json (kappa, rho, F_inf, j)."""
    return S["kappa"] * S["rho"] * H * S["F_inf"] * np.exp(-J_qs(G) / S["j"])
