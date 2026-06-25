"""
Minimal three-state q-eAON model used in the worked example of the manuscript
(Fig. 5 and Supplementary Table 2).

States: normal x0 -> initiated x1 -> malignant attractor a.
Field variable phi1(t) = fraction of the target epithelial field occupied by
initiated clones. The model is the manuscript's Eq. (1):

    dphi1/dt = nu01 (1 - phi1) + s1 phi1 (1 - phi1)
    Lambda(tau) = N * nu1a * p_est * integral_0^tau phi1(t) dt
    P_AO(tau)  = 1 - exp(-Lambda(tau))

A genotoxic initiator (I) multiplies the mutational rates nu01 and nu1a; a
non-genotoxic promoter (P) raises the selection coefficient s1 and the malignant
establishment probability p_est. The STATIC AOP/AON comparator freezes the
selection layer (s1, p_est held at baseline): only the genotoxic channel responds
to exposure. Parameter values are Supplementary Table 1.
"""
from __future__ import annotations
import numpy as np
from scipy.integrate import solve_ivp

# ---- Supplementary Table 1: illustrative parameters (time in years) ----
BASE = dict(nu01=4e-6, nu1a=2e-6, s1=0.03, p_est=0.08)
I_FOLD   = 5.0      # genotoxic initiator multiplies nu01 and nu1a
P_S1      = 0.10    # promoter raises s1
P_PEST    = 0.28    # promoter raises p_est
N        = 1e6      # target-field size (cells)
TAU      = 70.0     # life course (years)
WINDOW   = (10.0, 60.0)   # adult exposure window

SCENARIOS = ["baseline", "I", "P", "I+P", "I->P", "P->I"]

def _exposure(t: float, scenario: str):
    """Return (I_on, P_on) booleans for a scenario at age t."""
    a, b = WINDOW; mid = (a + b) / 2.0
    I = P = False
    if scenario == "I":      I = a <= t < b
    elif scenario == "P":    P = a <= t < b
    elif scenario == "I+P":  I = P = a <= t < b
    elif scenario == "I->P": I = a <= t < mid; P = mid <= t < b
    elif scenario == "P->I": P = a <= t < mid; I = mid <= t < b
    return I, P

def _rates(t: float, scenario: str, model: str):
    n01, n1a, s1, pe = BASE["nu01"], BASE["nu1a"], BASE["s1"], BASE["p_est"]
    I, P = _exposure(t, scenario)
    if I:                      # genotoxic channel (visible to both models)
        n01 *= I_FOLD; n1a *= I_FOLD
    if model == "eaon" and P:  # selection layer (eAON only)
        s1 = P_S1; pe = P_PEST
    return n01, n1a, s1, pe

def lifetime_risk(scenario: str, model: str, tau: float = TAU):
    """Life-course probability of malignant transformation."""
    def rhs(t, y):
        phi = min(max(y[0], 0.0), 1.0)
        n01, n1a, s1, pe = _rates(t, scenario, model)
        return [n01 * (1 - phi) + s1 * phi * (1 - phi), N * n1a * pe * phi]
    sol = solve_ivp(rhs, [0.0, tau], [0.0, 0.0], max_step=0.1, rtol=1e-9, atol=1e-12)
    return 1.0 - np.exp(-sol.y[1, -1])

def phi_trajectory(scenario: str, model: str, ages):
    def rhs(t, y):
        phi = min(max(y[0], 0.0), 1.0)
        n01, n1a, s1, pe = _rates(t, scenario, model)
        return [n01 * (1 - phi) + s1 * phi * (1 - phi), N * n1a * pe * phi]
    sol = solve_ivp(rhs, [0.0, ages[-1]], [0.0, 0.0], max_step=0.1,
                    rtol=1e-9, atol=1e-12, dense_output=True)
    return sol.sol(ages)[0]

def shapley_mixture():
    """Order-independent Shapley apportionment of the I+P mixture risk
    (above background) between the genotoxic initiator and the promoter."""
    v = {  # value = lifetime risk with the given subset present
        "":   lifetime_risk("baseline", "eaon"),
        "I":  lifetime_risk("I", "eaon"),
        "P":  lifetime_risk("P", "eaon"),
        "IP": lifetime_risk("I+P", "eaon"),
    }
    phi_I = 0.5 * ((v["I"] - v[""]) + (v["IP"] - v["P"]))
    phi_P = 0.5 * ((v["P"] - v[""]) + (v["IP"] - v["I"]))
    total = phi_I + phi_P
    return {"phi_I": phi_I, "phi_P": phi_P, "promoter_share": phi_P / total,
            "background": v[""], "mixture_total": v["IP"]}
