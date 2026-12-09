"""Microkinetic model of H-CHA dealumination by sequential water hydrolysis.

Reaction network (``*`` = Bronsted acid site, i = 1..4)::

    H2O(g) + [state i-1]  <->  H2O_i*         (adsorption,   Keq_i)
    H2O_i*                <->  OH_i*          (hydrolysis,   k_surf_i / k_surf_i_minus)

    state 0 = empty site, state i = OH_i*; step 4 hydrolysis is irreversible
    and OH_4* is the extra-framework aluminium (EFAl) species.

Coverage vector ``theta`` (length 8)::

    [H2O_1*, OH_1*, H2O_2*, OH_2*, H2O_3*, OH_3*, H2O_4*, OH_4*]
"""

from dataclasses import dataclass
from typing import List, Sequence, Tuple

import numpy as np
from scipy.integrate import solve_ivp

from . import parameters as p
from .thermo import calc_entropy

N_SPECIES = 8
SPECIES = ["H2O_1*", "OH_1*", "H2O_2*", "OH_2*",
           "H2O_3*", "OH_3*", "H2O_4*", "OH_4* (EFAl)"]

E_ADS = [p.E_ADS_1H2O, p.E_ADS_2H2O, p.E_ADS_3H2O, p.E_ADS_4H2O]
E_FWD = [p.E_1F, p.E_2F, p.E_3F, p.E_4F]
E_BWD = [p.E_1B, p.E_2B, p.E_3B, p.E_4B]

# Default integration settings (same as the original notebook)
T_START = 0.01      # s
T_END = 1e7         # s
T_STEP = 10         # s, spacing of the original t_eval grid
# Last point of np.arange(0.01, 1e7, 10): the time the "final" coverages
# in the original notebook correspond to.
T_FINAL_EVAL = T_START + T_STEP * (np.ceil((T_END - T_START) / T_STEP) - 1)


@dataclass
class RateConstants:
    k_ads: float
    k_des: List[float]          # steps 1-4
    k_surf: List[float]         # forward hydrolysis, steps 1-4
    k_surf_minus: List[float]   # backward hydrolysis, steps 1-4


def calc_rate_constants(T: float, P: float) -> RateConstants:
    """Forward and backward rate constants at temperature T (K), pressure P (Pa)."""
    s = calc_entropy(T, P)
    RT = p.R * T

    # Initial state of adsorption step i: bare site (i=1) or OH_{i-1}* (i>1)
    s_initial = [s.bas] + s.final[:3]
    keq = [np.exp((-E_ADS[i] + ((s.ads[i] + s.tr) - (s.gas + s_initial[i]))) / RT)
           for i in range(4)]

    # Hertz-Knudsen adsorption
    k_ads = P * p.SITE_AREA / np.sqrt(2 * np.pi * p.M_WATER_ADS * p.KB_ADS * T)
    k_des = [k_ads / k for k in keq]

    # Transition-state theory for hydrolysis
    nu_r = p.KB_ADS / p.H_ADS
    k_surf = [nu_r * T * np.exp((s.ts[i] - (s.ads[i] + s.tr)) / RT) * np.exp(-E_FWD[i] / RT)
              for i in range(4)]
    k_surf_minus = [nu_r * T * np.exp((s.ts[i] - s.final[i]) / RT) * np.exp(-E_BWD[i] / RT)
                    for i in range(4)]

    return RateConstants(k_ads, k_des, k_surf, k_surf_minus)


def get_rates(theta: Sequence[float], T: float, P: float,
              k: RateConstants = None) -> List[float]:
    """Net rates of the 8 elementary steps for coverages ``theta``.

    ``rate[7]`` (irreversible hydrolysis to OH_4*) is the dealumination rate.
    Note: ``k_ads`` already contains P; the adsorption rate is ``k_ads * P``
    exactly as in the original notebook.
    """
    if k is None:
        k = calc_rate_constants(T, P)
    th = theta
    empty = 1.0 - sum(th[:N_SPECIES])

    occupied_before = [empty, th[1], th[3], th[5]]   # site / OH_{i-1}*
    rate = [0.0] * N_SPECIES
    for i in range(4):
        h2o, oh = th[2 * i], th[2 * i + 1]
        rate[2 * i] = k.k_ads * P * occupied_before[i] - k.k_des[i] * h2o
        if i < 3:
            rate[2 * i + 1] = k.k_surf[i] * h2o - k.k_surf_minus[i] * oh
        else:
            rate[2 * i + 1] = k.k_surf[i] * h2o   # irreversible last step
    return rate


def odes(t: float, theta: Sequence[float], T: float, P: float,
         k: RateConstants) -> List[float]:
    """d(theta)/dt for the 8 surface species."""
    r = get_rates(theta, T, P, k)
    return [r[i] - r[i + 1] for i in range(N_SPECIES - 1)] + [r[-1]]


def solve(T: float, P: float, theta0: Sequence[float] = None,
          t_eval: np.ndarray = None,
          t_span: Tuple[float, float] = (T_START, T_END)):
    """Integrate the model (BDF) and return ``(times, coverages)``.

    ``coverages`` has shape ``(len(times), 8)``. By default only the final
    time point of the original notebook's grid is returned, which is all
    the steady-state / end-point analyses need.
    """
    if theta0 is None:
        theta0 = [0.0] * N_SPECIES
    if t_eval is None:
        t_eval = np.array([T_FINAL_EVAL])
    k = calc_rate_constants(T, P)
    sol = solve_ivp(lambda t, y: odes(t, y, T, P, k), t_span, theta0,
                    method="BDF", t_eval=t_eval)
    if not sol.success:
        raise RuntimeError(f"ODE solver failed at T={T} K, P={P} Pa: {sol.message}")
    return sol.t, sol.y.T


def final_coverages(T: float, P: float, theta0: Sequence[float] = None) -> np.ndarray:
    """Coverages at the end of the integration window."""
    return solve(T, P, theta0)[1][-1]


def dealumination_rate(T: float, P: float, theta0: Sequence[float] = None) -> float:
    """Rate of the final (EFAl-forming) step at the end of the integration window."""
    theta_f = final_coverages(T, P, theta0)
    return get_rates(theta_f, T, P)[-1]
