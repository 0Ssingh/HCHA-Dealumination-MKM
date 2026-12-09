"""Analyses from the original notebook. Each returns plain numpy data so it can
be plotted or saved independently."""

from typing import Dict, Sequence, Tuple

import numpy as np

from .model import T_END, T_START, dealumination_rate, final_coverages, get_rates, solve


def temperature_sweep(temperatures: Sequence[float], P: float) -> Dict[str, np.ndarray]:
    """Final coverages and dealumination rate as a function of temperature."""
    cov, rate = [], []
    for T in temperatures:
        th = final_coverages(T, P)
        cov.append(th)
        rate.append(get_rates(th, T, P)[-1])
    cov = np.array(cov)
    return {"T": np.asarray(temperatures), "coverages": cov,
            "empty": 1.0 - cov.sum(axis=1), "rate": np.array(rate)}


def pressure_sweep(pressures: Sequence[float], T: float) -> Dict[str, np.ndarray]:
    """Final coverages and dealumination rate as a function of water pressure."""
    cov, rate = [], []
    for P in pressures:
        th = final_coverages(T, P)
        cov.append(th)
        rate.append(get_rates(th, T, P)[-1])
    cov = np.array(cov)
    return {"P": np.asarray(pressures), "coverages": cov,
            "empty": 1.0 - cov.sum(axis=1), "rate": np.array(rate)}


def time_profile(T: float, P: float, n_points: int = 500) -> Tuple[np.ndarray, np.ndarray]:
    """Coverages vs time on a log-spaced grid between T_START and T_END."""
    t_eval = np.logspace(np.log10(T_START), np.log10(T_END), n_points)
    t_eval[-1] = T_END  # guard against float round-off past t_span
    return solve(T, P, t_eval=t_eval)


def rate_vs_temperature(temperatures: Sequence[float],
                        pressures: Sequence[float]) -> Dict[float, np.ndarray]:
    """Dealumination rate vs temperature for several pressures."""
    return {P: np.array([dealumination_rate(T, P) for T in temperatures])
            for P in pressures}


def reaction_order(T: float, pressures: Sequence[float]) -> Tuple[float, np.ndarray, np.ndarray]:
    """Order in water: slope of ln(rate) vs ln(P). Returns (order, P, rates)."""
    pressures = np.asarray(pressures, dtype=float)
    rates = np.array([dealumination_rate(T, P) for P in pressures])
    order, _ = np.polyfit(np.log(pressures), np.log(rates), 1)
    return order, pressures, rates


def apparent_activation_energy(temperatures: Sequence[float], P: float):
    """Arrhenius fit of ln(rate) vs 1/T.

    Returns (Eapp in J/mol, intercept, temperatures, rates).
    """
    temperatures = np.asarray(temperatures, dtype=float)
    rates = np.array([dealumination_rate(T, P) for T in temperatures])
    slope, intercept = np.polyfit(1 / temperatures, np.log(rates), 1)
    R = 8.314  # J/(mol K), value used for the fit in the original notebook
    return -slope * R, intercept, temperatures, rates


def order_vs_temperature(temperatures: Sequence[float],
                         pressures: Sequence[float]) -> np.ndarray:
    """Reaction order evaluated at each temperature."""
    return np.array([reaction_order(T, pressures)[0] for T in temperatures])
