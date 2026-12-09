"""Statistical-thermodynamics entropy terms.

Every quantity returned here is ``T * S`` in J/mol, i.e. the entropy term
already multiplied by temperature, so it can be added directly to energies.
"""

from dataclasses import dataclass
from math import exp, log
from typing import List

from . import parameters as p

_DT = 1.0e-3  # finite-difference step for d(ln Z)/dT, K


def z_trans(T: float, V: float) -> float:
    """Translational partition function of gas-phase water in volume V (m^3)."""
    return V * (2 * p.pi * p.M_WATER * p.kB * T / p.h ** 2.0) ** 1.5


def z_rot(T: float) -> float:
    """Rotational partition function of a nonlinear molecule (H2O)."""
    return ((1 / p.SYMMETRY_NUMBER)
            * (8 * p.pi ** 2 * p.kB * T / p.h ** 2) ** 1.5
            * (p.pi * p.IA * p.IB * p.IC) ** 0.5)


def z_vib(T: float, freqs_thz) -> float:
    """Harmonic vibrational partition function (frequencies in THz)."""
    z = 1.0
    for nu in freqs_thz:
        z *= 1.0 / (1.0 - exp((-p.h * nu * 1e12) / (p.kB * T)))
    return z


def _ts_from_z(T: float, z_now: float, z_plus: float) -> float:
    """T*S = T * (R ln Z + R T dlnZ/dT), dlnZ/dT by forward difference."""
    dlnz = (1 / z_now) * ((z_plus - z_now) / _DT)
    return (p.R * log(z_now) + p.R * T * dlnz) * T


@dataclass
class EntropyTerms:
    """T*S terms (J/mol) for every species in the model."""
    gas: float              # gas-phase water (scaled by GAS_ENTROPY_FRACTION)
    bas: float              # bare Bronsted acid site
    ads: List[float]        # adsorbed water, steps 1-4
    ts: List[float]         # transition states, steps 1-4
    final: List[float]      # hydrolysed final states, steps 1-4
    tr: float = p.S_TR      # retained trans/rot entropy of adsorbate


def calc_entropy(T: float, P: float) -> EntropyTerms:
    """Return the T*S contributions of all species at temperature T (K)
    and water pressure P (Pa).

    Note: as in the original notebook, the ``R*T*dlnZ/dT`` term of every
    vibrational entropy uses the derivative of the *gas-phase water*
    vibrational partition function.
    """
    # Volume is fixed at its value at T (V = kB*T/P) while differentiating,
    # i.e. the derivative is taken at constant volume, as in the notebook.
    V = p.kB * T / P
    s_trans = _ts_from_z(T, z_trans(T, V), z_trans(T + _DT, V))
    s_rot = _ts_from_z(T, z_rot(T), z_rot(T + _DT))

    zv_gas = z_vib(T, p.FREQ_GAS_WATER)
    diff_vib = (1 / zv_gas) * ((z_vib(T + _DT, p.FREQ_GAS_WATER) - zv_gas) / _DT)

    def s_vib(freqs) -> float:
        return (p.R * log(z_vib(T, freqs)) + p.R * T * diff_vib) * T

    s_vib_gas = s_vib(p.FREQ_GAS_WATER)
    gas = (s_trans + s_rot + s_vib_gas) * p.GAS_ENTROPY_FRACTION

    return EntropyTerms(
        gas=gas,
        bas=s_vib(p.FREQ_BAS),
        ads=[s_vib(f) for f in p.FREQ_ADS],
        ts=[s_vib(f) for f in p.FREQ_TS],
        final=[s_vib(f) for f in p.FREQ_FINAL],
    )
