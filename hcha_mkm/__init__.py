"""Microkinetic model of water-induced dealumination of H-CHA zeolite
(frustrated translational/rotational entropy variant)."""

from .model import (SPECIES, calc_rate_constants, dealumination_rate,
                    final_coverages, get_rates, solve)
from .thermo import calc_entropy

__all__ = ["SPECIES", "calc_entropy", "calc_rate_constants", "dealumination_rate",
           "final_coverages", "get_rates", "solve"]
