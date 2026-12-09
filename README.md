# H-CHA Dealumination – Microkinetic Model (Frustrated TR)

Microkinetic model (MKM) of water-induced **dealumination of H-CHA zeolite**:
four water molecules sequentially adsorb on a Brønsted acid site (BAS) and
hydrolyse the Al–O framework bonds until an extra-framework aluminium (EFAl)
species is formed.

Rate constants come from DFT energies and harmonic vibrational frequencies,
combined with transition-state theory and Hertz–Knudsen adsorption. The
"frustrated TR" variant assumes the adsorbed water keeps **no**
translational/rotational entropy (`S_TR = 0`).

This repository is a cleaned-up, scriptable version of
`notebooks/01_HCHA_Frustrated_TR_original.ipynb`. With the same inputs it
reproduces the notebook's results exactly; for example, the apparent
activation energy is **115.68 kJ/mol** (365–450 K, 50 mbar H₂O).

## Reaction network

```
H2O(g) + *        <->  H2O_1*          adsorption 1   (Keq1)
H2O_1*            <->  OH_1*           hydrolysis 1   (k1, k-1)
H2O(g) + OH_1*    <->  H2O_2*          adsorption 2   (Keq2)
H2O_2*            <->  OH_2*           hydrolysis 2   (k2, k-2)
H2O(g) + OH_2*    <->  H2O_3*          adsorption 3   (Keq3)
H2O_3*            <->  OH_3*           hydrolysis 3   (k3, k-3)
H2O(g) + OH_3*    <->  H2O_4*          adsorption 4   (Keq4)
H2O_4*             ->  OH_4*  (EFAl)   hydrolysis 4   (k4, irreversible)
```

The dealumination rate is the rate of the last (irreversible) step.

| Quantity | Expression |
|---|---|
| Adsorption | `k_ads = P·A / sqrt(2π m kB T)` |
| Desorption | `k_des,i = k_ads / Keq_i`, `Keq_i = exp[(−ΔE_ads,i + T·ΔS_i) / RT]` |
| Hydrolysis | `k_i = (kB T / h) · exp(T·ΔS‡_i / RT) · exp(−E‡_i / RT)` |
| Entropies | gas-phase H₂O: translational + rotational + vibrational (×0.66); surface species: harmonic vibrational |

## Repository layout

```
hcha_mkm/
  parameters.py   # all inputs: energies, barriers, vibrational frequencies, constants
  thermo.py       # partition functions -> T*S entropy terms
  model.py        # rate constants, rate equations, ODE system, BDF solver
  analysis.py     # temperature/pressure/time sweeps, reaction order, Eapp
  plotting.py     # shared figure style
run.py            # command-line runner: makes figures (SVG+PNG) and CSV data
notebooks/
  HCHA_MKM_demo.ipynb                     # same analyses, using the package
  01_HCHA_Frustrated_TR_original.ipynb    # original notebook (reference)
docs/figures/     # example output
```

## Installation

Requires Python 3.9 or newer.

```bash
git clone https://github.com/0Ssingh/HCHA-Dealumination-MKM.git
cd HCHA-Dealumination-MKM

python -m venv .venv
# Windows:      .venv\Scripts\activate
# macOS/Linux:  source .venv/bin/activate

pip install -r requirements.txt
```

## How to run

### Everything at once

```bash
python run.py all
```

This writes all figures (`.svg` + `.png`) and data (`.csv`) to `results/`, and
takes about 10–20 s.

### Individual analyses

| Command | What it does | Defaults (from the original notebook) |
|---|---|---|
| `python run.py temperature` | Final coverage and rate vs temperature | 300–1300 K, 100 points, P = 5000 Pa |
| `python run.py time` | EFAl coverage vs log₁₀(time) | T = 1000.15 K, P = 5000 Pa |
| `python run.py rate-pressures` | Rate vs T for several pressures | 300–980 K, P = 5000, 5500, 10000 Pa |
| `python run.py order` | Reaction order in H₂O (ln r vs ln P) | T = 305 K, P = 5000–5500 Pa |
| `python run.py eapp` | Apparent activation energy (Arrhenius fit) | 365–450 K, P = 5000 Pa |
| `python run.py order-temperature` | Reaction order vs temperature | 300–520 K, P = 5000, 5500 Pa |
| `python run.py pressure` | Coverage and rate vs pressure | T = 750 K, P = 1000–100000 Pa |

Every option can be changed on the command line (temperatures in K, pressures in Pa):

```bash
python run.py eapp --tmin 765 --tmax 950 --n 10 --P 5000
python run.py order --T 800 --pmin 5000 --pmax 10000 --n 5
python run.py time --T 900 --P 10000 --show        # --show also opens the plot window
python run.py temperature --out my_results         # different output folder
python run.py eapp --help                          # list all options of a command
```

### From Python or Jupyter

```python
import numpy as np
from hcha_mkm import analysis, calc_rate_constants, solve

k = calc_rate_constants(T=500, P=5000)                    # all rate constants
t, theta = solve(T=500, P=5000, t_eval=np.logspace(-2, 7, 200))  # coverages vs time
eapp, *_ = analysis.apparent_activation_energy(np.linspace(365, 450, 10), P=5000)
print(eapp / 1000, "kJ/mol")
```

Or open `notebooks/HCHA_MKM_demo.ipynb` (`pip install notebook`, then `jupyter notebook`).

## Changing the model

All inputs are in `hcha_mkm/parameters.py`:

- `E_ADS_*H2O`: adsorption energies (J/mol)
- `E_1F … E_4F` / `E_1B … E_4B`: forward / backward hydrolysis barriers (J/mol)
- `FREQ_ADS`, `FREQ_TS`, `FREQ_FINAL`, `FREQ_BAS`, `FREQ_GAS_WATER`: vibrational frequencies (THz)
- `S_TR`: retained translational/rotational entropy of adsorbed water (0 = frustrated TR)
- `GAS_ENTROPY_FRACTION`: scaling of the gas-phase water entropy (0.66)

To build a similar model for another system (for example Cu-CHA), copy the
package and replace these values. If the number of steps changes, update the
rate equations in `model.py`.

## Example output

| Coverage vs temperature | Coverage vs time (1000 K) |
|---|---|
| ![](docs/figures/coverage_vs_temperature.png) | ![](docs/figures/coverage_vs_time.png) |
| **Apparent activation energy** | **Rate vs T for different pressures** |
| ![](docs/figures/apparent_activation_energy.png) | ![](docs/figures/rate_vs_temperature_pressures.png) |

## Implementation notes

The code follows the original notebook exactly so that published numbers are
reproduced. Points to be aware of when you extend the model:

1. **Pressure enters adsorption twice.** `k_ads` already contains `P`
   (Hertz–Knudsen), and the adsorption rate is written as `k_ads · P · θ`.
2. **Vibrational entropy derivative.** The `R·T·dlnZ/dT` term of every surface
   species uses the derivative of the *gas-phase water* vibrational partition
   function, not the species' own.
3. **Translational entropy** is differentiated at constant volume
   (`V = kB·T/P` evaluated at T).
4. `FREQ_ADS[3]` (adsorbed water, step 4) contains a value of exactly `4` THz,
   copied from the notebook. Check whether this is a typo.
5. Integration: BDF from 0.01 s to 10⁷ s. "Final" coverages are taken at
   t = 9 999 990.01 s, the last point of the notebook's `t_eval` grid. Rate
   constants are computed once per (T, P) instead of at every ODE step, and only
   the needed time points are stored. The results are identical and the runs are
   much faster.
