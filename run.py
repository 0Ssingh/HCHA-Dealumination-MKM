"""Command-line runner for the H-CHA dealumination microkinetic model.

Examples
--------
    python run.py all                      # every analysis, default settings
    python run.py temperature              # coverage & rate vs T
    python run.py time --T 1000.15         # coverage vs time
    python run.py eapp --tmin 365 --tmax 450
    python run.py order --T 305 --pmin 5000 --pmax 5500

Figures (SVG + PNG) and data (CSV) are written to ``results/`` by default.
Pressures are in Pa (5000 Pa = 50 mbar), temperatures in K.
"""

import argparse
from pathlib import Path

import matplotlib
import numpy as np

from hcha_mkm import analysis
from hcha_mkm.model import SPECIES
from hcha_mkm.plotting import save, style_axes


def _plt(show: bool):
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def run_temperature(a):
    plt = _plt(a.show)
    T = np.linspace(a.tmin, a.tmax, a.n)
    print(f"[temperature] {a.n} points, {a.tmin}-{a.tmax} K, P = {a.P} Pa")
    d = analysis.temperature_sweep(T, a.P)
    np.savetxt(a.out / "temperature_sweep.csv",
               np.column_stack([d["T"], d["coverages"], d["empty"], d["rate"]]),
               delimiter=",", header="T_K," + ",".join(SPECIES) + ",empty,rate", comments="")

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.plot(d["T"], d["coverages"][:, 0], label="Water1_BAS*", linewidth=4)
    ax.plot(d["T"], d["coverages"][:, 7], label="OH_4 (EFAl)", color="#003f5c", linewidth=4)
    ax.set_xlabel("Temperature (K)", fontsize=15)
    ax.set_ylabel("Fraction of extra-framework Aluminum", fontsize=15)
    ax.legend()
    style_axes(ax, fontsize=15, spine_width=1.4)
    save(fig, a.out, "coverage_vs_temperature", a.show)

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.plot(d["T"], d["rate"], marker="o", color="orange", label="rate")
    ax.set_xlabel("Temperature (K)", fontsize=14)
    ax.set_ylabel("Rate", fontsize=14)
    ax.legend()
    style_axes(ax)
    save(fig, a.out, "rate_vs_temperature", a.show)


def run_time(a):
    plt = _plt(a.show)
    print(f"[time] T = {a.T} K, P = {a.P} Pa")
    t, c = analysis.time_profile(a.T, a.P)
    np.savetxt(a.out / "coverage_vs_time.csv", np.column_stack([t, c]), delimiter=",",
               header="time_s," + ",".join(SPECIES), comments="")

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.plot(np.log10(t), c[:, 7], label="EFAl*", linewidth=3, linestyle="--")
    ax.set_xlabel(r"log$_{10}$ time (s)", fontsize=15)
    ax.set_ylabel("Fraction of extra-framework Aluminum", fontsize=15)
    ax.set_xticks(np.arange(-2, 8, 1))
    ax.set_ylim(-0.05, 1.05)
    style_axes(ax, fontsize=15, spine_width=1.4)
    save(fig, a.out, "coverage_vs_time", a.show)


def run_rate_pressures(a):
    plt = _plt(a.show)
    T = np.linspace(a.tmin, a.tmax, a.n)
    print(f"[rate-pressures] {a.n} points, {a.tmin}-{a.tmax} K, P = {a.pressures} Pa")
    data = analysis.rate_vs_temperature(T, a.pressures)
    np.savetxt(a.out / "rate_vs_temperature_pressures.csv",
               np.column_stack([T] + list(data.values())), delimiter=",",
               header="T_K," + ",".join(f"rate_P{P:g}Pa" for P in data), comments="")

    fig, ax = plt.subplots(figsize=(10, 6))
    for P, r in data.items():
        ax.plot(T, r, marker="o", label=f"Rate at P={P / 1e5:g} bar")
    ax.set_xlabel("Temperature (K)", fontsize=14)
    ax.set_ylabel("Rate", fontsize=14)
    ax.set_title("Rate vs Temperature for Different Pressures")
    ax.legend()
    style_axes(ax)
    save(fig, a.out, "rate_vs_temperature_pressures", a.show)


def run_order(a):
    plt = _plt(a.show)
    P = np.linspace(a.pmin, a.pmax, a.n)
    print(f"[order] T = {a.T} K, P = {a.pmin}-{a.pmax} Pa")
    order, P, rates = analysis.reaction_order(a.T, P)
    print(f"  Reaction order in H2O at {a.T} K: {order:.3f}")

    x, y = np.log(P), np.log(rates)
    m, b = np.polyfit(x, y, 1)
    fig, ax = plt.subplots()
    ax.plot(x, y, "o", label="Data points")
    ax.plot(x, m * x + b, "--", label="Linear fit")
    ax.set_xlabel("ln(Pressure of Water in Pa)")
    ax.set_ylabel("ln(rate)")
    ax.set_title(f"Reaction order = {order:.3f}")
    ax.legend()
    style_axes(ax, fontsize=10)
    save(fig, a.out, "reaction_order", a.show)


def run_eapp(a):
    plt = _plt(a.show)
    T = np.linspace(a.tmin, a.tmax, a.n)
    print(f"[eapp] {a.n} points, {a.tmin}-{a.tmax} K, P = {a.P} Pa")
    eapp, b, T, rates = analysis.apparent_activation_energy(T, a.P)
    print(f"  Apparent Activation Energy: {eapp / 1000:.2f} kJ/mol")

    inv = 1 / T
    fig, ax = plt.subplots()
    ax.plot(1000 * inv, np.log(rates), "o", label="Data points")
    ax.plot(1000 * inv, -eapp / 8.314 * inv + b, "--", label="Linear fit")
    ax.set_xlabel("1000/T (1/K)", fontsize=14)
    ax.set_ylabel("ln(rate)", fontsize=14)
    ax.set_title(f"Apparent Activation Energy = {eapp / 1000:.2f} kJ/mol")
    ax.legend()
    style_axes(ax)
    save(fig, a.out, "apparent_activation_energy", a.show)


def run_order_temperature(a):
    plt = _plt(a.show)
    T = np.linspace(a.tmin, a.tmax, a.n)
    print(f"[order-temperature] {a.n} points, {a.tmin}-{a.tmax} K, P = {a.pressures} Pa")
    orders = analysis.order_vs_temperature(T, a.pressures)
    np.savetxt(a.out / "order_vs_temperature.csv", np.column_stack([T, orders]),
               delimiter=",", header="T_K,order", comments="")

    fig, ax = plt.subplots()
    ax.plot(T, orders, "o-", label="Reaction Order")
    ax.set_xlabel("Temperature (K)", fontsize=14)
    ax.set_ylabel("Reaction Order", fontsize=14)
    ax.set_title("Reaction Order vs Temperature")
    ax.legend()
    style_axes(ax)
    save(fig, a.out, "order_vs_temperature", a.show)


def run_pressure(a):
    plt = _plt(a.show)
    P = np.linspace(a.pmin, a.pmax, a.n)
    print(f"[pressure] T = {a.T} K, P = {a.pmin}-{a.pmax} Pa")
    d = analysis.pressure_sweep(P, a.T)
    np.savetxt(a.out / "pressure_sweep.csv",
               np.column_stack([d["P"], d["coverages"], d["empty"], d["rate"]]),
               delimiter=",", header="P_Pa," + ",".join(SPECIES) + ",empty,rate", comments="")

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    axes[0].plot(P / 1e5, d["coverages"][:, 0], marker="o", label="Water1_BAS*")
    axes[0].plot(P / 1e5, d["coverages"][:, 7], marker="o", label="OH_4 (EFAl)")
    axes[0].set_xlabel("Pressure (bar)")
    axes[0].set_ylabel("Coverage")
    axes[0].legend()
    axes[1].plot(P / 1e5, d["rate"], marker="o", color="orange", label="rate")
    axes[1].set_xlabel("Pressure (bar)")
    axes[1].set_ylabel("Rate")
    axes[1].legend()
    for ax in axes:
        style_axes(ax, fontsize=11)
    save(fig, a.out, "pressure_sweep", a.show)


# name -> (function, default arguments taken from the original notebook)
COMMANDS = {
    "temperature": (run_temperature, dict(tmin=300, tmax=1300, n=100, P=0.05e5)),
    "time": (run_time, dict(T=1000.15, P=0.05e5)),
    "rate-pressures": (run_rate_pressures, dict(tmin=300, tmax=980, n=50,
                                                pressures=[0.05e5, 0.055e5, 0.1e5])),
    "order": (run_order, dict(T=305, pmin=0.05e5, pmax=0.055e5, n=10)),
    "eapp": (run_eapp, dict(tmin=365, tmax=450, n=10, P=0.05e5)),
    "order-temperature": (run_order_temperature, dict(tmin=300, tmax=520, n=10,
                                                      pressures=[0.05e5, 0.055e5])),
    "pressure": (run_pressure, dict(T=750, pmin=0.01e5, pmax=1e5, n=10)),
}


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--out", type=Path, default=Path("results"),
                        help="output folder (default: results)")
    common.add_argument("--show", action="store_true", help="also open plot windows")
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("all", parents=[common], help="run every analysis with default settings")
    for name, (_, defaults) in COMMANDS.items():
        sp = sub.add_parser(name, parents=[common], help=f"{name} analysis")
        for key, val in defaults.items():
            if key == "pressures":
                sp.add_argument("--pressures", type=float, nargs="+", default=val,
                                help=f"pressures in Pa (default: {val})")
            else:
                sp.add_argument(f"--{key}", type=int if key == "n" else float, default=val,
                                help=f"(default: {val})")
    return parser


def main():
    args = build_parser().parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.command == "all":
        for name, (func, defaults) in COMMANDS.items():
            func(argparse.Namespace(out=args.out, show=args.show, **defaults))
    else:
        COMMANDS[args.command][0](args)


if __name__ == "__main__":
    main()
