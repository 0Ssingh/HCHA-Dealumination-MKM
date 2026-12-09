"""Plot style shared by all figures (inward ticks on all sides, minor ticks,
light dashed grid, thick frame), matching the original notebook."""

from pathlib import Path

import matplotlib.pyplot as plt


def style_axes(ax, fontsize: int = 14, spine_width: float = 1.2) -> None:
    ax.grid(color="lightgrey", linestyle="--", linewidth=0.5)
    ax.minorticks_on()
    ax.tick_params(which="both", top=True, right=True, direction="in", labelsize=fontsize)
    ax.tick_params(which="major", width=1)
    for spine in ax.spines.values():
        spine.set_linewidth(spine_width)


def save(fig, outdir: Path, name: str, show: bool = False) -> None:
    """Save a figure as SVG and PNG in ``outdir``."""
    outdir.mkdir(parents=True, exist_ok=True)
    for ext in ("svg", "png"):
        fig.savefig(outdir / f"{name}.{ext}", format=ext, dpi=200, bbox_inches="tight")
    print(f"  saved {outdir / name}.svg/.png")
    if show:
        plt.show()
    plt.close(fig)
