"""Shared publication-grade Matplotlib styling and scale-bar utilities for roman_fun.

Follows project visualization standards:
- LaTeX fonts (``text.usetex=True``)
- Minimum readable font size >= 9 pt
- Crameri perceptually uniform, colorblind-safe colormaps (``cmcrameri``)
- 300 dpi PNG output only
"""

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np


def apply_roman_plot_style() -> None:
    """Configure Matplotlib rcParams for crisp publication-ready PNG figures."""
    mpl.rcParams.update(
        {
            "text.usetex": True,
            "font.family": "serif",
            "font.serif": ["Computer Modern Roman", "Times New Roman"],
            "font.size": 10,
            "axes.titlesize": 10.5,
            "axes.labelsize": 10,
            "xtick.labelsize": 9.2,
            "ytick.labelsize": 9.2,
            "legend.fontsize": 9.0,
            "legend.frameon": False,
            "axes.linewidth": 0.8,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
            "xtick.major.size": 4.0,
            "ytick.major.size": 4.0,
            "xtick.minor.size": 2.2,
            "ytick.minor.size": 2.2,
            "figure.dpi": 150,
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.06,
        }
    )


def add_scale_bar(
    ax: plt.Axes,
    pixel_scale_arcsec: float,
    length_arcsec: float,
    label: str,
    location: str = "lower_left",
    color: str = "white",
    box_alpha: float = 0.45,
) -> None:
    """Draw a high-contrast angular/physical scale bar on a 2D image axis."""
    xlim = ax.get_xlim()
    ylim = ax.get_ylim()
    width = abs(xlim[1] - xlim[0])
    height = abs(ylim[1] - ylim[0])
    bar_px = length_arcsec / pixel_scale_arcsec

    x0 = min(xlim) + 0.06 * width
    if location == "lower_right":
        x0 = max(xlim) - 0.06 * width - bar_px
    y0 = min(ylim) + 0.07 * height

    ax.plot(
        [x0, x0 + bar_px],
        [y0, y0],
        color=color,
        linewidth=2.4,
        solid_capstyle="butt",
        zorder=10,
    )
    ax.text(
        x0 + 0.5 * bar_px,
        y0 + 0.025 * height,
        label,
        color=color,
        ha="center",
        va="bottom",
        fontsize=9.0,
        zorder=10,
        bbox={"facecolor": "black", "alpha": box_alpha, "edgecolor": "none", "pad": 1.5},
    )


def asinh_stretch(
    image: np.ndarray,
    low_pct: float = 5.0,
    high_pct: float = 99.5,
    softening: float = 0.05,
) -> np.ndarray:
    """Compute a clean asinh display stretch handling NaNs gracefully."""
    finite = image[np.isfinite(image)]
    if finite.size == 0:
        return np.zeros_like(image, dtype=float)
    vmin = float(np.percentile(finite, low_pct))
    vmax = float(np.percentile(finite, high_pct))
    span = max(vmax - vmin, 1e-12)
    norm = np.clip((image - vmin) / span, 0.0, 1.0)
    return np.arcsinh(norm / softening) / np.arcsinh(1.0 / softening)
