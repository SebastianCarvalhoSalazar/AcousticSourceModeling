"""Gráficas de comparación modelo–medición.

Convención común a los tres repositorios: medición en negro (trazo grueso, debajo), modelo
principal en azul y comparación en naranja discontinuo, para que la medición nunca quede
oculta y se distinga sin depender solo del color.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import numpy as np

INK, BLUE, ORANGE = "#333333", "#257de0", "#f47230"
F_TICKS = [10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000]


def plot_impedance(curves: Sequence[tuple[str, np.ndarray, np.ndarray]], path: str | Path,
                   title: str = "") -> None:
    """``curves``: (etiqueta, f, Z) en orden medición, modelo principal, comparación."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, NullFormatter

    styles = [dict(color=INK, lw=2.4, alpha=0.85, zorder=2), dict(color=BLUE, lw=1.3, zorder=3),
              dict(color=ORANGE, lw=1.3, ls=(0, (5, 2)), zorder=3)]
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
    for (label, f, z), st in zip(curves, styles):
        ax1.semilogx(f, np.abs(z), label=label, **st)
        ax2.semilogx(f, np.degrees(np.angle(z)), **st)
    ax1.set_ylabel("|Z| [Ω]")
    ax2.set_ylabel("Fase [°]")
    ax2.set_xlabel("Frecuencia [Hz]")
    ax1.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.62, 1.0))
    for a in (ax1, ax2):
        a.grid(True, which="major", color="#e6e6e6", lw=0.8)
        a.spines[["top", "right"]].set_visible(False)
        a.xaxis.set_major_locator(FixedLocator(F_TICKS))
        a.xaxis.set_minor_formatter(NullFormatter())
    ax2.set_xticklabels([f"{t // 1000}k" if t >= 1000 else str(t) for t in F_TICKS])
    ax1.set_title(title)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
