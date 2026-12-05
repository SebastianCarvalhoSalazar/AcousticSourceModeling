"""Gráficas de comparación modelo–medición."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import numpy as np


def plot_impedance(curves: Sequence[tuple[str, np.ndarray, np.ndarray]], path: str | Path,
                   title: str = "") -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
    for label, f, z in curves:
        ax1.semilogx(f, np.abs(z), label=label, lw=1)
        ax2.semilogx(f, np.degrees(np.angle(z)), lw=1)
    ax1.set_ylabel("|Z| [Ω]")
    ax2.set_ylabel("Fase [°]")
    ax2.set_xlabel("Frecuencia [Hz]")
    ax1.legend()
    for a in (ax1, ax2):
        a.grid(True, which="both", alpha=0.3)
    ax1.set_title(title)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
