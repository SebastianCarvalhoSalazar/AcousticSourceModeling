"""Cargadores de mediciones.

Formato REW exportado (``legacy/validacion_ver10_2020/ZE_*.txt``): tres columnas
frecuencia [Hz], |Z| [Ω], fase [°], separadas por espacios, sin encabezado.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

REPO_ROOT = Path(__file__).resolve().parents[3]
LEGACY_MEASUREMENTS = REPO_ROOT / "legacy" / "validacion_ver10_2020"


@dataclass(frozen=True)
class ImpedanceMeasurement:
    f: NDArray[np.float64]
    z: NDArray[np.complex128]
    source: str

    def band(self, fmin: float, fmax: float) -> "ImpedanceMeasurement":
        m = (self.f >= fmin) & (self.f <= fmax)
        return ImpedanceMeasurement(self.f[m], self.z[m], self.source)

    def decimate_log(self, n: int) -> "ImpedanceMeasurement":
        """Submuestreo aproximadamente logarítmico (n puntos), para ajustes."""
        target = np.geomspace(self.f[0], self.f[-1], n)
        idx = np.unique(np.searchsorted(self.f, target).clip(0, len(self.f) - 1))
        return ImpedanceMeasurement(self.f[idx], self.z[idx], self.source)


def load_rew_impedance(path: str | Path) -> ImpedanceMeasurement:
    path = Path(path)
    d = np.loadtxt(path)
    if d.ndim != 2 or d.shape[1] < 3:
        raise ValueError(f"{path}: se esperaban 3 columnas (f, |Z|, fase°)")
    z = d[:, 1] * np.exp(1j * np.deg2rad(d[:, 2]))
    return ImpedanceMeasurement(d[:, 0], z, path.name)


def pc68_free_air() -> ImpedanceMeasurement:
    return load_rew_impedance(LEGACY_MEASUREMENTS / "ZE_Aire_Libre_5gr.txt")


def pc68_tube_206() -> ImpedanceMeasurement:
    return load_rew_impedance(LEGACY_MEASUREMENTS / "ZE_Tubo_20.6CM.txt")
