"""Métricas de comparación modelo–medición."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray


def band_mask(f: ArrayLike, fmin: float, fmax: float) -> NDArray[np.bool_]:
    f = np.asarray(f)
    return (f >= fmin) & (f <= fmax)


def rms(x: ArrayLike) -> float:
    return float(np.sqrt(np.mean(np.abs(np.asarray(x)) ** 2)))


def rms_magnitude_error(z_model: ArrayLike, z_meas: ArrayLike) -> float:
    """RMS de |Z_model| − |Z_meas| (misma unidad que Z)."""
    return rms(np.abs(z_model) - np.abs(z_meas))


def rms_db_error(x_model: ArrayLike, x_ref: ArrayLike) -> float:
    """RMS de la diferencia de niveles 20·log10|·| [dB]."""
    return rms(20 * np.log10(np.abs(x_model) / np.abs(x_ref)))


def peak_frequency(f: ArrayLike, z: ArrayLike, fmin: float, fmax: float) -> float:
    """Frecuencia del máximo de |Z| dentro de [fmin, fmax], con refinamiento parabólico."""
    f = np.asarray(f, dtype=float)
    mag = np.abs(np.asarray(z))
    idx = np.flatnonzero(band_mask(f, fmin, fmax))
    i = idx[np.argmax(mag[idx])]
    if 0 < i < len(f) - 1:
        y0, y1, y2 = mag[i - 1], mag[i], mag[i + 1]
        den = y0 - 2 * y1 + y2
        if den != 0:
            delta = 0.5 * (y0 - y2) / den
            return float(f[i] + delta * (f[i + 1] - f[i - 1]) / 2)
    return float(f[i])
