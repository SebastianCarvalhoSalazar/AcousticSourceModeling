"""Impedancia de radiación de la terminación de una fuente.

Convención e^{jωt}. Impedancia acústica Z_A = p/U [Pa s/m^3].

Modelos:

* :class:`BaffledPiston`: pistón circular rígido en pantalla infinita, solución exacta
  (Beranek & Mellow 2012, ec. 13.117–13.118):
  Z_A = (ρc/S)·[1 − J1(2ka)/(ka) + j·H1(2ka)/(ka)], con H1 la función de Struve.
  Límite ka ≪ 1: R ≈ (ka)²/2, X ≈ 8ka/(3π).
* :class:`UnflangedLowKa`: extremo abierto de tubo sin pestaña, aproximación de baja
  frecuencia R ≈ (ka)²/4, X ≈ δ·ka. Con δ = 0.6133 (Levine y Schwinger, 1948) es la
  forma estándar. El código de 2020 usa δ = 0.61 (``legacy=True``). Fuera de ka ≪ 1 esta
  aproximación diverge de cualquier solución física (VALIDACION.md §3.4, prueba T4):
  se emite un aviso por encima de ``ka_max``.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Protocol

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.special import j1, struve

from .air import AirProperties


def baffled_piston_normalized(ka: ArrayLike) -> NDArray[np.complex128]:
    """R1 + jX1 del pistón en pantalla, normalizado por ρcS (adimensional)."""
    ka = np.asarray(ka, dtype=float)
    out = np.empty(ka.shape, dtype=complex)
    small = ka < 1e-4
    x = ka[~small]
    out[~small] = (1.0 - j1(2 * x) / x) + 1j * struve(1, 2 * x) / x
    xs = ka[small]
    out[small] = xs**2 / 2 + 1j * 8 * xs / (3 * np.pi)
    return out


class RadiationModel(Protocol):
    def acoustic_impedance(self, omega: NDArray[np.float64], air: AirProperties,
                           radius: float) -> NDArray[np.complex128]:
        """Impedancia acústica de radiación [Pa s/m^3]."""
        ...


@dataclass(frozen=True)
class BaffledPiston:
    def acoustic_impedance(self, omega, air, radius):
        ka = np.asarray(omega) / air.c * radius
        return air.z0 / (np.pi * radius**2) * baffled_piston_normalized(ka)


@dataclass(frozen=True)
class UnflangedLowKa:
    end_correction: float = 0.6133
    ka_max: float = 0.5
    warn: bool = True

    @classmethod
    def legacy(cls) -> "UnflangedLowKa":
        """Terminación de ``SrcModeling.m``: δ = 0.61, sin aviso."""
        return cls(end_correction=0.61, warn=False)

    def acoustic_impedance(self, omega, air, radius):
        ka = np.asarray(omega) / air.c * radius
        if self.warn and np.any(ka > self.ka_max):
            warnings.warn(f"UnflangedLowKa evaluado hasta ka = {ka.max():.2f} > {self.ka_max}: "
                          "fuera del rango de validez", RuntimeWarning, stacklevel=2)
        return air.z0 / (np.pi * radius**2) * (ka**2 / 4 + 1j * self.end_correction * ka)
