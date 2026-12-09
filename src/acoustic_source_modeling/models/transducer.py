"""Transductor electrodinámico: parámetros Thiele–Small y modelos de bobina.

Modelo lineal de parámetros concentrados (Beranek & Mellow 2012, cap. 6; Thiele 1971;
Small 1972). Válido para excursión pequeña frente a Xmax y por debajo de la ruptura modal
del diafragma.

Bobina (impedancia eléctrica bloqueada Z_e):

* :class:`IdealInductor`: Z_e = Re + jωLe (modelo de 2020).
* :class:`LR2`: Z_e = Re + jωL1 + (R2·jωL2)/(R2 + jωL2). Beranek & Mellow, cap. 6,
  señala que la reactancia de la bobina crece aproximadamente como √f por las corrientes
  parásitas y que un segundo inductor con resistencia en paralelo mejora el modelo.
  Es un modelo empírico: sus parámetros se ajustan a una medición, no vienen del datasheet.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Protocol

import numpy as np
from numpy.typing import NDArray

from .twoport import ABCD, gyrator, series, transformer


@dataclass(frozen=True)
class TSParameters:
    """Parámetros Thiele–Small en SI. ``mms`` incluye la masa de aire de ambas caras."""

    re: float  # Ω
    bl: float  # T m
    mms: float  # kg
    cms: float  # m/N
    rms: float  # N s/m
    sd: float  # m^2
    le: float = 0.0  # H (solo para IdealInductor por defecto)
    name: str = ""

    def __post_init__(self) -> None:
        for f in ("re", "bl", "mms", "cms", "rms", "sd"):
            if not getattr(self, f) > 0:
                raise ValueError(f"{f} debe ser positivo")
        if self.le < 0:
            raise ValueError("le no puede ser negativo")

    @property
    def radius(self) -> float:
        return float(np.sqrt(self.sd / np.pi))

    @property
    def fs(self) -> float:
        return float(1 / (2 * np.pi * np.sqrt(self.mms * self.cms)))

    @property
    def qms(self) -> float:
        return float(2 * np.pi * self.fs * self.mms / self.rms)

    @property
    def qes(self) -> float:
        return float(2 * np.pi * self.fs * self.mms * self.re / self.bl**2)

    @property
    def qts(self) -> float:
        return self.qms * self.qes / (self.qms + self.qes)

    def vas(self, rho: float, c: float) -> float:
        return rho * c**2 * self.sd**2 * self.cms

    def scaled(self, **factors: float) -> "TSParameters":
        """Copia con parámetros multiplicados por factores (para Monte Carlo)."""
        return replace(self, **{k: getattr(self, k) * v for k, v in factors.items()})


class VoiceCoilModel(Protocol):
    def blocked_impedance(self, omega: NDArray[np.float64], re: float) -> NDArray[np.complex128]:
        ...


@dataclass(frozen=True)
class IdealInductor:
    le: float

    def blocked_impedance(self, omega, re):
        return re + 1j * np.asarray(omega) * self.le


@dataclass(frozen=True)
class LR2:
    l1: float
    l2: float
    r2: float

    def blocked_impedance(self, omega, re):
        jw = 1j * np.asarray(omega)
        return re + jw * self.l1 + self.r2 * jw * self.l2 / (self.r2 + jw * self.l2)


def electrodynamic_abcd(ts: TSParameters, coil: VoiceCoilModel, omega: NDArray[np.float64],
                        moving_mass: float | None = None,
                        extra_mechanical: NDArray[np.complex128] | None = None) -> ABCD:
    """Cadena eléctrica → acústica: Z_e, girador Bl, Z_m mecánica, transformador Sd.

    ``moving_mass`` reemplaza a Mms en Z_m, para restar la masa de aire de las caras cuya
    carga de radiación se modela explícitamente. ``extra_mechanical`` se suma en serie a Z_m
    (p. ej. la carga de radiación de la cara trasera, Sd²·Z_A).
    """
    w = np.asarray(omega, dtype=float)
    m = ts.mms if moving_mass is None else moving_mass
    if m <= 0:
        raise ValueError("masa móvil no positiva tras restar la carga de aire")
    ze = coil.blocked_impedance(w, ts.re)
    zm = ts.rms + 1j * w * m + 1 / (1j * w * ts.cms)
    if extra_mechanical is not None:
        zm = zm + extra_mechanical
    return series(ze) @ gyrator(ts.bl, w.shape) @ series(zm) @ transformer(ts.sd, w.shape)
