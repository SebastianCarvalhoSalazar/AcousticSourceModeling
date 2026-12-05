"""Tubo cilíndrico rígido de sección circular, modelo de onda plana.

Validez: onda plana solo por debajo del primer modo transversal (1,1), ka < 1.8412, el primer
cero de J1' (verificado con ``scipy.special.jnp_zeros`` en las pruebas). Por encima, la matriz
ABCD de onda plana no describe el tubo.

Modelos de propagación (convención e^{jωt}: la onda progresiva es e^{-jkx}, así que las
pérdidas dan Im(k) < 0):

* :class:`LosslessTube`: k = ω/c, Zc = ρc/S.
* :class:`LegacyViscousTube`: k = ω/c − jα, α = (1/a)·sqrt(ωμ/(2ρc²)), Zc = ρc/S, como en
  ``SrcModeling.m``. Solo incluye la capa límite viscosa, con la viscosidad de ``AirProperties``.
* :class:`ZwikkerKostenTube`: pérdidas viscosas y térmicas en capa límite, solución de baja
  frecuencia reducida de Kirchhoff (Beranek & Mellow 2012, §4.22–4.23, ec. 4.177, 4.192,
  4.211, 4.214, 4.215, 4.217, sin deslizamiento):

      Q(x)  = 2 J1(x) / (x J0(x))
      k_V   = sqrt(−jωρ0/μ),   k_T = sqrt(Pr)·k_V
      ρ_eff = ρ0 / (1 − Q(k_V a))
      C_eff = [1 + (γ − 1)·Q(k_T a)] / (γ P0)
      k     = ω sqrt(ρ_eff C_eff),   Zs = sqrt(ρ_eff / C_eff),   Zc = Zs / S

  Límites verificados en las pruebas: tubo estrecho → resistencia de Poiseuille 8μl/(πa⁴) y
  masa 4/3·ρ0 l/S; tubo ancho → atenuación de Kirchhoff
  α = (1/(a c))·sqrt(ωμ/(2ρ0))·[1 + (γ − 1)/sqrt(Pr)].
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Protocol

import numpy as np
from numpy.typing import NDArray
from scipy.special import jve

from ..physics.air import AirProperties
from .twoport import ABCD, transmission_line

KA_FIRST_TRANSVERSE_MODE = 1.8412  # primer cero de J1'(x), modo (1,1)


def plane_wave_cutoff(radius: float, c: float) -> float:
    """Frecuencia del primer modo transversal de un tubo circular [Hz]."""
    return KA_FIRST_TRANSVERSE_MODE * c / (2 * np.pi * radius)


class Waveguide(Protocol):
    radius: float
    length: float

    def wavenumber(self, omega: NDArray[np.float64], air: AirProperties) -> NDArray[np.complex128]: ...

    def characteristic_impedance(self, omega: NDArray[np.float64],
                                 air: AirProperties) -> NDArray[np.complex128]: ...

    def abcd(self, omega: NDArray[np.float64], air: AirProperties) -> ABCD: ...


@dataclass(frozen=True)
class _Tube:
    radius: float
    length: float

    def __post_init__(self) -> None:
        if self.radius <= 0 or self.length < 0:
            raise ValueError("radio > 0 y longitud >= 0")

    @property
    def area(self) -> float:
        return float(np.pi * self.radius**2)

    def abcd(self, omega, air):
        return transmission_line(self.wavenumber(omega, air),
                                 self.characteristic_impedance(omega, air), self.length)

    def cutoff(self, air: AirProperties) -> float:
        return plane_wave_cutoff(self.radius, air.c)


@dataclass(frozen=True)
class LosslessTube(_Tube):
    def wavenumber(self, omega, air):
        return np.asarray(omega, dtype=complex) / air.c

    def characteristic_impedance(self, omega, air):
        return np.full(np.shape(omega), air.z0 / self.area, dtype=complex)


@dataclass(frozen=True)
class LegacyViscousTube(_Tube):
    def wavenumber(self, omega, air):
        w = np.asarray(omega, dtype=float)
        alpha = (1 / self.radius) * np.sqrt(w * air.mu / (2 * air.rho * air.c**2))
        return w / air.c - 1j * alpha

    def characteristic_impedance(self, omega, air):
        return np.full(np.shape(omega), air.z0 / self.area, dtype=complex)


def _q(x: NDArray[np.complex128]) -> NDArray[np.complex128]:
    """Q(x) = 2 J1(x)/(x J0(x)), estable para |Im x| grande (Bessel escaladas)."""
    return 2 * jve(1, x) / (x * jve(0, x))


@dataclass(frozen=True)
class ZwikkerKostenTube(_Tube):
    def effective_density_compressibility(self, omega, air):
        w = np.asarray(omega, dtype=float)
        kv = np.sqrt(-1j * w * air.rho / air.mu)
        kt = np.sqrt(air.prandtl) * kv
        rho_eff = air.rho / (1 - _q(kv * self.radius))
        c_eff = (1 + (air.gamma - 1) * _q(kt * self.radius)) / (air.gamma * air.p0)
        return rho_eff, c_eff

    def wavenumber(self, omega, air):
        rho_eff, c_eff = self.effective_density_compressibility(omega, air)
        k = np.asarray(omega) * np.sqrt(rho_eff * c_eff)
        # rama física para e^{jωt}: Re(k) > 0 e Im(k) < 0
        return np.where(k.real < 0, -k, k)

    def characteristic_impedance(self, omega, air):
        rho_eff, c_eff = self.effective_density_compressibility(omega, air)
        zs = np.sqrt(rho_eff / c_eff)
        return np.where(zs.real < 0, -zs, zs) / self.area
