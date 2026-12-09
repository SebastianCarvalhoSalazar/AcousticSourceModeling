"""Propiedades del aire.

Dos fábricas:

* :func:`AirProperties.from_temperature`: física, para aire seco ideal.
  - ρ = P0 / (R_s T), con R_s = 287.05 J/(kg K).
  - c = sqrt(γ R_s T).
  - μ por la ley de Sutherland (μ_ref = 1.716e-5 Pa s, T_ref = 273.15 K, S = 110.4 K;
    F. M. White, *Viscous Fluid Flow*, 3.ª ed., McGraw-Hill, 2006, tabla 1-2).
  - Pr = 0.71.
* :func:`legacy_srcmodeling` y :func:`legacy_matriz_total`: reproducen exactamente las
  constantes del código MATLAB de 2020, para trazabilidad. Su viscosidad
  ``21·1.84e-5/Tc`` decrece con la temperatura, lo que es físicamente incorrecto
  (VALIDACION.md §3.4): se conserva solo para el modo legacy.
"""

from __future__ import annotations

from dataclasses import dataclass

R_SPECIFIC_DRY_AIR = 287.05  # J/(kg K)
SUTHERLAND_MU_REF = 1.716e-5  # Pa s
SUTHERLAND_T_REF = 273.15  # K
SUTHERLAND_S = 110.4  # K


@dataclass(frozen=True)
class AirProperties:
    """Propiedades del medio, en SI."""

    rho: float  # densidad [kg/m^3]
    c: float  # velocidad del sonido [m/s]
    mu: float  # viscosidad dinámica [Pa s]
    gamma: float = 1.4  # cociente de calores específicos
    prandtl: float = 0.71
    p0: float = 101325.0  # presión estática [Pa]

    def __post_init__(self) -> None:
        for name in ("rho", "c", "mu", "gamma", "prandtl", "p0"):
            if not getattr(self, name) > 0:
                raise ValueError(f"{name} debe ser positivo")

    @property
    def z0(self) -> float:
        """Impedancia característica específica ρc [Pa s/m]."""
        return self.rho * self.c

    @classmethod
    def from_temperature(cls, t_celsius: float = 20.0, p0: float = 101325.0) -> "AirProperties":
        t = t_celsius + 273.15
        if t <= 0:
            raise ValueError("temperatura por debajo del cero absoluto")
        gamma = 1.4
        mu = sutherland_viscosity(t)
        return cls(rho=p0 / (R_SPECIFIC_DRY_AIR * t), c=(gamma * R_SPECIFIC_DRY_AIR * t) ** 0.5,
                   mu=mu, gamma=gamma, prandtl=0.71, p0=p0)


def sutherland_viscosity(t_kelvin: float) -> float:
    """Viscosidad dinámica del aire por la ley de Sutherland [Pa s]."""
    return (SUTHERLAND_MU_REF * (t_kelvin / SUTHERLAND_T_REF) ** 1.5
            * (SUTHERLAND_T_REF + SUTHERLAND_S) / (t_kelvin + SUTHERLAND_S))


def _legacy(t_celsius: float) -> AirProperties:
    tk = 273.15 + t_celsius
    c = (1.4 * 8.31 * tk / 29e-3) ** 0.5
    return AirProperties(rho=1.2041, c=c, mu=21 * 1.84e-5 / t_celsius, gamma=1.4)


def legacy_srcmodeling() -> AirProperties:
    """Constantes de ``legacy/main_final_2020/SrcModeling.m`` (Tc = 21.8255 °C)."""
    return _legacy(21.8255)


def legacy_matriz_total() -> AirProperties:
    """Constantes de ``legacy/validacion_ver10_2020/Matriz_Total.m`` (Tc = 24.6 °C)."""
    return _legacy(24.6)
