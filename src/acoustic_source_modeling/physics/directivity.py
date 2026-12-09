"""Directividad e índice de directividad.

* Patrón del pistón en pantalla: D(θ) = 2 J1(ka sinθ)/(ka sinθ) (Beranek & Mellow, ec. 13.102).
* Factor de directividad Q = I_eje / (W / 4πr²). Para radiación en semiespacio,
  Q = 4π / ∫_0^{2π}∫_0^{π/2} |D|² sinθ dθ dφ. El peso sinθ es esencial: el código de 2020
  promediaba |D|² en un arco plano, lo que da 0 dB en vez de 3,01 dB para un pistón pequeño
  (VALIDACION.md §3.1).
* Forma cerrada del pistón en pantalla: Q = (ka)² / (1 − J1(2ka)/(ka)) (de la potencia
  radiada con R1, Beranek & Mellow 13.117).
"""

from __future__ import annotations

from typing import Callable

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.special import j1


def piston_pattern(ka: float, theta: ArrayLike) -> NDArray[np.float64]:
    """D(θ) del pistón en pantalla, normalizado a 1 en el eje."""
    x = ka * np.sin(np.asarray(theta, dtype=float))
    out = np.ones_like(x)
    nz = np.abs(x) > 1e-8
    out[nz] = 2 * j1(x[nz]) / x[nz]
    return out


def piston_directivity_factor(ka: ArrayLike) -> NDArray[np.float64]:
    """Q analítico del pistón en pantalla."""
    ka = np.asarray(ka, dtype=float)
    return ka**2 / (1.0 - j1(2 * ka) / ka)


def directivity_factor(pattern: Callable[[NDArray, NDArray], NDArray], *, half_space: bool,
                       n_theta: int = 256, n_phi: int = 128) -> float:
    """Q por integración numérica sobre la esfera (Gauss–Legendre en cosθ, trapecio en φ).

    ``pattern(theta, phi)`` devuelve la presión compleja o su módulo, en cualquier escala;
    el eje es θ = 0. Con ``half_space=True`` se integra θ ∈ [0, π/2] (fuente en pantalla).
    """
    mu, w = np.polynomial.legendre.leggauss(n_theta)
    lo = 0.0 if half_space else -1.0
    cos_t = lo + (mu + 1) * (1 - lo) / 2  # cosθ en [lo, 1]
    w = w * (1 - lo) / 2
    theta = np.arccos(cos_t)
    phi = np.linspace(0, 2 * np.pi, n_phi, endpoint=False)
    T, P = np.meshgrid(theta, phi, indexing="ij")
    p2 = np.abs(pattern(T, P)) ** 2
    integral = np.sum(w[:, None] * p2) * (2 * np.pi / n_phi)
    on_axis = np.abs(pattern(np.zeros(1), np.zeros(1)))[0] ** 2
    return float(4 * np.pi * on_axis / integral)


def directivity_index_db(q: ArrayLike) -> NDArray[np.float64]:
    return 10 * np.log10(np.asarray(q, dtype=float))
