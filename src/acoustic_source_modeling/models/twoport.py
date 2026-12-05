"""Redes de dos puertos en forma ABCD (cadena), vectorizadas en frecuencia.

Convención: [x1; y1] = T · [x2; y2], con x el esfuerzo (tensión, fuerza, presión) e y el
flujo (corriente, velocidad, velocidad volumétrica), ambos entrando al puerto 1 y saliendo
del puerto 2. La cascada es el producto matricial. Con carga Z_L en el puerto 2:

    Z_in = (T11 Z_L + T12) / (T21 Z_L + T22),   x2 = x1 Z_L / (T11 Z_L + T12).

Elementos (Beranek & Mellow 2012, cap. 3; Kinsler et al. 2000):

* Impedancia en serie Z: [[1, Z], [0, 1]].
* Girador electromecánico Bl: e = Bl·u, i = F/Bl → [[0, Bl], [1/Bl, 0]].
* Transformador mecánico-acústico de área S: F = S·p, u = U/S → [[S, 0], [0, 1/S]].
* Línea de transmisión de longitud l, número de onda k y Zc = Zs/S:
  [[cos kl, j Zc sin kl], [j sin kl / Zc, cos kl]].
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray


@dataclass(frozen=True)
class ABCD:
    """Matriz de cadena con forma (..., 2, 2)."""

    m: NDArray[np.complex128]

    def __post_init__(self) -> None:
        if self.m.shape[-2:] != (2, 2):
            raise ValueError("la matriz ABCD debe terminar en (2, 2)")

    def __matmul__(self, other: "ABCD") -> "ABCD":
        return ABCD(self.m @ other.m)

    def input_impedance(self, z_load: ArrayLike) -> NDArray[np.complex128]:
        zl = np.asarray(z_load)
        t = self.m
        return (t[..., 0, 0] * zl + t[..., 0, 1]) / (t[..., 1, 0] * zl + t[..., 1, 1])

    def output_effort(self, x1: ArrayLike, z_load: ArrayLike) -> NDArray[np.complex128]:
        """Esfuerzo en el puerto 2 dado el esfuerzo de entrada x1 y la carga."""
        zl = np.asarray(z_load)
        t = self.m
        return np.asarray(x1) * zl / (t[..., 0, 0] * zl + t[..., 0, 1])


def _stack(a, b, c, d) -> ABCD:
    a, b, c, d = np.broadcast_arrays(*(np.asarray(v, dtype=complex) for v in (a, b, c, d)))
    return ABCD(np.stack([np.stack([a, b], -1), np.stack([c, d], -1)], -2))


def series(z: ArrayLike) -> ABCD:
    z = np.asarray(z, dtype=complex)
    return _stack(np.ones_like(z), z, np.zeros_like(z), np.ones_like(z))


def gyrator(bl: float, shape: tuple[int, ...] = ()) -> ABCD:
    o = np.ones(shape)
    return _stack(0 * o, bl * o, o / bl, 0 * o)


def transformer(area: float, shape: tuple[int, ...] = ()) -> ABCD:
    o = np.ones(shape)
    return _stack(area * o, 0 * o, 0 * o, o / area)


def transmission_line(k: ArrayLike, zc: ArrayLike, length: float) -> ABCD:
    kl = np.asarray(k, dtype=complex) * length
    zc = np.asarray(zc, dtype=complex)
    return _stack(np.cos(kl), 1j * zc * np.sin(kl), 1j * np.sin(kl) / zc, np.cos(kl))


def identity(shape: tuple[int, ...] = ()) -> ABCD:
    o = np.ones(shape)
    return _stack(o, 0 * o, 0 * o, o)
