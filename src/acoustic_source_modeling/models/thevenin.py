"""Fuente acústica de Thévenin que excita una red acústica de dos puertos.

La fuente se describe en su plano de salida por la presión de circuito abierto Ps y la
impedancia acústica interna Zs (convención e^{jωt}, fasores con la normalización de Ps). Con
una red ABCD [p1; U1] = T [p2; U2] terminada en Z_L:

    Z_in = (T11 Z_L + T12) / (T21 Z_L + T22)
    p1   = Ps · Z_in / (Z_in + Zs),       U1 = p1 / Z_in
    p2   = p1 · Z_L / (T11 Z_L + T12),    U2 = p2 / Z_L

Es el cálculo de ``legacy/validacion_ver10_2020/Lossles_And_Lossly_Transmission_Line.m``, que
obtiene (p2, U2) con pinv(T)·[p1; U1]; para una red recíproca (det T = 1) es lo mismo.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .twoport import ABCD


@dataclass(frozen=True)
class DrivenNetwork:
    p_in: NDArray[np.complex128]
    u_in: NDArray[np.complex128]
    p_out: NDArray[np.complex128]
    u_out: NDArray[np.complex128]


@dataclass(frozen=True)
class AcousticTheveninSource:
    ps: NDArray[np.complex128]  # presión de circuito abierto [Pa]
    zs: NDArray[np.complex128]  # impedancia acústica interna [Pa s/m^3]

    def drive(self, network: ABCD, z_load: ArrayLike) -> DrivenNetwork:
        zl = np.asarray(z_load, dtype=complex)
        zin = network.input_impedance(zl)
        p1 = self.ps * zin / (zin + self.zs)
        p2 = network.output_effort(p1, zl)
        return DrivenNetwork(p1, p1 / zin, p2, p2 / zl)
