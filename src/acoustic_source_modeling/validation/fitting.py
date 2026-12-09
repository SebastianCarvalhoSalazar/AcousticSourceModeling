"""Ajuste de parámetros de altavoz a una impedancia medida.

Modelo de aire libre, sin carga de radiación explícita (la masa de aire queda incluida en
Mms): Z = Z_e(ω) + Bl²/(Rms + jωMms + 1/(jωCms)).

Identificabilidad: con solo la impedancia eléctrica se identifican Re, la bobina, y los
tres elementos eléctricos equivalentes Bl²/Rms, Mms/Bl² y Cms·Bl². Bl no es identificable
por separado: se fija (p. ej., al valor obtenido por el método de masa añadida) y se
documenta como supuesto.

El residuo es (Z_model − Z_meas)/|Z_meas| en real e imaginaria, de modo que cada frecuencia
pesa por su error relativo; los parámetros se optimizan en escala logarítmica (positivos).
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import least_squares

from ..models.transducer import LR2, IdealInductor, TSParameters, VoiceCoilModel


def free_air_impedance(ts: TSParameters, coil: VoiceCoilModel,
                       omega: NDArray[np.float64]) -> NDArray[np.complex128]:
    w = np.asarray(omega, dtype=float)
    zm = ts.rms + 1j * w * ts.mms + 1 / (1j * w * ts.cms)
    return coil.blocked_impedance(w, ts.re) + ts.bl**2 / zm


@dataclass(frozen=True)
class FitResult:
    ts: TSParameters
    coil: VoiceCoilModel
    cost: float
    success: bool
    n_points: int


def fit_free_air(f: NDArray[np.float64], z: NDArray[np.complex128], ts0: TSParameters,
                 coil: str = "lr2", fix_re: bool = False) -> FitResult:
    """Ajusta Re, Mms, Cms, Rms y la bobina con Bl fijo en ``ts0.bl``.

    Con ``fix_re`` también Re queda fijo en ``ts0.re`` (p. ej., la resistencia en continua medida).
    """
    w = 2 * np.pi * np.asarray(f, dtype=float)
    z = np.asarray(z)
    if coil == "lr2":
        x0 = [ts0.re, ts0.mms, ts0.cms, ts0.rms, max(ts0.le, 1e-5) / 2, max(ts0.le, 1e-5), 5.0]
    elif coil == "ideal":
        x0 = [ts0.re, ts0.mms, ts0.cms, ts0.rms, max(ts0.le, 1e-5)]
    else:
        raise ValueError("coil debe ser 'lr2' o 'ideal'")

    def build(p: NDArray[np.float64]) -> tuple[TSParameters, VoiceCoilModel]:
        ts = replace(ts0, re=p[0], mms=p[1], cms=p[2], rms=p[3], le=p[4])
        c: VoiceCoilModel = LR2(p[4], p[5], p[6]) if coil == "lr2" else IdealInductor(p[4])
        return ts, c

    def full(logp: NDArray[np.float64]) -> NDArray[np.float64]:
        return np.exp(np.concatenate([[np.log(ts0.re)], logp])) if fix_re else np.exp(logp)

    def resid(logp: NDArray[np.float64]) -> NDArray[np.float64]:
        ts, c = build(full(logp))
        e = (free_air_impedance(ts, c, w) - z) / np.abs(z)
        return np.concatenate([e.real, e.imag])

    start = np.log(x0[1:] if fix_re else x0)
    sol = least_squares(resid, start, method="trf", x_scale="jac", max_nfev=5000)
    ts, c = build(full(sol.x))
    return FitResult(ts=ts, coil=c, cost=float(sol.cost), success=bool(sol.success), n_points=len(w))
