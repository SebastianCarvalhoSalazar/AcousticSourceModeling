"""Estimación preliminar del acoplamiento mutuo de radiación (plan, docs/plan_acoplamiento_mutuo.md).

No es una implementación del modelo acoplado: es el cálculo de orden de magnitud con el que se
redactó el plan. Supuestos (todos sin validar experimentalmente):

* pistones rígidos y coplanares en una pantalla infinita, separados 0,089 m (geometría del diseño);
* unidades nominales (TS y bobina LR2 del banco ``pc68_sigma_bl_306.npz``), sin variación entre ellas;
* impedancia mutua mecánica por la integral de Rayleigh sobre las dos caras planas:
  Z12 = jωρ/(2π) ∫∫ e^{−jkR}/R dS1 dS2 (convención e^{jωt}), cuadratura de Gauss–Legendre en el radio
  y regla del trapecio en el ángulo;
* acoplamiento en una cara (delantera) o en las dos (la trasera también radia a una pantalla infinita
  en el modelo actual del banco); es la decisión D1 del plan.

Partes:

1. Z12 numérica frente a la aproximación de campo lejano jωρS² e^{−jkd}/(2πd)·[2J1(ka)/ka]^m,
   con m = 2 y m = 0, y frente a |Z11| (pistón exacto, Beranek y Mellow ec. 13.117–13.118).
2. Cambio de la velocidad de los diafragmas al acoplar 16 unidades alimentadas en fase y en fase alterna.
3. Cambio de |Ze| de una unidad por el acoplamiento (¿se podría medir?): par de unidades a 0,089 m con
   la vecina alimentada en fase o en contrafase, y unidad central de 16 alimentadas en fase.
4. (Opcional, requiere ``acoustic_beamforming``) contraste acústico del arreglo nominal con los filtros
   robusto, Tikhonov y pseudoinversa, sin y con acoplamiento, manteniendo la fuerza de excitación
   Bl·I de cada unidad que el diseño calcula sin acoplamiento (mismas tensiones).

Uso: python experiments/acoplamiento_preliminar.py RUTA_BANCO.npz [RUTA_DISEÑO.json] [SALIDA.json]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import j1

from acoustic_source_modeling.models.transducer import LR2, TSParameters
from acoustic_source_modeling.physics.radiation import baffled_piston_normalized

SPACING = 0.089
N = 16
FREQS = (125.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0)


def _disk(a: float, nr: int, nphi: int):
    x, w = np.polynomial.legendre.leggauss(nr)
    r = (x + 1) / 2 * a
    wr = w / 2 * a * r
    phi = np.arange(nphi) * 2 * np.pi / nphi
    R, P = np.meshgrid(r, phi, indexing="ij")
    W = np.outer(wr, np.full(nphi, 2 * np.pi / nphi))
    return (R * np.cos(P)).ravel(), (R * np.sin(P)).ravel(), W.ravel()


def z12_rayleigh(f: float, d: float, a: float, rho: float, c: float, nr: int = 16, nphi: int = 32) -> complex:
    """Impedancia mutua mecánica [N s/m] entre dos pistones de radio a cuyos centros distan d > 2a."""
    if d <= 2 * a:
        raise ValueError("los pistones se solapan")
    k, w = 2 * np.pi * f / c, 2 * np.pi * f
    x, y, W = _disk(a, nr, nphi)
    R = np.hypot(x[:, None] - (x[None, :] + d), y[:, None] - y[None, :])
    return complex(1j * w * rho / (2 * np.pi) * np.sum(W[:, None] * W[None, :] * np.exp(-1j * k * R) / R))


def z12_far(f: float, d: float, a: float, rho: float, c: float, m: int = 2) -> complex:
    k, w = 2 * np.pi * f / c, 2 * np.pi * f
    ka = k * a
    S = np.pi * a**2
    return complex(1j * w * rho * S**2 * np.exp(-1j * k * d) / (2 * np.pi * d) * (2 * j1(ka) / ka) ** m)


class Array:
    def __init__(self, meta: dict, n: int = N, spacing: float = SPACING):
        nom = meta["nominal"]
        self.ts = TSParameters(**{k: nom[k] for k in ("re", "bl", "mms", "cms", "rms", "sd")})
        self.coil = LR2(**meta["coil"]["LR2"])
        self.rho, self.c = meta["air"]["rho"], meta["air"]["c"]
        self.a = self.ts.radius
        self.pos = np.arange(n) * spacing
        self.n = n

    def z11(self, f: float) -> complex:
        ka = np.array([2 * np.pi * f / self.c * self.a])
        return complex(self.rho * self.c * self.ts.sd * baffled_piston_normalized(ka)[0])

    def system(self, f: float, faces: int):
        """A u = b·V, con u las velocidades de los diafragmas. faces = caras acopladas (0, 1 o 2)."""
        w = 2 * np.pi * f
        ts = self.ts
        ze = complex(self.coil.blocked_impedance(np.array([w]), ts.re)[0])
        m = ts.mms - 2 * 8 * self.rho * self.a**3 / 3  # el modelo del banco resta la masa de aire de las dos caras
        zt = ts.rms + 1j * w * m + 1 / (1j * w * ts.cms) + 2 * self.z11(f) + ts.bl**2 / ze
        A = np.diag(np.full(self.n, zt, dtype=complex))
        if faces:
            for i in range(self.n):
                for j in range(i + 1, self.n):
                    z = faces * z12_rayleigh(f, abs(self.pos[i] - self.pos[j]), self.a, self.rho, self.c, 12, 24)
                    A[i, j] += z
                    A[j, i] += z
        return A, ts.bl / ze


def part1(arr: Array) -> list[dict]:
    out = []
    conv = abs(z12_rayleigh(4000, SPACING, arr.a, arr.rho, arr.c, 16, 32)
               / z12_rayleigh(4000, SPACING, arr.a, arr.rho, arr.c, 24, 48) - 1)
    for d in (SPACING, 2 * SPACING, 4 * SPACING):
        for f in FREQS:
            zn = z12_rayleigh(f, d, arr.a, arr.rho, arr.c)
            out.append({"f_hz": f, "d_m": d, "abs_z12_sobre_abs_z11": abs(zn) / abs(arr.z11(f)),
                        "err_rel_campo_lejano_con_directividad": abs(z12_far(f, d, arr.a, arr.rho, arr.c, 2) - zn) / abs(zn),
                        "err_rel_campo_lejano_sin_directividad": abs(z12_far(f, d, arr.a, arr.rho, arr.c, 0) - zn) / abs(zn)})
    return [{"convergencia_cuadratura_4khz": conv}] + out


def part2(arr: Array) -> list[dict]:
    out = []
    for f in FREQS:
        for name, v in (("en_fase", np.ones(arr.n)), ("fase_alterna", (-1.0) ** np.arange(arr.n))):
            A0, b = arr.system(f, 0)
            u0 = np.linalg.solve(A0, b * v)
            row = {"f_hz": f, "excitacion": name}
            for faces in (1, 2):
                A, _ = arr.system(f, faces)
                u = np.linalg.solve(A, b * v)
                row[f"max_rel_du_{faces}_cara{'s' if faces == 2 else ''}"] = float(np.max(np.abs(u - u0) / np.abs(u0)))
            out.append(row)
    return out


ZE_FREQS = (60.0, 80.0, 100.0, 115.0, 130.0, 150.0, 200.0, 500.0, 1000.0)


def _ze(arr: Array, f: float, faces: int, v: np.ndarray, unit: int) -> complex:
    w = 2 * np.pi * f
    ze = complex(arr.coil.blocked_impedance(np.array([w]), arr.ts.re)[0])
    A, b = arr.system(f, faces)
    u = np.linalg.solve(A, b * v)
    return v[unit] * ze / (v[unit] - arr.ts.bl * u[unit])  # V/I con I = (V − Bl·u)/Ze_bloqueada


def part_ze(meta: dict) -> list[dict]:
    out = []
    pair, full = Array(meta, n=2), Array(meta, n=N)
    cases = (("par_vecina_en_fase", pair, np.ones(2), 0), ("par_vecina_en_contrafase", pair, np.array([1.0, -1.0]), 0),
             ("central_de_16_en_fase", full, np.ones(N), N // 2 - 1))
    for f in ZE_FREQS:
        for name, arr, v, unit in cases:
            z0 = abs(_ze(arr, f, 0, v, unit))
            row = {"f_hz": f, "caso": name, "abs_ze_sin_acoplamiento_ohm": z0}
            for faces in (1, 2):
                row[f"cambio_rel_abs_ze_{faces}_cara{'s' if faces == 2 else ''}"] = (abs(_ze(arr, f, faces, v, unit)) - z0) / z0
            out.append(row)
    return out


def part3(arr: Array, bank_path: Path, design_path: Path) -> list[dict]:
    from acoustic_beamforming.design import geometry_from_config
    from acoustic_beamforming.metrics import acoustic_contrast_db
    from acoustic_beamforming.propagation import baffled_piston
    from acoustic_beamforming.solvers import (
        pressure_matching_pinv,
        pressure_matching_robust,
        pressure_matching_tikhonov,
    )
    from acoustic_beamforming.sources import load_source_bank

    cfg = json.loads(design_path.read_text(encoding="utf-8"))
    bank = load_source_bank(bank_path)
    geo = geometry_from_config(cfg["geometry"])
    if geo.sources.shape[0] != arr.n or not np.allclose(np.diff(geo.sources[:, 0]), SPACING):
        raise ValueError("la geometría del diseño no coincide con la del cálculo de acoplamiento")
    gains = bank.u[: int(cfg["n_estimation"])] / bank.u_nominal
    S = arr.ts.sd
    out = []
    for k, f in enumerate(bank.f):
        if float(f) not in FREQS:
            continue
        H = baffled_piston(geo.sources, geo.receivers, float(f), bank.radius, arr.c, arr.rho)
        g = gains[:, :, k]
        mu = g.mean()
        var = float(np.mean(np.abs(g - mu) ** 2))
        for name, q in (("robusto", pressure_matching_robust(H, geo.target, mu, var, 0.0)),
                        ("tikhonov", pressure_matching_tikhonov(H, geo.target, 1e-3)),
                        ("pinv", pressure_matching_pinv(H, geo.target))):
            A0, _ = arr.system(float(f), 0)
            force = A0 @ (q / S)  # b·V: misma tensión que el diseño sin acoplamiento
            row = {"f_hz": float(f), "metodo": name, "AC_dB_sin_acoplamiento": acoustic_contrast_db(H @ q, geo.bright)}
            for faces in (1, 2):
                A, _ = arr.system(float(f), faces)
                U = S * np.linalg.solve(A, force)
                row[f"AC_dB_{faces}_cara{'s' if faces == 2 else ''}"] = acoustic_contrast_db(H @ U, geo.bright)
            out.append(row)
    return out


def main(argv: list[str]) -> dict:
    if not argv:
        raise SystemExit(__doc__)
    bank_path = Path(argv[0])
    with np.load(bank_path, allow_pickle=False) as d:
        meta = json.loads(str(d["metadata"]))
    arr = Array(meta)
    res = {"supuestos": ["pistones rígidos y coplanares en pantalla infinita", "unidades nominales sin variación",
                         f"{N} unidades separadas {SPACING} m", "estimación preliminar, no es un resultado validado"],
           "banco": bank_path.name, "fs_hz": arr.ts.fs, "z12": part1(arr), "velocidades": part2(arr),
           "impedancia_electrica": part_ze(meta)}
    if len(argv) > 1:
        try:
            res["contraste_arreglo_nominal"] = part3(arr, bank_path, Path(argv[1]))
        except ImportError:
            res["contraste_arreglo_nominal"] = "omitido: acoustic_beamforming no está instalado"
    if len(argv) > 2:
        Path(argv[2]).write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    return res


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1:]), indent=1, ensure_ascii=False))
