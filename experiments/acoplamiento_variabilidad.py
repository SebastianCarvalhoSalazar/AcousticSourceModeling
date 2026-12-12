"""Costo del acoplamiento mutuo con variación entre unidades (plan_acoplamiento_mutuo.md, escenario 1).

Pregunta: los filtros actuales, diseñados sin acoplamiento, ¿pierden desempeño si el arreglo real
tiene acoplamiento mutuo de radiación, además de la variación entre unidades?

Procedimiento:

1. Se reconstruyen los parámetros TS de cada unidad de los bancos publicados (misma semilla, mismo
   sorteo) y se comprueba que, sin acoplamiento, reproducen la U del banco.
2. Se toman las tensiones de los filtros actuales, diseñados sin acoplamiento con los arreglos de
   estimación (0–39): robusto, Tikhonov β = 10⁻³, pseudoinversa, robusto con Xmax = 2,0 mm (16 tercios
   de octava, ``pc68_sigma_bl_306.npz``) y el FIR de ``examples/fir_pc68.json`` (bins de 125 Hz a 4 kHz,
   ``pc68_sigma_bl_306_fft4096.npz``).
3. Se aplican esas tensiones a los arreglos de evaluación (40–119) con 0, 1 o 2 caras acopladas
   (decisión D1) y se calculan contraste, nivel en la zona brillante y excursión.

Criterio fijado antes de calcular (plan §6, D4 propuesto): el acoplamiento es despreciable para un
filtro si, en todas las bandas, la mediana del contraste cambia menos de 0,5 dB y el p95 de la
excursión máxima por unidad menos del 5 %.

Supuestos: pistones rígidos coplanares en pantalla infinita, impedancia mutua por la integral de
Rayleigh, bobina LR2 igual en todas las unidades (como en los bancos). Es una simulación: el
acoplamiento real no se ha medido.

Uso: python experiments/acoplamiento_variabilidad.py RAIZ_ACOUSTICBEAMFORMING [SALIDA.json]
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

from acoustic_source_modeling.models.source import LoudspeakerSystem
from acoustic_source_modeling.models.transducer import LR2, TSParameters
from acoustic_source_modeling.physics.air import AirProperties
from acoustic_source_modeling.physics.radiation import baffled_piston_normalized
from acoustic_source_modeling.simulation.montecarlo import sample_ts

_spec = importlib.util.spec_from_file_location("acoplamiento_preliminar", Path(__file__).with_name("acoplamiento_preliminar.py"))
_pre = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_pre)

EST, EVAL = slice(0, 40), slice(40, None)
FACES = (0, 1, 2)
THRESHOLD_AC_DB = 0.5
THRESHOLD_EXCURSION = 0.05


class Units:
    """Unidades de un banco reconstruidas desde su semilla."""

    def __init__(self, path: Path):
        with np.load(path, allow_pickle=False) as d:
            self.meta = json.loads(str(d["metadata"]))
            self.f = d["f"].astype(float)
            self.u_bank = d["U"].astype(complex)
            self.u_nominal = d["U_nominal"].astype(complex)
            self.vg = float(d["vg"])
        m = self.meta
        self.nominal = TSParameters(**m["nominal"])
        self.coil = LR2(**m["coil"]["LR2"])
        self.air = AirProperties(**m["air"])
        n_arrays, n_sources, _ = self.u_bank.shape
        sample = sample_ts(self.nominal, m["sigma_rel"], n_arrays * n_sources, np.random.default_rng(m["seed"]))
        self.ts = np.array(sample.params, dtype=object).reshape(n_arrays, n_sources)
        self.a = self.nominal.radius
        self.sd = self.nominal.sd

    def check_reconstruction(self, arrays=EVAL, freqs=None) -> float:
        """Error relativo máximo entre la U reconstruida sin acoplamiento y la del banco."""
        idx = np.arange(self.f.size) if freqs is None else freqs
        err = 0.0
        for i in range(self.ts.shape[0])[arrays]:
            for j, ts in enumerate(self.ts[i]):
                u = LoudspeakerSystem(ts, self.coil, self.air).solve(self.f[idx], vg=self.vg).u_mouth
                err = max(err, float(np.max(np.abs(u - self.u_bank[i, j, idx]) / np.abs(self.u_bank[i, j, idx]))))
        return err

    def unit_terms(self, k: int, arrays=EVAL):
        """zt [n_arr, N] (impedancia total en el dominio mecánico, sin acoplamiento) y b = Bl/Ze."""
        f = self.f[k]
        w = 2 * np.pi * f
        rho = self.air.rho
        z11 = rho * self.air.c * self.sd * baffled_piston_normalized(np.array([w / self.air.c * self.a]))[0]
        sel = self.ts[arrays]
        zt = np.empty(sel.shape, complex)
        b = np.empty(sel.shape, complex)
        for i in range(sel.shape[0]):
            for j, ts in enumerate(sel[i]):
                ze = complex(self.coil.blocked_impedance(np.array([w]), ts.re)[0])
                m = ts.mms - 2 * 8 * rho * self.a**3 / 3
                zt[i, j] = ts.rms + 1j * w * m + 1 / (1j * w * ts.cms) + 2 * z11 + ts.bl**2 / ze
                b[i, j] = ts.bl / ze
        return zt, b


def mutual_matrix(f: float, pos: np.ndarray, a: float, air: AirProperties) -> np.ndarray:
    """Impedancias mutuas [N s/m] entre pistones coplanares: pos [N] (arreglo lineal, coordenada x) o [N, 3]
    (centros en el plano de la pantalla). Para discos coplanares la integral solo depende de la distancia."""
    pos = np.asarray(pos, float)
    pts = pos[:, None] if pos.ndim == 1 else pos
    n = len(pts)
    dist = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)
    cache = {}
    Z = np.zeros((n, n), complex)
    for i in range(n):
        for j in range(n):
            if i != j:
                d = round(float(dist[i, j]), 12)
                if d not in cache:
                    cache[d] = _pre.z12_rayleigh(f, d, a, air.rho, air.c, 12, 24)
                Z[i, j] = cache[d]
    return Z


def actual_u(units: Units, k: int, V: np.ndarray, Zmut: np.ndarray, faces: int) -> np.ndarray:
    """Velocidad volumétrica [n_arr, N] de los arreglos de evaluación con tensiones V [N]."""
    zt, b = units.unit_terms(k)
    out = np.empty(zt.shape, complex)
    for i in range(zt.shape[0]):
        A = np.diag(zt[i]) + faces * Zmut
        out[i] = units.sd * np.linalg.solve(A, b[i] * V)
    return out


def _pct(x) -> dict:
    return {f"p{p}": float(np.percentile(x, p)) for p in (5, 50, 95)}


def evaluate(units: Units, H_of, bright, q_by_k: dict, pos: np.ndarray, acoustic_contrast_db) -> list[dict]:
    """q_by_k: {índice de frecuencia: q [N] de diseño (m³/s para fuentes nominales)}."""
    rows = []
    for k, q in q_by_k.items():
        f = float(units.f[k])
        w = 2 * np.pi * f
        H = H_of(f)
        V = q * units.vg / units.u_nominal[k]
        Zmut = mutual_matrix(f, pos, units.a, units.air)
        row = {"f_hz": f}
        res = {}
        for faces in FACES:
            U = actual_u(units, k, V, Zmut, faces)
            P = U @ H.T
            ac = np.array([acoustic_contrast_db(p, bright) for p in P])
            x = np.sqrt(2) * np.abs(U).max(axis=1) / (w * units.sd)
            lvl = np.sqrt(np.mean(np.abs(P[:, bright]) ** 2, axis=1))
            res[faces] = (ac, x, lvl, U)
            row[f"caras_{faces}"] = {"AC_dB": _pct(ac), "excursion_max_unidad_m": _pct(x), "nivel_brillante_pa": _pct(lvl)}
        ref = units.u_bank[EVAL, :, k] / units.vg * V  # lo que usa AcousticBeamforming: g·q
        row["error_rel_sin_acoplamiento_vs_banco"] = float(np.max(np.abs(res[0][3] - ref) / np.abs(ref)))
        for faces in (1, 2):
            ac0, x0, l0, _ = res[0]
            ac1, x1, l1, _ = res[faces]
            row[f"cambio_{faces}_caras"] = {
                "delta_AC_p50_dB": float(np.median(ac1) - np.median(ac0)),
                "delta_AC_por_arreglo_dB": _pct(ac1 - ac0),
                "max_abs_delta_AC_por_arreglo_dB": float(np.max(np.abs(ac1 - ac0))),
                "cambio_rel_excursion_p95": float(np.percentile(x1, 95) / np.percentile(x0, 95) - 1),
                "cambio_rel_nivel_p50": float(np.median(l1) / np.median(l0) - 1),
            }
        rows.append(row)
    return rows


def verdict(rows: list[dict]) -> dict:
    out = {}
    for faces in (1, 2):
        dac = max(abs(r[f"cambio_{faces}_caras"]["delta_AC_p50_dB"]) for r in rows)
        dx = max(abs(r[f"cambio_{faces}_caras"]["cambio_rel_excursion_p95"]) for r in rows)
        worst = max(rows, key=lambda r: abs(r[f"cambio_{faces}_caras"]["delta_AC_p50_dB"]))
        out[f"{faces}_caras"] = {"max_abs_delta_AC_p50_dB": dac, "f_peor_AC_hz": worst["f_hz"],
                                 "max_abs_cambio_rel_excursion_p95": dx,
                                 "despreciable": bool(dac < THRESHOLD_AC_DB and dx < THRESHOLD_EXCURSION)}
    return out


def main(argv: list[str], only: tuple[float, ...] | None = None) -> dict:
    if not argv:
        raise SystemExit(__doc__)
    abf = Path(argv[0])
    sys.path.insert(0, str(abf / "src"))
    from acoustic_beamforming.design import design_array, geometry_from_config
    from acoustic_beamforming.fir import fir_from_config
    from acoustic_beamforming.metrics import acoustic_contrast_db
    from acoustic_beamforming.propagation import baffled_piston
    from acoustic_beamforming.solvers import (
        pressure_matching_pinv,
        pressure_matching_robust,
        pressure_matching_tikhonov,
    )
    from acoustic_beamforming.sources import load_source_bank

    banks = abf / "data" / "source_banks"
    cfg = json.loads((abf / "examples" / "diseno_pc68.json").read_text(encoding="utf-8"))
    cfg_x = json.loads((abf / "examples" / "diseno_pc68_xmax.json").read_text(encoding="utf-8"))
    cfg_fir = json.loads((abf / "examples" / "fir_pc68.json").read_text(encoding="utf-8"))
    geo = geometry_from_config(cfg["geometry"])
    pos = geo.sources[:, 0].copy()
    if np.any(geo.sources[:, 1:] != 0) or not np.allclose(np.diff(pos), 0.089):
        raise ValueError("geometría inesperada")

    units = Units(banks / "pc68_sigma_bl_306.npz")
    bank = load_source_bank(banks / "pc68_sigma_bl_306.npz")
    c, rho = units.air.c, units.air.rho

    def H_of(f):
        return baffled_piston(geo.sources, geo.receivers, f, bank.radius, c, rho)

    result = {"supuestos": ["pistones rígidos coplanares en pantalla infinita; impedancia mutua por la integral de Rayleigh",
                            "unidades con los TS sorteados de los bancos publicados; bobina LR2 igual en todas",
                            "filtros diseñados sin acoplamiento; evaluados en los arreglos 40–119",
                            "simulación: el acoplamiento real no se ha medido"],
              "criterio": {"delta_AC_p50_dB_max": THRESHOLD_AC_DB, "cambio_rel_excursion_p95_max": THRESHOLD_EXCURSION},
              "reconstruccion_error_rel_max": units.check_reconstruction()}

    mu, var = bank.gain_statistics(EST)
    free = design_array(bank, geo, 1.0, "robust", n_estimation=40)
    xdes = design_array(bank, geo, 1.0, "robust", n_estimation=40, limits=cfg_x["limits"], enforce_limits=True)
    q = {"robusto": {}, "tikhonov": {}, "pinv": {}, "robusto_xmax": {}}
    ks = [k for k, f in enumerate(units.f) if only is None or float(f) in only]
    for k in ks:
        H = H_of(float(units.f[k]))
        q["robusto"][k] = pressure_matching_robust(H, geo.target, mu[k], float(var[k]))
        q["tikhonov"][k] = pressure_matching_tikhonov(H, geo.target, 1e-3)
        q["pinv"][k] = pressure_matching_pinv(H, geo.target)
        q["robusto_xmax"][k] = xdes.q[k]
    result["error_rel_q_robusto_vs_design_array"] = float(max(
        np.max(np.abs(q["robusto"][k] - free.q[k]) / np.abs(free.q[k])) for k in ks))

    result["tercios"] = {name: evaluate(units, H_of, geo.bright, qk, pos, acoustic_contrast_db) for name, qk in q.items()}

    if only is not None:
        return result
    # FIR: tensiones del filtro (respuesta en los bins, con ecualización) en la banda de control.
    fir = fir_from_config(cfg_fir, abf / "examples")
    ufft = Units(banks / "pc68_sigma_bl_306_fft4096.npz")
    lo, hi = cfg_fir["fir"]["band_hz"]
    kb = [k for k, f in enumerate(ufft.f) if lo <= f <= hi]
    result["fir_reconstruccion_error_rel_max"] = ufft.check_reconstruction(freqs=np.array(kb[::40]))
    q_fir = {k: fir.v_fir[k] * ufft.u_nominal[k] / ufft.vg for k in kb}
    rows = evaluate(ufft, H_of, geo.bright, q_fir, pos, acoustic_contrast_db)
    result["fir"] = {"n_bins": len(kb), "banda_hz": [lo, hi], "veredicto": verdict(rows),
                     "bins": [{k2: r[k2] for k2 in ("f_hz", "cambio_1_caras", "cambio_2_caras")} for r in rows]}
    result["veredicto"] = {name: verdict(rows_) for name, rows_ in result["tercios"].items()}
    result["veredicto"]["fir"] = result["fir"]["veredicto"]
    if len(argv) > 1:
        Path(argv[1]).write_text(json.dumps(result, indent=1, ensure_ascii=False), encoding="utf-8")
    return result


if __name__ == "__main__":
    r = main(sys.argv[1:])
    print(json.dumps({"reconstruccion": r["reconstruccion_error_rel_max"], "q": r["error_rel_q_robusto_vs_design_array"],
                      "veredicto": r["veredicto"]}, indent=1, ensure_ascii=False))
