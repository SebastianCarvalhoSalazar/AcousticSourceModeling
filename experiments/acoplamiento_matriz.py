"""Costo del acoplamiento mutuo en la matriz 8 × 8 de AcousticBeamforming (escenario 1 del plan, en la matriz).

Pregunta: los filtros publicados de la matriz 8 × 8 (64 PC68-4 a 89 mm, diseñados sin acoplamiento), ¿pierden
desempeño si la matriz real tiene acoplamiento mutuo de radiación, además de la variación entre unidades? En la
matriz cada unidad tiene más vecinas cercanas que en el arreglo lineal (4 a 89 mm y 4 a 126 mm en el interior).

Mismo método, criterio y supuestos que ``acoplamiento_variabilidad.py`` (plan_acoplamiento_mutuo.md, §4f y §6):

1. Se reconstruyen los TS de las 120 × 64 unidades del banco ``pc68_sigma_bl_306_n64.npz`` desde su semilla y se
   comprueba que, sin acoplamiento, reproducen la U del banco.
2. Las tensiones salen de los filtros q (m³/s para unidades nominales): V = q·vg/U_nominal.
3. Se aplican a los arreglos de evaluación (40–119) con 0, 1 o 2 caras acopladas (decisión D1), con la matriz de
   impedancias mutuas de las 64 unidades (integral de Rayleigh entre todas las parejas).
4. Métricas de AcousticBeamforming (``experiments/matriz_direccion.py``): contraste en 6000 direcciones del
   hemisferio a 3 m (brillante ≤ 5° de la dirección pedida, oscura ≥ 10°), excursión de pico máxima por unidad y
   nivel en la zona brillante de evaluación.

Filtros evaluados:
- ``trayectoria``: los 1080 diseños robustos publicados de la dirección variable (1 kHz,
  ``results/matriz_8x8/direcciones.npz``);
- ``capitulos``: los casos publicados del video (``results/matriz_capitulos/casos.npz``): matriz en fase, retardo y
  suma, PM robusto a 250, 1000 y 3150 Hz y PM sin robustez a 1 kHz;
- ``bandas``: PM robusto recalculado con el mismo método (``Matriz.design``) en las 16 bandas del banco, al frente
  y hacia φ = 40°, porque el acoplamiento pesa más cerca de la resonancia (fs ≈ 115 Hz) que a 1 kHz.

Criterio fijado antes de calcular (el mismo del arreglo lineal, plan §6): despreciable si, en todos los casos, la
mediana del contraste cambia menos de 0,5 dB y el p95 de la excursión máxima por unidad menos del 5 %.

Supuestos: pistones rígidos coplanares en pantalla infinita, bobina LR2 igual en todas las unidades (como en el
banco). Es una simulación: el acoplamiento real no se ha medido.

Uso: python experiments/acoplamiento_matriz.py RAIZ_ACOUSTICBEAMFORMING [SALIDA.json]
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

_spec = importlib.util.spec_from_file_location("acoplamiento_variabilidad",
                                               Path(__file__).with_name("acoplamiento_variabilidad.py"))
_var = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_var)

EVAL = _var.EVAL
FACES = _var.FACES
THRESHOLD_AC_DB = _var.THRESHOLD_AC_DB
THRESHOLD_EXCURSION = _var.THRESHOLD_EXCURSION
DIRECCIONES_BANDAS = {"frente": (0.0, 0.0), "phi_40": (40.0, 0.0)}


def _load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def transfer(units, k: int, Zmut: np.ndarray, faces: int) -> np.ndarray:
    """M [n_eval, N, N] con U_i = M_i·V para cada arreglo de evaluación (velocidad volumétrica, m³/s)."""
    zt, b = units.unit_terms(k)
    M = np.empty((zt.shape[0], zt.shape[1], zt.shape[1]), complex)
    for i in range(zt.shape[0]):
        M[i] = units.sd * np.linalg.solve(np.diag(zt[i]) + faces * Zmut, np.diag(b[i]))
    return M


def masks(ev: np.ndarray, u0: np.ndarray, cfg_ev: dict, angle_between_deg):
    """Zonas de evaluación [n_dir, n_puntos] para direcciones pedidas u0 [n_dir, 3]."""
    ang = np.stack([angle_between_deg(ev, u) for u in np.atleast_2d(u0)])
    return ang <= float(cfg_ev["brillante_deg"]), ang >= float(cfg_ev["oscura_deg"])


def metrics(M: np.ndarray, V: np.ndarray, H_ev: np.ndarray, bright: np.ndarray, dark: np.ndarray, w: float, sd: float):
    """V [n_dir, N]: contraste, excursión máxima por unidad y nivel brillante (RMS), cada uno [n_arr, n_dir]."""
    n_arr, n_dir = M.shape[0], V.shape[0]
    ac, x, lvl = np.empty((n_arr, n_dir)), np.empty((n_arr, n_dir)), np.empty((n_arr, n_dir))
    nb, nd = bright.sum(axis=1), dark.sum(axis=1)
    for i in range(n_arr):
        U = V @ M[i].T
        e = np.abs(U @ H_ev.T) ** 2
        eb = (e * bright).sum(axis=1) / nb
        ac[i] = 10 * np.log10(eb / ((e * dark).sum(axis=1) / nd))
        lvl[i] = np.sqrt(eb)
        x[i] = np.sqrt(2) * np.abs(U).max(axis=1) / (w * sd)
    return ac, x, lvl


def _pct(x) -> dict:
    return {f"p{p}": float(np.percentile(x, p)) for p in (5, 50, 95)}


def compare(units, k: int, V: np.ndarray, H_ev, bright, dark, pos, names) -> list[dict]:
    """Filas por diseño (dirección o caso) con las métricas sin acoplamiento y el cambio con 1 y 2 caras."""
    f = float(units.f[k])
    w = 2 * np.pi * f
    Zmut = _var.mutual_matrix(f, pos, units.a, units.air)
    res = {faces: metrics(transfer(units, k, Zmut, faces), V, H_ev, bright, dark, w, units.sd) for faces in FACES}
    ac0, x0, l0 = res[0]
    rows = []
    for j, name in enumerate(names):
        row = {"nombre": name, "f_hz": f, "sin_acoplamiento": {"AC_dB": _pct(ac0[:, j]),
                                                               "excursion_max_unidad_m": _pct(x0[:, j])}}
        for faces in (1, 2):
            ac1, x1, l1 = res[faces]
            row[f"cambio_{faces}_caras"] = {
                "delta_AC_p50_dB": float(np.median(ac1[:, j]) - np.median(ac0[:, j])),
                "max_abs_delta_AC_por_arreglo_dB": float(np.max(np.abs(ac1[:, j] - ac0[:, j]))),
                "cambio_rel_excursion_p95": float(np.percentile(x1[:, j], 95) / np.percentile(x0[:, j], 95) - 1),
                "cambio_rel_nivel_p50": float(np.median(l1[:, j]) / np.median(l0[:, j]) - 1),
            }
        rows.append(row)
    return rows, ac0, x0


def verdict(rows: list[dict]) -> dict:
    out = {}
    for faces in (1, 2):
        key = f"cambio_{faces}_caras"
        worst = max(rows, key=lambda r: abs(r[key]["delta_AC_p50_dB"]))
        worst_x = max(rows, key=lambda r: abs(r[key]["cambio_rel_excursion_p95"]))
        dac, dx = abs(worst[key]["delta_AC_p50_dB"]), abs(worst_x[key]["cambio_rel_excursion_p95"])
        out[f"{faces}_caras"] = {
            "max_abs_delta_AC_p50_dB": dac, "peor_AC": {"nombre": worst["nombre"], "f_hz": worst["f_hz"]},
            "max_abs_cambio_rel_excursion_p95": dx, "peor_excursion": {"nombre": worst_x["nombre"], "f_hz": worst_x["f_hz"]},
            "max_abs_delta_AC_por_arreglo_dB": max(r[key]["max_abs_delta_AC_por_arreglo_dB"] for r in rows),
            "max_abs_cambio_rel_nivel_p50": max(abs(r[key]["cambio_rel_nivel_p50"]) for r in rows),
            "despreciable": bool(dac < THRESHOLD_AC_DB and dx < THRESHOLD_EXCURSION)}
    return out


def main(argv: list[str], frames=None, bandas: tuple[float, ...] | None = None) -> dict:
    """``frames``: índices de la trayectoria (todos por defecto); ``bandas``: frecuencias del barrido (las 16)."""
    if not argv:
        raise SystemExit(__doc__)
    abf = Path(argv[0]).resolve()
    sys.path.insert(0, str(abf / "src"))
    from acoustic_beamforming.steering import angle_between_deg, direction

    md = _load(abf / "experiments" / "matriz_direccion.py", "matriz_direccion")
    cfg = json.loads((abf / "examples" / "matriz_8x8.json").read_text(encoding="utf-8"))
    cfg_cap = json.loads((abf / "examples" / "matriz_capitulos.json").read_text(encoding="utf-8"))
    cfg_ev = cfg["evaluacion"]
    bank_path = (abf / "examples" / cfg["banco"]).resolve()
    units = _var.Units(bank_path)
    if list(cfg["arreglos_evaluacion"]) != [EVAL.start, units.u_bank.shape[0]]:
        raise ValueError("arreglos de evaluación distintos de los del plan")
    mats: dict[float, object] = {}

    def matriz(f: float):
        if f not in mats:
            mats[f] = md.Matriz({**cfg, "f_Hz": f}, abf / "examples")
        return mats[f]

    m0 = matriz(float(cfg["f_Hz"]))
    pos = m0.pos
    if not np.allclose(pos[:, 1], 0) or units.u_bank.shape[1] != len(pos):
        raise ValueError("geometría inesperada")
    k0 = int(np.argmin(np.abs(units.f - m0.f)))

    def tensiones(q: np.ndarray, k: int) -> np.ndarray:
        return np.atleast_2d(q) * units.vg / units.u_nominal[k]

    result = {"supuestos": ["pistones rígidos coplanares en pantalla infinita; impedancia mutua por la integral de "
                            "Rayleigh entre las 2016 parejas de la matriz",
                            "unidades con los TS sorteados del banco pc68_sigma_bl_306_n64.npz; bobina LR2 igual en todas",
                            "filtros diseñados sin acoplamiento; evaluados en los arreglos 40–119",
                            "simulación: el acoplamiento real no se ha medido"],
              "criterio": {"delta_AC_p50_dB_max": THRESHOLD_AC_DB, "cambio_rel_excursion_p95_max": THRESHOLD_EXCURSION},
              "banco_sha256": md.sha256(bank_path),
              "reconstruccion_error_rel_max": units.check_reconstruction()}

    # 1. trayectoria publicada (1 kHz)
    d = np.load(abf / "results" / "matriz_8x8" / "direcciones.npz")
    idx = np.arange(len(d["t"])) if frames is None else np.asarray(frames)
    u0 = direction(d["phi"][idx], d["e"][idx])
    bright, dark = masks(m0.ev, u0, cfg_ev, angle_between_deg)
    names = [f"t={d['t'][i]:.3f} s (φ {d['phi'][i]:.1f}°, e {d['e'][i]:.1f}°)" for i in idx]
    rows, ac0, _ = compare(units, k0, tensiones(d["q"][idx], k0), m0.H_ev, bright, dark, pos, names)
    result["trayectoria"] = {"n_instantes": int(len(idx)), "f_hz": float(units.f[k0]),
                             "max_abs_dif_contraste_sin_acoplamiento_vs_publicado_dB":
                                 float(np.max(np.abs(ac0.T - d["contraste"][idx]))),
                             "veredicto": verdict(rows),
                             "peores": sorted(rows, key=lambda r: -abs(r["cambio_2_caras"]["delta_AC_p50_dB"]))[:5]}

    # 2. casos publicados de los capítulos del video
    casos = np.load(abf / "results" / "matriz_capitulos" / "casos.npz")
    publicado = json.loads((abf / "results" / "matriz_capitulos" / "resumen.json").read_text(encoding="utf-8"))["casos"]
    u40 = direction(cfg_cap["direccion"]["phi"], cfg_cap["direccion"]["e"])
    defs = {"en_fase": (float(cfg_cap["f_Hz"]), direction(0.0, 0.0)), "retardo_suma": (float(cfg_cap["f_Hz"]), u40),
            "sin_robustez": (float(cfg_cap["f_Hz"]), u40),
            **{f"robusto_{f:g}": (float(f), u40) for f in cfg_cap["frecuencias_Hz"]}}
    filas, dif = [], {}
    for name, (f, u) in defs.items():
        k = int(np.argmin(np.abs(units.f - f)))
        b, dk = masks(matriz(f).ev, u, cfg_ev, angle_between_deg)
        r, ac0, x0 = compare(units, k, tensiones(casos[name], k), matriz(f).H_ev, b, dk, pos, [name])
        filas += r
        pub = publicado[name]
        dif[name] = {"contraste_p50_dB": float(np.median(ac0) - pub["contraste_dB"]["p50"]),
                     "excursion_p95_rel": float(1000 * np.percentile(x0, 95) / pub["excursion_p95_mm"] - 1)}
    result["capitulos"] = {"filas": filas, "dif_sin_acoplamiento_vs_publicado": dif,
                           "veredicto": verdict([r for r in filas if r["nombre"] != "sin_robustez"]),
                           "veredicto_sin_robustez": verdict([r for r in filas if r["nombre"] == "sin_robustez"])}

    # 3. PM robusto en las 16 bandas, al frente y hacia 40°
    filas = []
    for f in (units.f if bandas is None else bandas):
        f = float(f)
        k = int(np.argmin(np.abs(units.f - f)))
        m = matriz(f)
        us = np.stack([direction(*DIRECCIONES_BANDAS[n]) for n in DIRECCIONES_BANDAS])
        q = np.stack([m.design(u)[0] for u in us])
        b, dk = masks(m.ev, us, cfg_ev, angle_between_deg)
        r, _, _ = compare(units, k, tensiones(q, k), m.H_ev, b, dk, pos, list(DIRECCIONES_BANDAS))
        filas += r
        if f != m0.f:
            mats.pop(f, None)  # libera las matrices de propagación de cada banda
    result["bandas"] = {"direcciones": {n: list(v) for n, v in DIRECCIONES_BANDAS.items()}, "filas": filas,
                        "veredicto": verdict(filas)}
    result["veredicto"] = {"trayectoria": result["trayectoria"]["veredicto"],
                           "capitulos": result["capitulos"]["veredicto"], "bandas": result["bandas"]["veredicto"]}
    if len(argv) > 1:
        Path(argv[1]).write_text(json.dumps(result, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    r = main(sys.argv[1:])
    print(json.dumps({"reconstruccion": r["reconstruccion_error_rel_max"],
                      "trayectoria_dif_publicado_dB": r["trayectoria"]["max_abs_dif_contraste_sin_acoplamiento_vs_publicado_dB"],
                      "capitulos_dif_publicado": r["capitulos"]["dif_sin_acoplamiento_vs_publicado"],
                      "veredicto": r["veredicto"], "sin_robustez": r["capitulos"]["veredicto_sin_robustez"]},
                     indent=1, ensure_ascii=False))
