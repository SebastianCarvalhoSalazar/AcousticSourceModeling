"""Coherencia interna de la tabla de variación entre unidades de la tesis (Fig. 31).

Fuente: S. Carvalho Salazar y F. Carvajal Sánchez, tesis de pregrado, 2020,
doi:10.13140/RG.2.2.25151.74407, Fig. 31: "Valores promedio y su variación estadística de los 20
altavoces medidos". Transcrita de una captura aportada por el autor el 2026-12-09 (la captura no se
guarda en el repositorio). La tesis atribuye los datos a Laurin y Reichard (2008); el artículo no se
ha podido leer, así que no se sabe si la tabla coincide con él (bloqueo B2).

Comprueba, con los promedios, las relaciones TS que la tabla permite verificar, y con los σ, si
σ_Bl = 30,6 % es compatible con los σ de Qes y de |Zmax| bajo Qes = 2π·fs·Mms·Re/Bl² y
|Zmax| = Re + Bl²/Rms. Escribe docs/resultados/tabla_sigma_tesis.json.

Uso: python experiments/tabla_sigma_tesis.py
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "resultados" / "tabla_sigma_tesis.json"
GAMMA_P0 = 1.4 * 101325  # ρc² del gas ideal [Pa]

# Símbolo: (promedio, desviación estándar), tal como aparecen en la tabla (SI salvo Sd en cm²)
TABLE = {
    "Sd_cm2": (146.38, None), "Le_mH": (0.69, None), "Xmax_mm": (5, None),
    "Fs": (48.08, 1.300), "Fd": (46.90, 1.505), "Mms": (0.01572, 8.05e-4), "k": (1440.0, 107.8),
    "Cms": (6.98e-4, 5.29e-5), "Vas": (0.02129, 1.612e-3), "tau": (0.04281, 3.176e-3),
    "Rm": (0.7377, 0.05864), "Rms_wm_Qes": (0.6986, 0.05219), "Re": (6.441, 0.04679),
    "Zmax": (58.41, 25.03), "Bl": (5.944, 1.818), "Qms": (6.468, 0.5410), "Qes": (6.825, 0.5303),
    "QD": (6.873, 0.4739), "Qts": (3.318, 0.2450),
}
PUBLISHED_REL_PCT = {"Fs": 2.70, "Fd": 3.21, "Mms": 5.12, "k": 7.49, "Cms": 7.57, "Vas": 7.57,
                     "tau": 7.42, "Rm": 7.95, "Rms_wm_Qes": 7.47, "Re": 0.73, "Zmax": 42.9,
                     "Bl": 30.6, "Qms": 8.36, "Qes": 7.77, "QD": 6.89, "Qts": 7.38}


def m(k: str) -> float:
    return TABLE[k][0]


def rel(k: str) -> float:
    return TABLE[k][1] / TABLE[k][0]


def check(name: str, published: float, computed: float, relation: str) -> dict:
    return {"relation": relation, "published": published, "computed": float(f"{computed:.5g}"),
            "rel_dev_pct": round(100 * (computed / published - 1), 2)}


def mean_checks() -> dict:
    ws_m = 2 * np.pi * m("Fs") * m("Mms")
    sd = m("Sd_cm2") * 1e-4
    return {
        "fs": check("fs", m("Fs"), 1 / (2 * np.pi * np.sqrt(m("Mms") * m("Cms"))), "1/(2π√(Mms·Cms))"),
        "k": check("k", m("k"), 1 / m("Cms"), "1/Cms"),
        "vas": check("vas", m("Vas"), GAMMA_P0 * sd**2 * m("Cms"), "γP0·Sd²·Cms"),
        "rm": check("rm", m("Rm"), ws_m / m("Qms"), "2π·fs·Mms/Qms"),
        "rms_wm_qes": check("rms_wm_qes", m("Rms_wm_Qes"), ws_m / m("Qes"),
                            "2π·fs·Mms/Qes (fórmula de la tabla; físicamente Rms usa Qms)"),
        "tau": check("tau", m("tau"), 2 * m("Mms") / m("Rm"), "2·Mms/Rm (hipótesis: constante de decaimiento)"),
        "qts": check("qts", m("Qts"), m("Qms") * m("Qes") / (m("Qms") + m("Qes")), "Qms·Qes/(Qms+Qes)"),
        "zmax": check("zmax", m("Zmax"), m("Re") + m("Bl") ** 2 / m("Rm"), "Re + Bl²/Rm"),
        "bl_from_zmax": check("bl_from_zmax", m("Bl"), np.sqrt((m("Zmax") - m("Re")) * m("Rm")),
                              "√((Zmax − Re)·Rm)"),
        "qes_from_bl": check("qes_from_bl", m("Qes"), ws_m * m("Re") / m("Bl") ** 2, "2π·fs·Mms·Re/Bl²"),
        "qes_from_zmax": check("qes_from_zmax", m("Qes"), m("Qms") * m("Re") / (m("Zmax") - m("Re")),
                               "Qms·Re/(Zmax − Re)"),
    }


def sigma_checks(n: int = 200_000, seed: int = 0) -> dict:
    """Dispersión relativa que implican las relaciones TS, sorteando los parámetros de la tabla.

    Normales independientes con los promedios y σ de la tabla (la tabla no da correlaciones).
    Fs·Mms se obtiene de Mms y Cms, como en el modelo.
    """
    rng = np.random.default_rng(seed)

    def draw(k):
        return m(k) * (1 + rel(k) * rng.standard_normal(n))

    mms, cms, re, bl, rm, zmax = (draw(k) for k in ("Mms", "Cms", "Re", "Bl", "Rm", "Zmax"))
    qes = np.sqrt(mms / cms) * re / bl**2  # 2π·fs·Mms = √(Mms/Cms)
    zm_model = re + bl**2 / rm
    x = zmax - re
    bl_from_z = np.sqrt(np.clip(x, 0, None) * rm)

    def r(v):
        # dispersión robusta: semiancho del intervalo 16–84 % sobre la mediana (≈ σ relativo si
        # la distribución es normal); la desviación estándar de 1/Bl² no es finita en la práctica
        p16, p50, p84 = np.percentile(v, [16, 50, 84])
        return round(100 * float((p84 - p16) / (2 * p50)), 1)

    return {
        "method": f"Monte Carlo, normales independientes, n = {n}, semilla {seed}",
        "qes_implied_by_sigma_bl_pct": r(qes), "qes_published_pct": PUBLISHED_REL_PCT["Qes"],
        "zmax_implied_by_sigma_bl_pct": r(zm_model), "zmax_published_pct": PUBLISHED_REL_PCT["Zmax"],
        "bl_implied_by_sigma_zmax_pct": r(bl_from_z), "bl_published_pct": PUBLISHED_REL_PCT["Bl"],
        "qes_first_order_pct": round(100 * float(np.sqrt((rel("Mms") / 2) ** 2 + (rel("Cms") / 2) ** 2
                                                          + rel("Re") ** 2 + (2 * rel("Bl")) ** 2)), 1),
        # σ_Bl que haría falta para el σ de Qes publicado (primer orden, independencia)
        "bl_first_order_from_qes_pct": round(100 * 0.5 * float(np.sqrt(
            (PUBLISHED_REL_PCT["Qes"] / 100) ** 2 - (rel("Mms") / 2) ** 2 - (rel("Cms") / 2) ** 2
            - rel("Re") ** 2)), 1),
        "bl_first_order_from_zmax_pct": round(
            100 * 0.5 * float(np.hypot(TABLE["Zmax"][1] / (m("Zmax") - m("Re")), rel("Rm"))), 1),
    }


def main(out: Path = OUT) -> dict:
    rel_ok = {k: round(100 * rel(k), 2) for k in PUBLISHED_REL_PCT}
    res = {"source": "Tesis 2020, Fig. 31 (captura del autor, 2026-12-09); atribuida a Laurin y Reichard (2008)",
           "relative_sigma_recomputed_pct": rel_ok,
           "relative_sigma_published_pct": PUBLISHED_REL_PCT,
           "means": mean_checks(), "sigmas": sigma_checks()}
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return res


if __name__ == "__main__":
    r = main()
    for k, v in r["means"].items():
        print(f"{k:15s} {v['published']:>10} {v['computed']:>10} {v['rel_dev_pct']:+7.2f} %  {v['relation']}")
    print(json.dumps(r["sigmas"], indent=1, ensure_ascii=False))
    print({k: (r["relative_sigma_recomputed_pct"][k], v) for k, v in PUBLISHED_REL_PCT.items()
           if abs(r["relative_sigma_recomputed_pct"][k] - v) > 0.01})
