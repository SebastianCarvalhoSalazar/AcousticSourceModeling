"""V1: coherencia interna de las fichas técnicas de ``data/external/catalogo_2a4.csv``.

Para cada ficha se recalculan, con las fórmulas de :class:`TSParameters`, las magnitudes que
otras magnitudes publicadas determinan, y se comparan con el valor publicado:

* fs = 1/(2π√(Mms·Cms));
* Qes = 2π·fs·Mms·Re/Bl², con el fs publicado;
* Qms = 2π·fs·Mms/Rms, solo si la ficha publica Rms;
* Qts = Qes·Qms/(Qes + Qms), con los Q publicados;
* Vas = ρc²·Sd²·Cms; si la ficha no publica Cms, se usa Cms = 1/((2π·fs)²·Mms) y se indica;
* Vd = Sd·Xmax, si la ficha publica ambos.

**Tolerancia** (fijada antes de calcular): la diferencia relativa que explica el redondeo de los
valores publicados. Cada valor se toma con ± media unidad de su última cifra, y se propaga en el
peor caso: suma de |∂ ln y/∂ ln x|·(error relativo de x). Para Vas se suma además 3 % por la
constante ρc² que use cada fabricante: para gas ideal ρc² = γ·P0 = 141,9 kPa a 101,325 kPa sin
depender de la temperatura, pero las constantes habituales (p. ej. ρ = 1,18 kg/m³ y c = 343 m/s
dan 138,8 kPa) difieren en unos pocos por ciento. Una ficha que no cumple se informa; no se corrige.

Uso: python experiments/coherencia_fichas.py  → docs/resultados/coherencia_fichas.json
"""

from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_source_modeling.models.transducer import TSParameters

CATALOG = ROOT / "data" / "external" / "catalogo_2a4.csv"
OUT = ROOT / "docs" / "resultados" / "coherencia_fichas.json"
RHO_C2 = 1.4 * 101325.0  # γ·P0 [Pa]
RHO_C2_TOL = 0.03
FT3 = 0.028316846592  # m³


def _value(row: dict, key: str) -> tuple[float, float] | None:
    """(valor, error relativo de redondeo) del texto publicado, o None si falta."""
    s = row[key].strip()
    if not s:
        return None
    x = float(s)
    decimals = len(s.split(".")[1]) if "." in s else 0
    return x, 0.5 * 10 ** (-decimals) / abs(x)


def _check(published: tuple[float, float], computed: float, rel_tol: float, inputs: str) -> dict:
    dev = computed / published[0] - 1
    tol = rel_tol + published[1]
    return {"published": published[0], "computed": computed, "rel_dev": dev, "rel_tol": tol,
            "ok": abs(dev) <= tol, "from": inputs}


def check_row(row: dict) -> dict:
    v = {k: _value(row, k) for k in ("re_ohm", "fs_Hz", "qms", "qes", "qts", "mms_g", "cms_mm_N", "rms_kg_s",
                                     "bl_Tm", "sd_cm2", "vas", "vd_cm3", "xmax_mm")}
    out = {}
    re, fs, mms, cms, bl, sd = (v[k] for k in ("re_ohm", "fs_Hz", "mms_g", "cms_mm_N", "bl_Tm", "sd_cm2"))
    if mms and cms and sd and re and bl:
        ts = TSParameters(re=re[0], bl=bl[0], mms=mms[0] * 1e-3, cms=cms[0] * 1e-3, rms=1.0, sd=sd[0] * 1e-4)
        if fs:
            out["fs"] = _check(fs, ts.fs, 0.5 * (mms[1] + cms[1]), "Mms, Cms")
    if fs and mms and re and bl and v["qes"]:
        qes = 2 * math.pi * fs[0] * mms[0] * 1e-3 * re[0] / bl[0] ** 2
        out["qes"] = _check(v["qes"], qes, fs[1] + mms[1] + re[1] + 2 * bl[1], "fs, Mms, Re, Bl")
    if fs and mms and v["rms_kg_s"] and v["qms"]:
        qms = 2 * math.pi * fs[0] * mms[0] * 1e-3 / v["rms_kg_s"][0]
        out["qms"] = _check(v["qms"], qms, fs[1] + mms[1] + v["rms_kg_s"][1], "fs, Mms, Rms")
    if v["qes"] and v["qms"] and v["qts"]:
        qe, qm = v["qes"][0], v["qms"][0]
        qts = qe * qm / (qe + qm)
        tol = (qm / (qe + qm)) * v["qes"][1] + (qe / (qe + qm)) * v["qms"][1]
        out["qts"] = _check(v["qts"], qts, tol, "Qes, Qms")
    if v["vas"] and sd:
        vas_pub = v["vas"][0] * (FT3 if row["vas_unidad"] == "ft3" else 1e-3)
        if cms:
            c, ec, src = cms[0] * 1e-3, cms[1], "Sd, Cms"
        elif fs and mms:
            c = 1 / ((2 * math.pi * fs[0]) ** 2 * mms[0] * 1e-3)
            ec, src = 2 * fs[1] + mms[1], "Sd, Cms derivada de fs y Mms"
        else:
            c = None
        if c is not None:
            vas = RHO_C2 * (sd[0] * 1e-4) ** 2 * c
            chk = _check((vas_pub, v["vas"][1]), vas, 2 * sd[1] + ec + RHO_C2_TOL, src)
            chk["published"], chk["computed"] = v["vas"][0], vas / (FT3 if row["vas_unidad"] == "ft3" else 1e-3)
            chk["unit"] = row["vas_unidad"]
            out["vas"] = chk
    if v["vd_cm3"] and sd and v["xmax_mm"]:
        out["vd"] = _check(v["vd_cm3"], sd[0] * v["xmax_mm"][0] * 0.1, sd[1] + v["xmax_mm"][1], "Sd, Xmax")
    return out


def main(out: Path = OUT) -> dict:
    rows = list(csv.DictReader(CATALOG.open(encoding="utf-8")))
    res = {"catalog": str(CATALOG.relative_to(ROOT)), "rho_c2_Pa": RHO_C2, "rho_c2_tol": RHO_C2_TOL, "drivers": {}}
    for row in rows:
        res["drivers"][row["id"]] = {"model": f"{row['fabricante']} {row['modelo']}", "checks": check_row(row)}
    fails = {k: [c for c, x in d["checks"].items() if not x["ok"]] for k, d in res["drivers"].items()}
    res["summary"] = {"n_drivers": len(rows), "n_checks": sum(len(d["checks"]) for d in res["drivers"].values()),
                      "failed": {k: f for k, f in fails.items() if f}}
    out.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return res


if __name__ == "__main__":
    r = main()
    for d in r["drivers"].values():
        line = ", ".join(f"{c} {100 * x['rel_dev']:+.1f}%{'' if x['ok'] else ' ✗'}" for c, x in d["checks"].items())
        print(f"{d['model']:<28} {line}")
    print(r["summary"])
