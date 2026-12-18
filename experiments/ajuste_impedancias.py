"""Verificación V2 (docs/plan_datos_externos.md): ajuste de impedancias publicadas por Dayton
Audio con el modelo TS + bobina (ideal y LR2). Escribe docs/resultados/ajuste_impedancias.json.

Datos: ZMA de los paquetes oficiales (DATS, aire libre, 0,280 Vrms). El del PC68-4 está en el
repositorio desde 2020 (``legacy/validacion_ver10_2020/PC68-4_dats.txt``). Los del PC83-4 y el
PS95-8 no se guardan (data/external/README.md): se leen de ``data/external/descargas/<id>_data.zip``
y, si faltan, se descargan de la URL del catálogo; en ambos casos se comprueba el SHA-256.

Bl no es identificable con la impedancia sola (validation/fitting.py): se fija al valor que
informa DATS en el encabezado de ``TEXT/<modelo>_dats.txt`` del mismo paquete. Los valores DATS
están transcritos abajo; ``check_dats_transcription`` los compara con el archivo.

Uso: python experiments/ajuste_impedancias.py
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import re
import sys
import urllib.request
import warnings
import zipfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_source_modeling.data.loaders import (  # noqa: E402
    ImpedanceMeasurement,
    parse_zma,
)
from datos_tesis import pc68_dayton_zma  # noqa: E402
from acoustic_source_modeling.models.transducer import (  # noqa: E402
    IdealInductor,
    TSParameters,
)
from acoustic_source_modeling.validation.fitting import (  # noqa: E402
    fit_free_air,
    free_air_impedance,
)
from acoustic_source_modeling.validation.metrics import band_mask  # noqa: E402

OUT = ROOT / "docs" / "resultados" / "ajuste_impedancias.json"
CATALOG = ROOT / "data" / "external" / "catalogo_2a4.csv"
DOWNLOADS = ROOT / "data" / "external" / "descargas"
FIT_BAND = (10.0, 20000.0)  # Hz, como en auditoria.md §4.1
TRAIN_BAND, TEST_BAND = (10.0, 2000.0), (2000.0, 20000.0)
THRESHOLD = 0.05  # error relativo RMS de |Z| (plan, fijado antes de ejecutar V2)

# Encabezado DATS de TEXT/<modelo>_dats.txt (unidades del archivo: Ω, Hz, g, mm/N, T·m, mH, mm)
DATS = {
    "dayton_pc68-4": {"modelo": "PC68-4", "D_mm": 52, "fs": 117.1, "re": 3.801, "qms": 2.489,
                      "qes": 0.8718, "qts": 0.6456, "mms_g": 1.724, "cms_mm_N": 1.072, "bl": 2.351,
                      "le_mH": 0.2855},
    "dayton_pc83-4": {"modelo": "PC83-4", "D_mm": 62, "fs": 80.08, "re": 3.911, "qms": 3.406,
                      "qes": 0.6395, "qts": 0.5384, "mms_g": 2.679, "cms_mm_N": 1.474, "bl": 2.872,
                      "le_mH": 0.376},
    "dayton_ps95-8": {"modelo": "PS95-8", "D_mm": 61, "fs": 119.8, "re": 7.049, "qms": 7.334,
                      "qes": 0.8001, "qts": 0.7214, "mms_g": 2.245, "cms_mm_N": 0.786, "bl": 3.858,
                      "le_mH": 0.6281},
}
_HEADER_KEYS = {"D_mm": r"Piston Diameter = ([\d.]+)", "fs": r"f\(s\)= ([\d.]+)",
                "re": r"R\(e\)= ([\d.]+)", "qms": r"Q\(ms\)= ([\d.]+)", "qes": r"Q\(es\)= ([\d.]+)",
                "qts": r"Q\(ts\)= ([\d.]+)", "mms_g": r"M\(ms\)= ([\d.]+)",
                "cms_mm_N": r"C\(ms\)= ([\d.]+)", "bl": r"BL= ([\d.]+)", "le_mH": r"L\(e\)= ([\d.]+)"}


def dats_ts(d: dict) -> TSParameters:
    mms, cms = d["mms_g"] * 1e-3, d["cms_mm_N"] * 1e-3
    rms = 2 * np.pi * d["fs"] * mms / d["qms"]
    return TSParameters(re=d["re"], bl=d["bl"], mms=mms, cms=cms, rms=rms,
                        sd=np.pi * (d["D_mm"] * 1e-3 / 2) ** 2, le=d["le_mH"] * 1e-3,
                        name=f"{d['modelo']} (DATS)")


def catalog_row(driver_id: str) -> dict:
    with CATALOG.open(encoding="utf-8") as fh:
        return next(r for r in csv.DictReader(fh) if r["id"] == driver_id)


def package(driver_id: str, download: bool = True) -> zipfile.ZipFile:
    """Paquete de datos de Dayton (zip), con el hash del catálogo comprobado."""
    row = catalog_row(driver_id)
    path = DOWNLOADS / f"{driver_id}_data.zip"
    if path.exists():
        data = path.read_bytes()
    elif download:
        with urllib.request.urlopen(row["url_datos"], timeout=60) as r:  # URL del catálogo (https)
            data = r.read()
    else:
        raise FileNotFoundError(path)
    if hashlib.sha256(data).hexdigest() != row["sha256_datos"]:
        raise ValueError(f"{driver_id}: el SHA-256 del paquete no coincide con el catálogo")
    if not path.exists():
        DOWNLOADS.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    return zipfile.ZipFile(io.BytesIO(data))


def check_dats_transcription(driver_id: str, zf: zipfile.ZipFile) -> None:
    d = DATS[driver_id]
    text = zf.read(f"TEXT/{d['modelo']}_dats.txt").decode("latin-1")
    for key, pat in _HEADER_KEYS.items():
        m = re.search(pat, text)
        if m is None or float(m.group(1)) != d[key]:
            raise ValueError(f"{driver_id}: {key} transcrito {d[key]} ≠ archivo {m and m.group(1)}")


def measurement(driver_id: str, download: bool = True) -> tuple[ImpedanceMeasurement, str]:
    if driver_id == "dayton_pc68-4":
        legacy = pc68_dayton_zma()
        if (DOWNLOADS / f"{driver_id}_data.zip").exists():  # comprobación opcional
            zf = package(driver_id, download=False)
            check_dats_transcription(driver_id, zf)
            pkg = parse_zma(zf.read("ZMA/PC68-4.zma").decode("latin-1"), "ZMA/PC68-4.zma")
            if not (np.array_equal(pkg.f, legacy.f) and np.array_equal(pkg.z, legacy.z)):
                raise ValueError("el ZMA del paquete no coincide con el del repositorio")
        return legacy, "legacy/validacion_ver10_2020/PC68-4_dats.txt"
    zf = package(driver_id, download)
    check_dats_transcription(driver_id, zf)
    name = f"ZMA/{DATS[driver_id]['modelo']}.zma"
    return parse_zma(zf.read(name).decode("latin-1"), name), f"{catalog_row(driver_id)['url_datos']} → {name}"


def rel_errors(f, z_model, z_meas, band) -> dict:
    m = band_mask(f, *band)
    e = (np.abs(z_model[m]) - np.abs(z_meas[m])) / np.abs(z_meas[m])
    i = int(np.argmax(np.abs(e)))
    return {"rms_pct": round(100 * float(np.sqrt(np.mean(e**2))), 2),
            "max_abs_pct": round(100 * float(abs(e[i])), 2), "f_max_Hz": round(float(f[m][i]), 1),
            "n_points": int(m.sum())}


def ts_summary(ts: TSParameters) -> dict:
    return {"re_ohm": round(ts.re, 3), "fs_Hz": round(ts.fs, 2), "qms": round(ts.qms, 3),
            "qes": round(ts.qes, 3), "qts": round(ts.qts, 3), "mms_g": round(ts.mms * 1e3, 3),
            "cms_mm_N": round(ts.cms * 1e3, 3), "rms_kg_s": round(ts.rms, 4), "bl_Tm": ts.bl}


def analyze(driver_id: str, download: bool = True) -> dict:
    meas, source = measurement(driver_id, download)
    ts0 = dats_ts(DATS[driver_id])
    w = 2 * np.pi * meas.f
    out: dict = {"source": source, "dats": ts_summary(ts0), "bl_fixed_Tm": ts0.bl}
    full = meas.band(*FIT_BAND)
    train = meas.band(*TRAIN_BAND)
    out["dats_params_ideal_inductor"] = rel_errors(
        meas.f, free_air_impedance(ts0, IdealInductor(ts0.le), w), meas.z, FIT_BAND)
    for coil in ("ideal", "lr2"):
        fit = fit_free_air(full.f, full.z, ts0, coil)
        hold = fit_free_air(train.f, train.z, ts0, coil)
        out[coil] = {
            "success": fit.success,
            "fit_band": rel_errors(meas.f, free_air_impedance(fit.ts, fit.coil, w), meas.z, FIT_BAND),
            "holdout_test_2-20kHz": rel_errors(meas.f, free_air_impedance(hold.ts, hold.coil, w),
                                               meas.z, TEST_BAND),
            "ts": ts_summary(fit.ts),
            "coil": {k: float(f"{v:.4g}") for k, v in fit.coil.__dict__.items()},
            "vs_dats_pct": {k: round(100 * (getattr(fit.ts, k) / getattr(ts0, k) - 1), 1)
                            for k in ("re", "mms", "cms", "rms")}
                           | {"fs": round(100 * (fit.ts.fs / ts0.fs - 1), 1),
                              "qts": round(100 * (fit.ts.qts / ts0.qts - 1), 1)},
        }
    # Sensibilidad: Re fijo en el valor en continua que informa DATS (|Z| a pocos Hz)
    fit = fit_free_air(full.f, full.z, ts0, "lr2", fix_re=True)
    out["lr2_re_fixed_dats"] = {
        "fit_band": rel_errors(meas.f, free_air_impedance(fit.ts, fit.coil, w), meas.z, FIT_BAND),
        "ts": ts_summary(fit.ts),
        "coil": {k: float(f"{v:.4g}") for k, v in fit.coil.__dict__.items()}}
    out["low_freq_abs_z_3-10Hz_ohm"] = round(float(np.median(np.abs(meas.band(3, 10).z))), 3)
    out["passes_criterion"] = out["lr2"]["fit_band"]["rms_pct"] < 100 * THRESHOLD
    return out


def main(out: Path = OUT, download: bool = True) -> dict:
    warnings.simplefilter("ignore", RuntimeWarning)
    res = {"criterion": {"metric": "RMS de (|Z_modelo| − |Z_medida|)/|Z_medida|",
                         "band_Hz": list(FIT_BAND), "threshold_pct": 100 * THRESHOLD, "coil": "lr2"},
           "drivers": {d: analyze(d, download) for d in DATS}}
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return res


if __name__ == "__main__":
    r = main()
    for d, v in r["drivers"].items():
        print(d, "ideal", v["ideal"]["fit_band"], "lr2", v["lr2"]["fit_band"],
              "holdout lr2", v["lr2"]["holdout_test_2-20kHz"]["rms_pct"], "pasa", v["passes_criterion"])
