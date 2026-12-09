"""Banco de fuentes a partir de una medición de impedancia y un archivo de configuración.

Primer paso de la cadena de diseño de arreglos (ver ``docs/integracion.md``):

    impedancia medida (REW) ─► ajuste TS + bobina ─► Monte Carlo ─► banco ``.npz`` (contrato v1)

El segundo paso, el diseño de los filtros, lo hace AcousticBeamforming
(``acoustic_beamforming.design``) leyendo solo el archivo.

Configuración (JSON). Las rutas relativas se resuelven desde el directorio del archivo:

.. code-block:: json

    {
      "impedance_file": "ruta/al/ZE_aire_libre.txt",
      "fit": {"band_hz": [10, 20000], "points": 400, "coil": "lr2"},
      "initial": {"re": 3.8, "bl": 2.579, "mms": 0.00216, "cms": 0.000873,
                  "rms": 0.55, "sd": 0.00212, "le": 0.000304},
      "name": "PC68-4",
      "bl_provenance": "masa añadida de 5 g (REW, Matriz_Total.m)",
      "temperature_c": 20.0,
      "frequencies_hz": [125, 250, 500, 1000, 2000, 4000],
      "n_arrays": 120, "n_sources": 16, "seed": 2026, "vg": 2.83,
      "sigma_rel": {"bl": 0.02, "re": 0.0073, "mms": 0.0512, "cms": 0.0757, "rms": 0.0747},
      "sigma_provenance": "tesis (sin verificar, bloqueo B2)",
      "output": "banco.npz"
    }

``bl_provenance`` y ``sigma_provenance`` son obligatorios. Con la impedancia eléctrica sola, Bl
no es identificable: se fija en ``initial.bl`` (``validation.fitting``). Los σ definen toda la
incertidumbre que verá el diseño. Ambos viajan en los metadatos del banco y en el reporte del
diseño.

Uso: ``python -m acoustic_source_modeling.simulation.bank_builder config.json``
"""

from __future__ import annotations

import argparse
import json
import warnings
from pathlib import Path
from typing import Any, Mapping

import numpy as np

from ..data.loaders import load_rew_impedance
from ..models.transducer import TSParameters
from ..physics.air import AirProperties
from ..validation.fitting import fit_free_air, free_air_impedance
from .source_bank import SourceBank, generate_source_bank

REQUIRED = ("impedance_file", "initial", "bl_provenance", "temperature_c", "frequencies_hz",
            "n_arrays", "n_sources", "seed", "sigma_rel", "sigma_provenance")
TS_KEYS = ("re", "bl", "mms", "cms", "rms", "sd")


def _check(config: Mapping[str, Any]) -> None:
    missing = [k for k in REQUIRED if k not in config]
    if missing:
        raise ValueError(f"faltan claves en la configuración: {', '.join(missing)}")
    for k in ("bl_provenance", "sigma_provenance"):
        if not str(config[k]).strip():
            raise ValueError(f"'{k}' no puede estar vacío: documenta de dónde sale el valor")
    missing_ts = [k for k in TS_KEYS if k not in config["initial"]]
    if missing_ts:
        raise ValueError(f"faltan parámetros iniciales: {', '.join(missing_ts)}")
    f = np.asarray(config["frequencies_hz"], dtype=float)
    if f.ndim != 1 or f.size == 0 or np.any(f <= 0) or np.any(np.diff(f) <= 0):
        raise ValueError("frequencies_hz debe ser una lista creciente de frecuencias positivas")
    if int(config["n_arrays"]) < 2 or int(config["n_sources"]) < 1:
        raise ValueError("n_arrays >= 2 y n_sources >= 1")


def build_bank(config: Mapping[str, Any], base_dir: str | Path = ".") -> tuple[SourceBank, dict]:
    """Ajusta el modelo a la medición y genera el banco. Devuelve (banco, resumen del ajuste)."""
    _check(config)
    base = Path(base_dir)
    path = Path(config["impedance_file"])
    meas = load_rew_impedance(path if path.is_absolute() else base / path)
    fit_cfg = {"band_hz": [10.0, 20000.0], "points": 400, "coil": "lr2", **config.get("fit", {})}
    meas = meas.band(*fit_cfg["band_hz"]).decimate_log(int(fit_cfg["points"]))
    ini = config["initial"]
    ts0 = TSParameters(**{k: float(ini[k]) for k in TS_KEYS}, le=float(ini.get("le", 0.0)))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        fit = fit_free_air(meas.f, meas.z, ts0, fit_cfg["coil"])
    if not fit.success:
        raise RuntimeError("el ajuste de la impedancia no convergió")
    name = str(config.get("name", ts0.name or "altavoz"))
    nominal = TSParameters(re=fit.ts.re, bl=fit.ts.bl, mms=fit.ts.mms, cms=fit.ts.cms, rms=fit.ts.rms,
                           sd=fit.ts.sd, name=f"{name}, {fit_cfg['coil'].upper()} ajustado a {meas.source}")
    air = AirProperties.from_temperature(float(config["temperature_c"]))
    notes = (f"Bl fijo: {config['bl_provenance']}. σ: {config['sigma_provenance']}. "
             f"Ajuste: {meas.source}, {fit.n_points} puntos, {fit_cfg['band_hz'][0]:g}–"
             f"{fit_cfg['band_hz'][1]:g} Hz. {config.get('notes', '')}").strip()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        bank = generate_source_bank(nominal, fit.coil, air, np.asarray(config["frequencies_hz"], float),
                                    int(config["n_arrays"]), int(config["n_sources"]),
                                    dict(config["sigma_rel"]), seed=int(config["seed"]),
                                    vg=float(config.get("vg", 2.83)), notes=notes)
    bank.metadata["provenance"] = {"bl": config["bl_provenance"], "sigma": config["sigma_provenance"],
                                   "impedance_file": meas.source}
    zfit = np.abs(meas.z)
    zmod = free_air_impedance(fit.ts, fit.coil, 2 * np.pi * meas.f)
    summary = {"fs_hz": round(nominal.fs, 2), "qts": round(nominal.qts, 3),
               "rms_rel_error": round(float(np.sqrt(np.mean(np.abs(zmod - meas.z) ** 2 / zfit**2))), 4),
               "n_points": fit.n_points}
    return bank, summary


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("config", type=Path)
    ap.add_argument("-o", "--output", type=Path, help="archivo .npz (sustituye a 'output')")
    args = ap.parse_args(argv)
    config = json.loads(args.config.read_text(encoding="utf-8"))
    bank, summary = build_bank(config, args.config.parent)
    out = args.output or args.config.parent / config.get("output", "banco.npz")
    bank.save(out)
    g = bank.gains
    print(f"{out}: {g.shape[0]} arreglos × {g.shape[1]} fuentes × {g.shape[2]} frecuencias; "
          f"fs = {summary['fs_hz']} Hz, Qts = {summary['qts']}, "
          f"error relativo RMS del ajuste = {100 * summary['rms_rel_error']:.2f} %")


if __name__ == "__main__":
    main()
