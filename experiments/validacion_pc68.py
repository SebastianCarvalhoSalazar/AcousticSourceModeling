"""Validación del modelo contra las mediciones REW del Dayton PC68-4 y contra el datasheet
del Peerless TA6FD00-04. Escribe docs/resultados/validacion_pc68.json y las figuras.

Uso: python experiments/validacion_pc68.py
"""

from __future__ import annotations

import json
import sys
import warnings
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_source_modeling.data.loaders import pc68_free_air, pc68_tube_206  # noqa: E402
from acoustic_source_modeling.models.source import LoudspeakerSystem, legacy_system  # noqa: E402
from acoustic_source_modeling.models.transducer import IdealInductor, TSParameters  # noqa: E402
from acoustic_source_modeling.models.waveguide import ZwikkerKostenTube, plane_wave_cutoff  # noqa: E402
from acoustic_source_modeling.physics.air import AirProperties, legacy_srcmodeling  # noqa: E402
from acoustic_source_modeling.physics.radiation import BaffledPiston, UnflangedLowKa  # noqa: E402
from acoustic_source_modeling.validation.fitting import fit_free_air, free_air_impedance  # noqa: E402
from acoustic_source_modeling.validation.metrics import (band_mask, peak_frequency,  # noqa: E402
                                                         rms_magnitude_error)

OUT = ROOT / "docs" / "resultados"
BANDS = [(20, 1000), (1000, 3000), (3000, 20000), (1000, 20000)]

REW_5G = TSParameters(re=3.8, bl=2.579, mms=2.16e-3, cms=0.873e-3, rms=0.550, sd=0.00212,
                      le=0.304e-3, name="PC68-4 Matriz_Total.m (REW, masa añadida 5 g)")
PEERLESS = TSParameters(re=3.4, bl=1.93, mms=1.43e-3, cms=907.7e-6, rms=0.4282, sd=15.2e-4,
                        le=0.02e-3, name="Peerless TA6FD00-04 datasheet")
# Longitud: el autor de la medición indica 20,6–20,7 cm (dic. 2026); se usa el punto medio.
TUBE_RADIUS, TUBE_AREA_CODE, TUBE_LENGTH = 0.0325, 0.0033, 0.2065
TUBE_LENGTH_RANGE = (0.206, 0.207)


def errs(f, z_model, z_meas):
    return {f"{lo}-{hi}": round(rms_magnitude_error(z_model[band_mask(f, lo, hi)],
                                                     z_meas[band_mask(f, lo, hi)]), 3)
            for lo, hi in BANDS}


def tube_impedance(ts, coil, air, f, termination, length=None):
    """Altavoz ajustado al aire libre + tubo en la cara delantera.

    Se resta la masa de aire de una cara (8ρa³/3, supuesto de pantalla) y se suma la
    impedancia de entrada del tubo reflejada al dominio mecánico (Sd²·Z_in).
    """
    w = 2 * np.pi * f
    zin = ZwikkerKostenTube(TUBE_RADIUS, TUBE_LENGTH if length is None else length).abcd(w, air).input_impedance(
        termination.acoustic_impedance(w, air, TUBE_RADIUS))
    zm = (ts.rms + 1j * w * (ts.mms - 8 * air.rho * ts.radius**3 / 3) + 1 / (1j * w * ts.cms)
          + ts.sd**2 * zin)
    return coil.blocked_impedance(w, ts.re) + ts.bl**2 / zm


def main() -> dict:
    warnings.simplefilter("ignore", RuntimeWarning)
    OUT.mkdir(parents=True, exist_ok=True)
    fa, tu = pc68_free_air(), pc68_tube_206()
    air = AirProperties.from_temperature(24.6)  # Tc de Matriz_Total.m (no hay registro medido)
    res: dict = {"air": air.__dict__, "measurements": [fa.source, tu.source]}

    # 1. Línea base: parámetros de Matriz_Total.m (Re = 3.8, inductor ideal)
    z_leg = free_air_impedance(REW_5G, IdealInductor(REW_5G.le), 2 * np.pi * fa.f)
    res["free_air_legacy_params"] = errs(fa.f, z_leg, fa.z)
    z_leg473 = free_air_impedance(TSParameters(**{**REW_5G.__dict__, "re": 4.73}),
                                  IdealInductor(REW_5G.le), 2 * np.pi * fa.f)
    res["free_air_legacy_params_re473"] = errs(fa.f, z_leg473, fa.z)

    # 2. Retención en frecuencia: ajuste 10 Hz–2 kHz, evaluación 2–20 kHz
    train = fa.band(10, 2000).decimate_log(300)
    res["holdout_frequency"] = {}
    for coil in ("ideal", "lr2"):
        fit = fit_free_air(train.f, train.z, REW_5G, coil)
        z = free_air_impedance(fit.ts, fit.coil, 2 * np.pi * fa.f)
        m = band_mask(fa.f, 2000, 20000)
        res["holdout_frequency"][coil] = {
            "train_20-2000": round(rms_magnitude_error(z[band_mask(fa.f, 20, 2000)],
                                                       fa.z[band_mask(fa.f, 20, 2000)]), 3),
            "test_2000-20000": round(rms_magnitude_error(z[m], fa.z[m]), 3)}

    # 3. Ajuste completo al aire libre y retención en la medición con tubo
    full = fa.band(10, 20000).decimate_log(400)
    fits = {c: fit_free_air(full.f, full.z, REW_5G, c) for c in ("ideal", "lr2")}
    res["fit_full"] = {c: {"ts": {k: float(v) for k, v in r.ts.__dict__.items() if k != "name"},
                           "coil": {k: float(v) for k, v in r.coil.__dict__.items()},
                           "fs_Hz": round(r.ts.fs, 2), "qts": round(r.ts.qts, 3),
                           "free_air_err": errs(fa.f, free_air_impedance(r.ts, r.coil, 2 * np.pi * fa.f), fa.z)}
                       for c, r in fits.items()}
    lr2 = fits["lr2"]
    res["tube"] = {"cutoff_Hz": round(plane_wave_cutoff(TUBE_RADIUS, air.c), 1),
                   "area_from_radius": float(np.pi * TUBE_RADIUS**2), "area_in_code": TUBE_AREA_CODE,
                   "fs_measured_free_air": round(peak_frequency(fa.f, fa.z, 50, 300), 2),
                   "fs_measured_tube": round(peak_frequency(tu.f, tu.z, 50, 300), 2)}
    for name, term in (("unflanged_lowka", UnflangedLowKa(warn=False)), ("baffled", BaffledPiston())):
        for cname, ts, coil in (("legacy_params", REW_5G, IdealInductor(REW_5G.le)),
                                ("lr2_fit", lr2.ts, lr2.coil)):
            z = tube_impedance(ts, coil, air, tu.f, term)
            res["tube"][f"{cname}/{name}"] = {"fs_model": round(peak_frequency(tu.f, z, 50, 300), 2),
                                              "err": errs(tu.f, z, tu.z)}
    z_no_tube = free_air_impedance(lr2.ts, lr2.coil, 2 * np.pi * tu.f)
    res["tube"]["lr2_fit/ignoring_tube"] = {"err": errs(tu.f, z_no_tube, tu.z)}
    # resonancia de cuarto de onda: diferencia |Z_tubo| − |Z_libre|, medida y modelada
    z_t = tube_impedance(lr2.ts, lr2.coil, air, tu.f, UnflangedLowKa(warn=False))
    m = band_mask(tu.f, 300, 600)
    d_meas = np.abs(tu.z) - np.abs(fa.z)
    d_mod = np.abs(z_t) - np.abs(z_no_tube)
    im, iM = np.argmax(np.abs(d_meas[m])), np.argmax(np.abs(d_mod[m]))
    res["tube"]["quarter_wave"] = {"f_measured": round(float(tu.f[m][im]), 1),
                                   "dZ_measured": round(float(d_meas[m][im]), 2),
                                   "f_model": round(float(tu.f[m][iM]), 1),
                                   "dZ_model": round(float(d_mod[m][iM]), 2)}
    res["tube"]["quarter_wave_vs_length"] = {}
    for length in TUBE_LENGTH_RANGE:
        d = (np.abs(tube_impedance(lr2.ts, lr2.coil, air, tu.f, UnflangedLowKa(warn=False), length))
             - np.abs(z_no_tube))
        res["tube"]["quarter_wave_vs_length"][str(length)] = round(float(tu.f[m][np.argmax(np.abs(d[m]))]), 1)
    # Hipótesis H1 (bloqueo B1): condición de operación distinta entre sesiones. Se reajustan
    # Re, Cms y Rms sobre la medición con tubo, con el tubo modelado y Mms, Bl y bobina fijos.
    tr = tu.band(10, 20000).decimate_log(400)

    def with_p(p):
        return replace(lr2.ts, re=p[0], cms=p[1], rms=p[2])

    def resid_h(lp, tube: bool):
        t = with_p(np.exp(lp))
        zz = (tube_impedance(t, lr2.coil, air, tr.f, UnflangedLowKa(warn=False)) if tube
              else free_air_impedance(t, lr2.coil, 2 * np.pi * tr.f))
        e = (zz - tr.z) / np.abs(tr.z)
        return np.concatenate([e.real, e.imag])

    x0 = np.log([lr2.ts.re, lr2.ts.cms, lr2.ts.rms])
    for label, tube in (("H1_refit_with_tube", True), ("H0_refit_without_tube", False)):
        p = np.exp(least_squares(resid_h, x0, args=(tube,)).x)
        t = with_p(p)
        zz = (tube_impedance(t, lr2.coil, air, tu.f, UnflangedLowKa(warn=False)) if tube
              else free_air_impedance(t, lr2.coil, 2 * np.pi * tu.f))
        res["tube"][label] = {"re": round(p[0], 3), "cms_change_pct": round(100 * (p[1] / lr2.ts.cms - 1), 1),
                              "rms": round(p[2], 3), "fs_model": round(peak_frequency(tu.f, zz, 50, 300), 2),
                              "err": errs(tu.f, zz, tu.z)}
    hf = band_mask(tu.f, 600, 20000)
    res["tube"]["median_offset_tube_minus_free_600-20k"] = round(float(np.median(d_meas[hf])), 3)

    # 4. Peerless: datasheet vs modelo físico (pantalla infinita, ambas caras) vs legacy
    f = np.arange(50.0, 20001.0, 1.0)
    phys = LoudspeakerSystem(PEERLESS, IdealInductor(PEERLESS.le), AirProperties.from_temperature(20.0)).solve(f)
    leg = legacy_system(TSParameters(**{**PEERLESS.__dict__, "mms": 1.4e-3}), legacy_srcmodeling(), 0.0).solve(f)
    i1k = int(np.argmin(abs(f - 1000)))
    res["peerless"] = {"datasheet": {"fs": "140 ±15 %", "spl_2.83V_1m": "83.9 ±1", "xmax_mm": 1.0},
                       "physical": {"fs": round(peak_frequency(f, phys.ze, 80, 300), 1),
                                    "spl_1k": round(float(phys.spl_axis()[i1k]), 2),
                                    "xpeak_mm_max": round(float(phys.excursion_peak.max() * 1e3), 2)},
                       "legacy": {"fs": round(peak_frequency(f, leg.ze, 80, 300), 1),
                                  "spl_1k": round(float(leg.spl_axis()[i1k]), 2),
                                  "xpeak_mm_max": round(float(leg.excursion_peak.max() * 1e3), 2)},
                       "max_abs_spl_diff_1k_20k_dB": round(float(np.max(np.abs(
                           phys.spl_axis()[f >= 1000] - leg.spl_axis()[f >= 1000]))), 2)}

    (OUT / "validacion_pc68.json").write_text(json.dumps(res, indent=2, ensure_ascii=False))
    try:
        from acoustic_source_modeling.visualization.plots import plot_impedance
        b = band_mask(fa.f, 10, 20000)  # REW exporta puntos < 10 Hz sin señal útil
        fa, tu = fa.band(10, 20000), tu.band(10, 20000)
        z_leg, z_t, z_no_tube = z_leg[b], z_t[b], z_no_tube[b]
        plot_impedance([("Medición REW (aire libre)", fa.f, fa.z),
                        ("Legacy: Re=3.8, Le ideal", fa.f, z_leg),
                        ("LR2 ajustado", fa.f, free_air_impedance(lr2.ts, lr2.coil, 2 * np.pi * fa.f))],
                       OUT / "pc68_aire_libre.png", "Dayton PC68-4, aire libre")
        plot_impedance([("Medición REW (tubo 20,6 cm)", tu.f, tu.z),
                        ("LR2 + tubo ZK (predicción)", tu.f, z_t),
                        ("LR2 sin tubo", tu.f, z_no_tube)],
                       OUT / "pc68_tubo.png", "Dayton PC68-4, tubo de 20,6 cm (retención)")
    except ImportError:
        pass
    return res


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, ensure_ascii=False))
