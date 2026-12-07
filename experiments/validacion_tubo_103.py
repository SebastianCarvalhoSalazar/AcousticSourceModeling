"""Validación del tubo de 1,03 m (plan 4d) contra source_data.mat y measured_data.mat.

Una fuente de Thévenin (Ps, Zs) excita un tubo de 1,03 m y 25 mm de diámetro interior
abierto en el otro extremo; se miden |p| en la boca y a 0,5 m. Escribe
docs/resultados/validacion_tubo_103.json y docs/resultados/tubo_103.png.

Uso: python experiments/validacion_tubo_103.py
"""

from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_source_modeling.data.loaders import tube_103  # noqa: E402
from acoustic_source_modeling.models.thevenin import AcousticTheveninSource  # noqa: E402
from acoustic_source_modeling.models.waveguide import (LegacyViscousTube, LosslessTube,  # noqa: E402
                                                       ZwikkerKostenTube, plane_wave_cutoff)
from acoustic_source_modeling.physics.air import AirProperties  # noqa: E402
from acoustic_source_modeling.physics.radiation import (UnflangedLowKa,  # noqa: E402
                                                        simple_source_pressure)

OUT = ROOT / "docs" / "resultados"

# Geometría y temperatura de Lossles_And_Lossly_Transmission_Line.m (no hay otra fuente).
LENGTH, RADIUS, R_FAR, T_CELSIUS = 1.03, 0.0125, 0.5, 21.0
LENGTHS = (1.02, 1.025, 1.03, 1.035, 1.04)
# Bandas: las dos del script de 2020 (20-1500 Hz en VALIDACION.md; 550-2880 Hz marcadas en
# sus figuras), 20-200 Hz, 200-2190 Hz (sobre la 1.ª resonancia y con ka <= 0,5), 2190-3200 Hz
# y 200-3200 Hz.
BANDS = [(20, 1500), (550, 2880), (20, 200), (200, 2190), (2190, 3200), (200, 3200)]


def legacy_air() -> AirProperties:
    """Constantes del script: R = 8,31, M = 29e-3, ρ = 1,2041, μ = 21·1,84e-5/20 (sic)."""
    tk = 273.15 + T_CELSIUS
    return AirProperties(rho=1.2041, c=(1.4 * 8.31 * tk / 29e-3) ** 0.5, mu=21 * 1.84e-5 / 20)


def spl(p):
    return 20 * np.log10(np.abs(p) / 20e-6)


def band_stats(f, err_db):
    out = {}
    for lo, hi in BANDS:
        e = err_db[(f >= lo) & (f <= hi)]
        out[f"{lo}-{hi}"] = {"rms": round(float(np.sqrt(np.mean(e**2))), 2),
                             "bias": round(float(np.mean(e)), 2)}
    return out


def solve(m, tube, termination, air, length=LENGTH):
    w = 2 * np.pi * m.f
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # ka > 0,5 sobre 2,19 kHz: se informa aparte
        zr = termination.acoustic_impedance(w, air, RADIUS)
    return AcousticTheveninSource(m.ps, m.zs).drive(tube(RADIUS, length).abcd(w, air), zr), zr


def peaks(f, level_db, fmin=150.0, fmax=3150.0):
    """Máximos con prominencia >= 2 dB; se excluye el borde superior (picos espurios en 3182-3195 Hz)."""
    sel = (f >= fmin) & (f <= fmax)
    idx, _ = find_peaks(level_db[sel], prominence=2.0)
    return f[sel][idx]


def match_peaks(f_meas, f_model, tol=50.0):
    pairs = [(fm, f_model[np.argmin(np.abs(f_model - fm))]) for fm in f_meas]
    return [(a, b) for a, b in pairs if abs(a - b) <= tol]


def main() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    m = tube_103()
    f, w = m.f, 2 * np.pi * m.f
    meas_mouth = spl(m.p_mouth)
    air = AirProperties.from_temperature(T_CELSIUS)
    lair = legacy_air()
    res: dict = {"data": {
        "n": int(f.size), "f_Hz": [float(f[0]), float(f[-1])],
        "re_zs_negative": [float(x) for x in f[m.zs.real < 0]],
        "ka_max": round(float(w[-1] / air.c * RADIUS), 3),
        "f_ka_0.5": round(float(0.5 * air.c / (2 * np.pi * RADIUS)), 1),
        "plane_wave_cutoff_Hz": round(plane_wave_cutoff(RADIUS, air.c), 1)}}
    low = (f >= 20) & (f <= 100)
    i_min = int(np.argmin(meas_mouth[low]))
    res["data"]["mouth_min_20_100Hz"] = {"f": float(f[low][i_min]), "spl": round(float(meas_mouth[low][i_min]), 1)}

    models = {
        "legacy_sin_perdidas": (LosslessTube, UnflangedLowKa(end_correction=0.6, warn=False), lair),
        "legacy_viscoso": (LegacyViscousTube, UnflangedLowKa(end_correction=0.6, warn=False), lair),
        "sin_perdidas": (LosslessTube, UnflangedLowKa(), air),
        "zwikker_kosten": (ZwikkerKostenTube, UnflangedLowKa(), air),
    }
    sols = {k: solve(m, *v) for k, v in models.items()}
    res["mouth"] = {k: band_stats(f, spl(s.p_out) - meas_mouth) for k, (s, _) in sols.items()}

    # Resonancias: dependen de la longitud, c, la corrección de extremo y Zs, no del nivel.
    fp_meas = peaks(f, meas_mouth)
    res["peaks"] = {"measured": [float(x) for x in fp_meas]}
    for k in ("sin_perdidas", "zwikker_kosten"):
        pairs = match_peaks(fp_meas, peaks(f, spl(sols[k][0].p_out)))
        d = np.array([b - a for a, b in pairs])
        r = np.array([(b - a) / a for a, b in pairs])
        res["peaks"][k] = {"matched": len(pairs), "mean_dHz": round(float(d.mean()), 1),
                           "max_abs_dHz": round(float(np.abs(d).max()), 1),
                           "mean_rel_pct": round(100 * float(r.mean()), 2),
                           "max_abs_rel_pct": round(100 * float(np.abs(r).max()), 2)}

    # Sensibilidad a la longitud (no medida con incertidumbre conocida).
    res["length_sensitivity"] = {
        f"{L:.3f}": band_stats(f, spl(solve(m, ZwikkerKostenTube, UnflangedLowKa(), air, L)[0].p_out)
                               - meas_mouth) for L in LENGTHS}

    # Radiación: |p(0,5 m)| / |p_boca| no depende de Ps ni de Zs. Con la boca como fuente
    # simple, p_lejos/p_boca = jωρ/(Ω r Z_rad).
    zk, zr = sols["zwikker_kosten"]
    meas_ratio = 20 * np.log10(m.p_far / m.p_mouth)
    meas_far = spl(m.p_far)
    res["radiation"] = {}
    for name, omega_solid in (("monopolo_4pi", 4 * np.pi), ("semiespacio_2pi_legacy", 2 * np.pi)):
        ratio = 20 * np.log10(np.abs(simple_source_pressure(1.0, w, air, R_FAR, omega_solid) / zr))
        res["radiation"][name] = {
            "ratio_far_mouth": band_stats(f, ratio - meas_ratio),
            "far_field": band_stats(f, spl(simple_source_pressure(zk.u_out, w, air, R_FAR, omega_solid))
                                    - meas_far)}
    (OUT / "validacion_tubo_103.json").write_text(json.dumps(res, indent=2, ensure_ascii=False))
    plot(f, m, sols, zr, air, w, meas_ratio)
    return res


def plot(f, m, sols, zr, air, w, meas_ratio):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    blue, orange, green = "#257de0", "#f47230", "#00b894"
    fig, ax = plt.subplots(2, 1, figsize=(10, 8), sharex=True, constrained_layout=True)
    ax[0].plot(f, spl(m.p_mouth), color="0.2", lw=1.2, label="Medido")
    ax[0].plot(f, spl(sols["legacy_sin_perdidas"][0].p_out), color=orange, lw=1, label="2020 (sin pérdidas)")
    ax[0].plot(f, spl(sols["zwikker_kosten"][0].p_out), color=blue, lw=1, label="Zwikker–Kosten")
    ax[0].set_ylabel("SPL en la boca [dB re 20 µPa]")
    ax[0].set_ylim(20, 105)
    ax[0].legend(loc="lower right", frameon=False)
    ax[0].set_title("Tubo de 1,03 m: presión en la boca")
    ax[1].plot(f, meas_ratio, color="0.2", lw=1.2, label="Medido")
    for omega_solid, c, lab in ((4 * np.pi, blue, "Fuente simple, campo libre (Ω = 4π)"),
                                (2 * np.pi, green, "Semiespacio (Ω = 2π, script de 2020)")):
        ax[1].plot(f, 20 * np.log10(np.abs(simple_source_pressure(1.0, w, air, R_FAR, omega_solid) / zr)),
                   color=c, lw=1.2, label=lab)
    ax[1].set_ylim(-50, -25)
    ax[1].set_ylabel("|p(0,5 m)| / |p boca| [dB]")
    ax[1].set_xlabel("Frecuencia [Hz]")
    ax[1].set_xlim(0, 3200)
    ax[1].legend(loc="lower left", frameon=False)
    ax[1].set_title("Radiación: cociente campo lejano / boca (no depende de Ps ni de Zs)")
    for a in ax:
        a.axvline(0.5 * air.c / (2 * np.pi * RADIUS), color="0.6", ls=":", lw=1)
        a.grid(alpha=0.3)
    ax[0].annotate("ka = 0,5", (0.5 * air.c / (2 * np.pi * RADIUS) + 20, 24), color="0.4", fontsize=8)
    fig.savefig(OUT / "tubo_103.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, ensure_ascii=False))
