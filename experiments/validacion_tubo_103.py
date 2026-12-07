"""Validación del tubo de 1,03 m (plan 4d) contra source_data.mat y measured_data.mat.

Montaje según el enunciado del curso ("Proyecto Final - V2.pdf", Drive del proyecto): un
driver de compresión SAMMI NSU-50N, caracterizado (Ps, Zs) en tubo de impedancia por el
método de función de transferencia con múltiples micrófonos, excita un tubo de acrílico de
1,03 m y 25 mm de diámetro interior, sin pestaña, en cámara anecoica. Micrófono de 1/4" dentro
del tubo, 30 mm antes de la boca; micrófono de 1/2" a 0,5 m en el eje. 21 °C, ρ = 1,2041 kg/m³.
Banda de mayor confianza de la caracterización de la fuente: 550-2880 Hz.

El script de 2020 evaluaba la presión en el plano de la boca; aquí se reproduce para
trazabilidad y se compara con la posición documentada del micrófono. Escribe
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

# Montaje del enunciado (coincide con Lossles_And_Lossly_Transmission_Line.m).
LENGTH, RADIUS, R_FAR, T_CELSIUS, MIC_INSIDE = 1.03, 0.0125, 0.5, 21.0, 0.03
LENGTHS = (1.02, 1.025, 1.03, 1.035, 1.04)
MIC_POSITIONS = tuple(round(0.01 * i, 2) for i in range(9))  # 0 a 8 cm; solo diagnóstico
TRUSTED = "550-2880"
# Bandas: 550-2880 Hz (confianza de la fuente, según el enunciado); 20-1500 Hz (VALIDACION.md);
# 20-200 Hz y 200-550 Hz por debajo de la banda confiable; 2880-3200 Hz por encima.
BANDS = [(550, 2880), (20, 1500), (20, 200), (200, 550), (2880, 3200)]


def legacy_air() -> AirProperties:
    """Constantes del script: R = 8,31, M = 29e-3, ρ = 1,2041, μ = 21·1,84e-5/20 (sic)."""
    tk = 273.15 + T_CELSIUS
    return AirProperties(rho=1.2041, c=(1.4 * 8.31 * tk / 29e-3) ** 0.5, mu=21 * 1.84e-5 / 20)


def spl(p):
    return 20 * np.log10(np.abs(p) / 20e-6)


def band_stats(f, err_db):
    """Error RMS, sesgo (media) y forma (desviación estándar, sin el sesgo) por banda [dB]."""
    out = {}
    for lo, hi in BANDS:
        e = err_db[(f >= lo) & (f <= hi)]
        out[f"{lo}-{hi}"] = {"rms": round(float(np.sqrt(np.mean(e**2))), 2),
                             "bias": round(float(np.mean(e)), 2),
                             "std": round(float(np.std(e)), 2)}
    return out


def pressure_inside(sol, tube, air, w, x=MIC_INSIDE):
    """Presión a x metros dentro del tubo, antes de la boca: [p; U](x) = T(x)·[p; U](boca)."""
    t = tube(RADIUS, x).abcd(w, air).m
    return t[..., 0, 0] * sol.p_out + t[..., 0, 1] * sol.u_out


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
    meas_mic = spl(m.p_mouth)  # micrófono de 1/4" a 30 mm de la boca (variable p_mouth)
    air = AirProperties.from_temperature(T_CELSIUS)
    lair = legacy_air()
    res: dict = {"data": {
        "n": int(f.size), "f_Hz": [float(f[0]), float(f[-1])],
        "re_zs_negative": [float(x) for x in f[m.zs.real < 0]],
        "ka_max": round(float(w[-1] / air.c * RADIUS), 3),
        "f_ka_0.5": round(float(0.5 * air.c / (2 * np.pi * RADIUS)), 1),
        "plane_wave_cutoff_Hz": round(plane_wave_cutoff(RADIUS, air.c), 1)}}
    low = (f >= 20) & (f <= 100)
    i_min = int(np.argmin(meas_mic[low]))
    res["data"]["mouth_min_20_100Hz"] = {"f": float(f[low][i_min]), "spl": round(float(meas_mic[low][i_min]), 1)}

    models = {
        "legacy_sin_perdidas": (LosslessTube, UnflangedLowKa(end_correction=0.6, warn=False), lair),
        "legacy_viscoso": (LegacyViscousTube, UnflangedLowKa(end_correction=0.6, warn=False), lair),
        "sin_perdidas": (LosslessTube, UnflangedLowKa(), air),
        "zwikker_kosten": (ZwikkerKostenTube, UnflangedLowKa(), air),
    }
    sols = {k: solve(m, *v) for k, v in models.items()}
    tubes = {k: v[0] for k, v in models.items()}
    airs = {k: v[2] for k, v in models.items()}
    # Plano de la boca: lo que calculaba el script de 2020.
    res["mouth_plane"] = {k: band_stats(f, spl(s.p_out) - meas_mic) for k, (s, _) in sols.items()}
    # Posición documentada del micrófono: 30 mm dentro del tubo.
    mic = {k: pressure_inside(sols[k][0], tubes[k], airs[k], w) for k in ("sin_perdidas", "zwikker_kosten")}
    res["mic_inside"] = {k: band_stats(f, spl(p) - meas_mic) for k, p in mic.items()}
    zk = sols["zwikker_kosten"][0]
    res["mic_position_scan"] = {
        f"{x:.2f}": band_stats(f, spl(pressure_inside(zk, ZwikkerKostenTube, air, w, x)) - meas_mic)[TRUSTED]
        for x in MIC_POSITIONS}

    # Resonancias: dependen de la longitud, c, la corrección de extremo y Zs, no del nivel.
    fp_meas = peaks(f, meas_mic)
    res["peaks"] = {"measured": [float(x) for x in fp_meas]}
    for k, p in mic.items():
        pairs = match_peaks(fp_meas, peaks(f, spl(p)))
        d = np.array([b - a for a, b in pairs])
        r = np.array([(b - a) / a for a, b in pairs])
        res["peaks"][k] = {"matched": len(pairs), "mean_dHz": round(float(d.mean()), 1),
                           "max_abs_dHz": round(float(np.abs(d).max()), 1),
                           "mean_rel_pct": round(100 * float(r.mean()), 2),
                           "max_abs_rel_pct": round(100 * float(np.abs(r).max()), 2)}

    # Sensibilidad a la longitud (no medida con incertidumbre conocida).
    res["length_sensitivity"] = {
        f"{L:.3f}": band_stats(f, spl(pressure_inside(solve(m, ZwikkerKostenTube, UnflangedLowKa(), air, L)[0],
                                                      ZwikkerKostenTube, air, w)) - meas_mic)[TRUSTED]
        for L in LENGTHS}

    # Campo lejano: cámara anecoica, tubo sin pestaña → fuente simple en campo libre (Ω = 4π).
    # Se conserva Ω = 2π (script de 2020) solo para trazabilidad.
    meas_far = spl(m.p_far)
    res["far_field"] = {}
    for k in ("sin_perdidas", "zwikker_kosten"):
        for name, omega_solid in (("4pi", 4 * np.pi), ("2pi_legacy", 2 * np.pi)):
            res["far_field"][f"{k}/{name}"] = band_stats(
                f, spl(simple_source_pressure(sols[k][0].u_out, w, air, R_FAR, omega_solid)) - meas_far)
    # Coherencia entre los dos micrófonos: (lejos/interior) modelo − medido. No depende de Ps.
    far_zk = simple_source_pressure(zk.u_out, w, air, R_FAR)
    res["ratio_far_mic"] = band_stats(f, (spl(far_zk) - spl(mic["zwikker_kosten"])) - (meas_far - meas_mic))
    (OUT / "validacion_tubo_103.json").write_text(json.dumps(res, indent=2, ensure_ascii=False))
    plot(f, m, sols["legacy_sin_perdidas"][0], mic["zwikker_kosten"], far_zk,
         res["mic_inside"]["zwikker_kosten"][TRUSTED]["bias"])
    return res


def plot(f, m, legacy, mic_zk, far_zk, bias):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    blue, orange = "#257de0", "#f47230"
    lo, hi = (float(x) for x in TRUSTED.split("-"))
    fig, ax = plt.subplots(2, 1, figsize=(10, 8), sharex=True, constrained_layout=True)
    ax[0].plot(f, spl(m.p_mouth), color="0.2", lw=1.2, label="Medido (1/4\", 30 mm dentro del tubo)")
    ax[0].plot(f, spl(legacy.p_out), color=orange, lw=1, label="2020: plano de la boca, sin pérdidas")
    ax[0].plot(f, spl(mic_zk) - bias, color=blue, lw=1,
               label=f"Zwikker–Kosten a 30 mm, desplazado {-bias:+.1f} dB".replace(".", ",").replace("-", "−"))
    ax[0].set_ylabel("SPL [dB re 20 µPa]")
    ax[0].set_ylim(20, 110)
    ax[0].legend(loc="lower right", frameon=False)
    ax[0].set_title("Tubo de 1,03 m: micrófono interior")
    ax[1].plot(f, spl(m.p_far), color="0.2", lw=1.2, label="Medido (1/2\", 0,5 m, cámara anecoica)")
    ax[1].plot(f, spl(far_zk), color=blue, lw=1, label="Zwikker–Kosten + fuente simple (Ω = 4π), sin desplazar")
    ax[1].set_ylim(-10, 75)
    ax[1].set_ylabel("SPL [dB re 20 µPa]")
    ax[1].set_xlabel("Frecuencia [Hz]")
    ax[1].set_xlim(0, 3200)
    ax[1].legend(loc="lower right", frameon=False)
    ax[1].set_title("Campo lejano en el eje")
    for a in ax:
        a.axvspan(lo, hi, color="0.92", zorder=0)
        a.grid(alpha=0.3)
    ax[0].annotate("banda confiable de la fuente", (lo + 20, 24), color="0.4", fontsize=8)
    fig.savefig(OUT / "tubo_103.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, ensure_ascii=False))
