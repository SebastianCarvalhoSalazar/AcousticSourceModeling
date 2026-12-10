"""Figuras de las verificaciones V2 (impedancias de Dayton) y V3 (tabla de σ de la tesis).

- V2: |Z| publicado por Dayton Audio frente a los modelos TS + inductor ideal y TS + LR2
  ajustados, y su error relativo. Las curvas necesitan la medición, que no está en el JSON: se
  repite el ajuste de experiments/ajuste_impedancias.py y se exige que dé el mismo error RMS que
  docs/resultados/ajuste_impedancias.json (si no, la figura no se escribe). Como ese script,
  descarga los paquetes de PC83-4 y PS95-8 a data/external/descargas/ si no están.
- V3: solo dibuja docs/resultados/tabla_sigma_tesis.json.

Escribe docs/resultados/v2_impedancias.png y docs/resultados/v3_tabla_sigma.png.

Uso: python experiments/figuras_v2_v3.py
"""

from __future__ import annotations

import importlib.util
import json
import sys
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_source_modeling.validation.fitting import (  # noqa: E402
    fit_free_air,
    free_air_impedance,
)

OUT = ROOT / "docs" / "resultados"
INK, GRID, MUTED = "#333333", "#e6e6e6", "#666666"
S1, S2, S3, S4 = "#257de0", "#f47230", "#00b894", "#f2a600"  # paleta validada, orden fijo


def _es(x: float, fmt: str = ".2f") -> str:
    return format(x, fmt).replace(".", ",").replace("-", "−")


def _style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                         "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "legend.frameon": False})
    return plt


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "experiments" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _freq_axis(ax, lo: float, hi: float) -> None:
    ax.set_xscale("log")
    ax.set_xlim(lo, hi)
    ticks = [t for t in (10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000) if lo <= t <= hi]
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t / 1000:g}k" if t >= 1000 else f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.set_xlabel("Frecuencia [Hz]")


def fig_v2(out: Path, download: bool = True) -> None:
    """|Z| medido y ajustado (inductor ideal y LR2) para los tres altavoces de V2."""
    v2 = _load("ajuste_impedancias")
    plt = _style()
    res = json.loads((OUT / "ajuste_impedancias.json").read_text(encoding="utf-8"))["drivers"]
    lo, hi = v2.FIT_BAND
    thr = 100 * v2.THRESHOLD
    fig, axes = plt.subplots(2, len(v2.DATS), figsize=(12, 6.2), sharex=True,
                             gridspec_kw={"height_ratios": [2.2, 1]})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for j, d in enumerate(v2.DATS):
            meas, _ = v2.measurement(d, download)
            ts0 = v2.dats_ts(v2.DATS[d])
            full = meas.band(*v2.FIT_BAND)
            w = 2 * np.pi * meas.f
            m = (meas.f >= lo) & (meas.f <= hi)
            ax, axe = axes[0, j], axes[1, j]
            ax.plot(meas.f[m], np.abs(meas.z[m]), color=INK, lw=2.6, alpha=0.35, label="Medido (Dayton, DATS)")
            for coil, color, label in (("ideal", S2, "Inductor ideal ajustado"), ("lr2", S1, "LR2 ajustado")):
                fit = fit_free_air(full.f, full.z, ts0, coil)
                z = free_air_impedance(fit.ts, fit.coil, w)
                got = v2.rel_errors(meas.f, z, meas.z, v2.FIT_BAND)["rms_pct"]
                ref = res[d][coil]["fit_band"]["rms_pct"]
                if got != ref:
                    raise ValueError(f"{d}, {coil}: el ajuste da {got} % y el JSON publicado {ref} %; "
                                     "regenera docs/resultados/ajuste_impedancias.json")
                ax.plot(meas.f[m], np.abs(z[m]), color=color, lw=1.4, label=label)
                axe.plot(meas.f[m], 100 * (np.abs(z[m]) - np.abs(meas.z[m])) / np.abs(meas.z[m]), color=color, lw=1.2)
            ax.set_title(f"{v2.DATS[d]['modelo']}   error RMS de |Z|: LR2 {_es(res[d]['lr2']['fit_band']['rms_pct'])} %, "
                         f"ideal {_es(res[d]['ideal']['fit_band']['rms_pct'])} %", fontsize=9, color=INK, loc="left")
            ax.set_ylabel("|Z| [Ω]" if j == 0 else "")
            axe.axhspan(-thr, thr, color=GRID, alpha=0.6, lw=0)
            axe.axhline(0, color=MUTED, lw=0.6)
            axe.set_ylim(-5 * thr, 5 * thr)
            axe.set_ylabel("Error relativo [%]" if j == 0 else "")
            _freq_axis(axe, lo, hi)
    axes[0, 0].legend(loc="upper right", fontsize=8)
    fig.suptitle("V2 · Ajuste del modelo TS + bobina a las impedancias publicadas por Dayton Audio (Bl fijo en el valor DATS)",
                 x=0.01, ha="left", fontsize=11, color=INK)
    fig.text(0.01, 0.005, f"Banda gris inferior: ±{_es(thr, 'g')} % (criterio fijado antes de ejecutar V2). Ajuste en "
             f"{_es(lo, 'g')} Hz–{_es(hi / 1000, 'g')} kHz. Fuente: docs/resultados/ajuste_impedancias.json.",
             fontsize=7.5, color=MUTED)
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    fig.savefig(out, dpi=200)
    plt.close(fig)


def fig_v3(out: Path) -> None:
    """σ publicados frente a los que implican las relaciones TS, y desviación de los promedios."""
    plt = _style()
    r = json.loads((OUT / "tabla_sigma_tesis.json").read_text(encoding="utf-8"))
    s, mn = r["sigmas"], r["means"]
    bl = _es(s["bl_published_pct"], "g")
    fig, axes = plt.subplots(1, 2, figsize=(12, 3.8), gridspec_kw={"width_ratios": [1.15, 1]})
    ax = axes[0]
    rows = [("σ de Qes", s["qes_published_pct"], s["qes_first_order_pct"], f"implicado por σ_Bl = {bl} %"),
            ("σ de |Zmax|", s["zmax_published_pct"], s["zmax_implied_by_sigma_bl_pct"], f"implicado por σ_Bl = {bl} %"),
            ("σ de Bl (desde |Zmax|)", s["bl_published_pct"], s["bl_implied_by_sigma_zmax_pct"], "implicado por σ de |Zmax|"),
            ("σ de Bl (desde Qes)", s["bl_published_pct"], s["bl_first_order_from_qes_pct"], "implicado por σ de Qes")]
    y = np.arange(len(rows))[::-1]
    h = 0.36
    ax.barh(y + h / 2, [x[1] for x in rows], h, color=MUTED, label="Publicado en la tabla")
    ax.barh(y - h / 2, [x[2] for x in rows], h, color=S1, label="Implicado por las relaciones TS")
    for yi, (_, pub, imp, note) in zip(y, rows):
        ax.text(pub + 1, yi + h / 2, f"{_es(pub, '.3g')} %", va="center", fontsize=8, color=INK)
        ax.text(imp + 1, yi - h / 2, f"{_es(imp, '.3g')} %  ({note})", va="center", fontsize=8, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels([x[0] for x in rows])
    ax.set_xlim(0, 105)
    ax.set_xlabel("Desviación estándar relativa [%]")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="lower right", fontsize=8)
    ax.set_title("Dispersiones: dos bloques incompatibles", loc="left", fontsize=10, color=INK)
    ax = axes[1]
    keys = [("fs", "fs"), ("k", "k = 1/Cms"), ("vas", "Vas"), ("rm", "Rm"), ("qts", "Qts(Qms, Qes)"),
            ("zmax", "|Zmax| = Re + Bl²/Rm"), ("bl_from_zmax", "Bl desde |Zmax|"),
            ("qes_from_bl", "Qes desde Bl"), ("qes_from_zmax", "Qes desde |Zmax|")]
    vals = [mn[k]["rel_dev_pct"] for k, _ in keys]
    yy = np.arange(len(keys))[::-1]
    ax.barh(yy, vals, 0.6, color=[S2 if abs(v) > 10 else (S4 if abs(v) > 1 else S3) for v in vals])
    for yi, v in zip(yy, vals):
        ax.text(v + (1.5 if v >= 0 else -1.5), yi, f"{_es(v, '+.2f')} %", va="center",
                ha="left" if v >= 0 else "right", fontsize=8, color=INK)
    ax.set_yticks(yy)
    ax.set_yticklabels([k[1] for k in keys])
    ax.axvline(0, color=MUTED, lw=0.6)
    ax.set_xlim(min(-105, min(vals) - 15), max(20, max(vals) + 15))
    ax.set_xlabel("Recalculado frente a publicado [%]")
    ax.grid(axis="y", visible=False)
    ax.set_title("Promedios: Qes no es coherente con Bl", loc="left", fontsize=10, color=INK)
    fig.suptitle("V3 · Coherencia interna de la tabla de σ de la tesis (Fig. 31, 20 unidades, Sd = 146 cm²)",
                 x=0.01, ha="left", fontsize=11, color=INK)
    fig.text(0.01, 0.01, "Normales independientes (la tabla no da correlaciones). Verde: < 1 %, amarillo: 1–10 %, "
             "naranja: > 10 %. Fuente: docs/resultados/tabla_sigma_tesis.json.", fontsize=7.5, color=MUTED)
    fig.tight_layout(rect=(0, 0.04, 1, 0.93))
    fig.savefig(out, dpi=200)
    plt.close(fig)


def main(out_dir: Path = OUT, download: bool = True) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = [out_dir / "v2_impedancias.png", out_dir / "v3_tabla_sigma.png"]
    fig_v2(paths[0], download)
    fig_v3(paths[1])
    return paths


if __name__ == "__main__":
    for p in main():
        print(p)
