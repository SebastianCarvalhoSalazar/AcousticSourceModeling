"""Figuras de comparación con y sin caja, leídas de ``docs/resultados/caja_cerrada.json`` (no simula de nuevo).

- ``caja_cerrada_unidad_comparacion.png``: nivel con caja menos nivel en pantalla, y tensión para llegar a Xmax
  (escalado lineal de la excursión a 2,83 V).
- ``caja_cerrada_matriz_contraste.png`` y ``caja_cerrada_matriz_nivel_xmax.png``: matriz 8 × 8, al frente y hacia
  φ = 40°, valor absoluto y diferencia con la pantalla.
- ``caja_cerrada_acoplamiento_criterio.png``: efecto del acoplamiento (D1) y rizado frente a profundidad (§7).

Uso: python experiments/figuras_caja_cerrada_comparacion.py
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
INK, GRID, MUTED, SHADE = "#333333", "#e6e6e6", "#666666", "#f3f3f3"
SERIES = ("#257de0", "#f47230", "#00b894", "#f2a600")  # paleta validada, orden fijo (igual que figura_caja_cerrada.py)
NOTE = "Simulación (Beranek y Mellow 2012, ec. 7.12); no hay medición."
NOMBRES = ("caja_cerrada_unidad_comparacion.png", "caja_cerrada_matriz_contraste.png",
           "caja_cerrada_matriz_nivel_xmax.png", "caja_cerrada_acoplamiento_criterio.png")


def main(out_dir: Path = ROOT / "docs" / "resultados") -> list[Path]:
    OUT = Path(out_dir)
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": GRID, "xtick.color": INK, "ytick.color": INK,
                         "axes.labelcolor": INK, "axes.titlesize": 10, "axes.titlecolor": INK})
    r = json.loads((ROOT / "docs" / "resultados" / "caja_cerrada.json").read_text(encoding="utf-8"))

    def style(ax, xlim=(50, 4000)):
        ax.set_xscale("log"); ax.set_xlim(*xlim); ax.grid(True, which="both", color=GRID, lw=0.8)
        ax.set_xlabel("Frecuencia [Hz]")
        t = [x for x in (63, 125, 250, 500, 1000, 2000, 4000) if xlim[0] <= x <= xlim[1]]
        ax.set_xticks(t); ax.set_xticklabels([f"{x/1000:g} k" if x >= 1000 else str(x) for x in t])
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())

    def unit(prof, lado=0.089):
        return next(u for u in r["unidad"] if u["lado_m"] == lado and u["forro"] and abs(u["profundidad_m"] - prof) < 1e-9)

    # ---------- B: unidad, diferencia con la pantalla y tensión hasta Xmax ----------
    f = np.array(r["f_denso_hz"]); ref = r["referencia_pantalla"]["denso"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.3), constrained_layout=True)
    v_ref = 2.83 * 2.0 / np.array(ref["excursion_pico_mm"])
    a2.plot(f, v_ref, color=MUTED, lw=2, label="Pantalla infinita, 2 caras (banco publicado)")
    a1.axhline(0, color=MUTED, lw=2)
    for prof, c in zip((0.03, 0.05, 0.10, 0.20), SERIES):
        u = unit(prof)
        lab = f"Caja {prof*100:g} cm: f_C {u['fc_hz']:.0f} Hz, Q_TC {u['qtc']:.2f}".replace(".", ",")
        a1.plot(f, np.array(u["denso"]["spl_1m_db"]) - np.array(ref["spl_1m_db"]), color=c, lw=2, label=lab)
        a2.plot(f, 2.83 * 2.0 / np.array(u["denso"]["excursion_pico_mm"]), color=c, lw=2, label=lab)
    style(a1); style(a2, (50, 1000))
    a1.set_ylim(-12, 4); a1.set_ylabel("Nivel con caja − nivel en pantalla [dB]")
    a1.set_title("Cambio del nivel en el eje (2,83 V, 1 m)")
    a2.set_ylim(0, 20); a2.set_ylabel("Tensión para llegar a Xmax = 2,0 mm [V]")
    a2.set_title("Margen de excursión: más tensión = más margen")
    a2.legend(frameon=False, fontsize=8, loc="upper left")
    fig.suptitle("PC68-4 nominal: caja cerrada de 89 × 89 mm con forro frente a pantalla infinita. " + NOTE, color=INK)
    fig.savefig(OUT / NOMBRES[0], dpi=200); plt.close(fig)

    # ---------- matriz ----------
    filas = r["matriz"]["filas"]
    CASOS = [("pantalla (banco publicado, 2 caras)", "Pantalla, 2 caras (publicado)", MUTED)] + \
            [(f"caja {mm} mm con forro (1 cara)", f"Caja {mm//10} cm", c) for mm, c in zip((50, 100, 200), SERIES[1:])]
    DIRS = [("frente", "al frente (φ = 0°)"), ("phi_40", "hacia φ = 40°")]
    def serie(caso, d, key, q):
        s = sorted((x for x in filas if x["caso"] == caso and x["direccion"] == d), key=lambda x: x["f_hz"])
        return np.array([x["f_hz"] for x in s]), np.array([x[key][q] for x in s])

    def matrix_fig(key, q, ylab, dlab, title, name):
        fig, ax = plt.subplots(2, 2, figsize=(11, 7), constrained_layout=True, sharex=True)
        for i, (d, dname) in enumerate(DIRS):
            _, base = serie(CASOS[0][0], d, key, q)
            for caso, lab, c in CASOS:
                fx, y = serie(caso, d, key, q)
                ax[i, 0].plot(fx, y, color=c, lw=2, marker="o", ms=4, label=lab)
                ax[i, 1].plot(fx, y - base, color=c, lw=2, marker="o", ms=4, label=lab)
            for a in ax[i]:
                style(a, (110, 4500)); a.axvspan(110, 225, color=SHADE, zorder=0)
                if i == 0: a.set_xlabel("")
            ax[i, 0].set_ylabel(ylab); ax[i, 1].set_ylabel(dlab)
            ax[i, 0].set_title(f"{title} {dname}"); ax[i, 1].set_title(f"Diferencia con la pantalla, {dname}")
        for a in ax[:, 1]:
            a.text(0.98, 0.95, "banda sombreada: < 250 Hz", transform=a.transAxes, ha="right", va="top", fontsize=8, color=MUTED)
        ax[0, 0].legend(frameon=False, fontsize=8)
        fig.suptitle("Matriz 8 × 8, 120 arreglos sorteados (PM robusto). " + NOTE, color=INK)
        fig.savefig(OUT / name, dpi=200); plt.close(fig)

    matrix_fig("AC_dB", "p50", "Contraste acústico, mediana [dB]", "Δ contraste [dB]", "Contraste", NOMBRES[1])
    matrix_fig("nivel_max_antes_de_xmax_db_spl", "p5", "Nivel máx. antes de Xmax, p5 [dB SPL]", "Δ nivel [dB]",
               "Nivel en la zona brillante antes de Xmax", NOMBRES[2])

    # ---------- D1 y criterio ----------
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.3), constrained_layout=True)
    for caso, lab, c in CASOS:
        for d, ls, mk in (("frente", "-", "o"), ("phi_40", "--", "s")):
            s = sorted((x for x in filas if x["caso"] == caso and x["direccion"] == d), key=lambda x: x["f_hz"])
            a1.plot([x["f_hz"] for x in s], [abs(x["cambio_acoplamiento"]["delta_AC_p50_dB"]) for x in s],
                    color=c, ls=ls, marker=mk, ms=4, lw=1.8, label=f"{lab}, {'frente' if d == 'frente' else 'φ = 40°'}")
    a1.axhline(0.5, color=INK, ls=":", lw=1.2); a1.text(4200, 0.52, "umbral 0,5 dB (fijado antes de calcular)", ha="right", fontsize=8)
    style(a1, (110, 4500)); a1.set_ylabel("|Δ mediana del contraste| por acoplamiento [dB]")
    a1.set_title("D1: efecto del acoplamiento mutuo"); a1.legend(frameon=False, fontsize=7, ncol=2)
    for lado, c, ls, lab in ((0.089, INK, "-", "lado 89 mm (paredes de espesor nulo)"), (0.077, MUTED, "--", "lado 77 mm (paredes de 12 mm)")):
        us = sorted((u for u in r["unidad"] if u["lado_m"] == lado and u["forro"]), key=lambda u: u["profundidad_m"])
        a2.plot([u["profundidad_m"] * 100 for u in us], [u["rizado_db"] for u in us], color=c, ls=ls, lw=2, marker="o", ms=5, label=lab)
    a2.axhline(2.0, color=INK, ls=":", lw=1.2); a2.text(39, 2.08, "tope propuesto 2 dB (decisión del autor)", ha="right", fontsize=8)
    a2.set_xlabel("Profundidad interior de la caja [cm]"); a2.set_ylabel("Rizado de la respuesta [dB]")
    a2.set_xlim(0, 41); a2.set_ylim(0, 5.5); a2.grid(True, color=GRID, lw=0.8)
    a2.set_title("Criterio de diseño (§7): rizado frente a profundidad"); a2.legend(frameon=False, fontsize=8)
    fig.suptitle("Acoplamiento con y sin caja, y profundidad que pide el criterio. " + NOTE, color=INK)
    fig.savefig(OUT / NOMBRES[3], dpi=200); plt.close(fig)
    return [OUT / n for n in NOMBRES]


if __name__ == "__main__":
    for p in main():
        print(p)
