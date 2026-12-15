"""Figura de ``docs/resultados/caja_cerrada.json``: nivel en el eje a 1 m y excursión de pico del PC68-4 nominal a
2,83 V, en pantalla infinita (banco publicado) y en cajas de 89 × 89 mm con forro de distintas profundidades.

Uso: python experiments/figura_caja_cerrada.py
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
INK, GRID, MUTED = "#333333", "#e6e6e6", "#666666"
SERIES = ("#257de0", "#f47230", "#00b894", "#f2a600")  # paleta validada, orden fijo
PROFUNDIDADES = (0.03, 0.05, 0.10, 0.20)


def main(out: Path = ROOT / "docs" / "resultados" / "caja_cerrada.png") -> Path:
    r = json.loads((ROOT / "docs" / "resultados" / "caja_cerrada.json").read_text(encoding="utf-8"))
    f = r["f_denso_hz"]
    curvas = [("Pantalla infinita, 2 caras (banco publicado)", r["referencia_pantalla"], MUTED, "-")]
    for prof, color in zip(PROFUNDIDADES, SERIES):
        fila = next(u for u in r["unidad"] if u["lado_m"] == 0.089 and u["forro"] and abs(u["profundidad_m"] - prof) < 1e-9)
        curvas.append((f"Caja {prof * 100:g} cm ({fila['volumen_aire_l']:.2f} L): f_C {fila['fc_hz']:.0f} Hz, "
                       f"Q_TC {fila['qtc']:.2f}", fila, color, "-"))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
    for name, d, color, ls in curvas:
        a1.semilogx(f, d["denso"]["spl_1m_db"], color=color, ls=ls, lw=2, label=name)
        a2.semilogx(f, d["denso"]["excursion_pico_mm"], color=color, ls=ls, lw=2)
    a2.axhline(2.0, color=INK, ls="--", lw=1)
    a2.text(55, 2.05, "Xmax = 2,0 mm (ficha)", color=INK, fontsize=9, va="bottom")
    a1.set_ylabel("Nivel en el eje a 1 m [dB SPL]")
    a2.set_ylabel("Excursión de pico [mm]")
    a1.set_ylim(60, 92)
    a2.set_ylim(0, 2.5)
    for ax in (a1, a2):
        ax.set_xlabel("Frecuencia [Hz]")
        ax.set_xlim(50, 4000)
        ax.grid(True, which="both", color=GRID, lw=0.8)
        ax.tick_params(colors=INK)
        for s in ax.spines.values():
            s.set_color(GRID)
    a1.legend(fontsize=8, frameon=False, loc="lower right")
    fig.suptitle("PC68-4 nominal a 2,83 V, cara delantera en pantalla infinita: caja cerrada por unidad (89 × 89 mm, "
                 "forro 12,5 mm)\nfrente a radiar por las dos caras. Simulación con la ec. 7.12 de Beranek y Mellow "
                 "(2012); no hay medición",
                 fontsize=10, color=INK)
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


if __name__ == "__main__":
    print(main())
