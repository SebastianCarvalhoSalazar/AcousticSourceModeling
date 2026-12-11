"""Genera los bancos de fuentes PC68-4 para AcousticBeamforming (contrato .npz, versión 1).

Usa la misma ruta que cualquier usuario de la cadena de diseño:
``simulation.bank_builder.build_bank`` con ``experiments/configs/banco_pc68.json``.

Nominal: PC68-4 con bobina LR2 ajustada a la medición REW al aire libre (Bl fijo en 2,579 T·m,
masa añadida). Escenarios de variabilidad (bloqueo B2): σ_Bl ∈ {2, 5, 10, 30,6} %, con los σ de
la tesis para Re, Mms, Cms y Rms. Todos los σ son supuestos sin verificar (docs/auditoria.md §6).

Banco para filtros FIR (``pc68_sigma_bl_306_fft4096.npz``): el mismo escenario σ_Bl = 30,6 % y la
misma semilla, es decir, las mismas unidades que ``pc68_sigma_bl_306.npz``, en la rejilla de una FFT
de 4096 puntos a 48 kHz (Δf = 11,72 Hz) entre 20 Hz y 4000·√2 Hz = 5657 Hz: la banda de control de
125 Hz a 4 kHz en tercios de octava más un tercio de octava de transición a cada lado, y por
debajo hasta 20 Hz para evaluar la excursión fuera de banda. U se guarda en complex64 (7 cifras
significativas, muy por encima de la exactitud del modelo) para que el archivo pese ~7 MB y no ~14 MB.

Banco para la matriz 8 × 8 (``pc68_sigma_bl_306_n64.npz``): el mismo escenario σ_Bl = 30,6 %, la misma
semilla y los mismos tercios de octava, con 64 unidades por arreglo en vez de 16 (120 arreglos, 7680 unidades).
Lo usa el diseño de dirección variable de AcousticBeamforming (``experiments/matriz_direccion.py``). Con la misma
semilla, las unidades se sortean en el mismo orden: las 16 primeras del arreglo 0 son las 16 del arreglo 0 de
``pc68_sigma_bl_306.npz`` (salvo los rechazos, que se cuentan sobre todo el sorteo).

Uso: python experiments/banco_fuentes.py [directorio_salida] [--solo-matriz]
     (por defecto ../AcousticBeamforming/data/source_banks; --solo-matriz escribe solo el banco de 64 unidades)
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_source_modeling.simulation.bank_builder import build_bank  # noqa: E402

CONFIG = ROOT / "experiments" / "configs" / "banco_pc68.json"
SIGMA_BL = (0.02, 0.05, 0.10, 0.306)
SEED = 2026
FIR_FS, FIR_NFFT, FIR_F_MIN, FIR_F_MAX = 48000.0, 4096, 20.0, 4000.0 * 2**0.5


def configs() -> dict[str, dict]:
    base = json.loads(CONFIG.read_text(encoding="utf-8"))
    out = {}
    for s in SIGMA_BL:
        tag = f"{int(round(s * 1000)):03d}"
        out[f"pc68_sigma_bl_{tag}.npz"] = {**base, "sigma_rel": {**base["sigma_rel"], "bl": s},
                                           "seed": SEED + int(round(s * 1000)),
                                           "notes": "generado por AcousticSourceModeling/experiments/banco_fuentes.py"}
    return out


def fir_frequencies() -> list[float]:
    """Bins k·fs/N de la FFT con F_MIN ≤ f ≤ F_MAX."""
    df = FIR_FS / FIR_NFFT
    k = np.arange(int(np.ceil(FIR_F_MIN / df)), int(np.floor(FIR_F_MAX / df)) + 1)
    return (k * df).tolist()


def fir_config() -> dict:
    cfg = configs()["pc68_sigma_bl_306.npz"]
    return {**cfg, "frequencies_hz": fir_frequencies(),
            "notes": cfg["notes"] + f"; rejilla FFT {FIR_FS:g} Hz / {FIR_NFFT} puntos para filtros FIR; U en complex64"}


MATRIZ_N = 64


def matriz_config() -> dict:
    cfg = configs()["pc68_sigma_bl_306.npz"]
    return {**cfg, "n_sources": MATRIZ_N,
            "notes": cfg["notes"] + f"; {MATRIZ_N} unidades por arreglo para la matriz 8 × 8"}


def main(out: Path, solo_matriz: bool = False) -> None:
    out.mkdir(parents=True, exist_ok=True)
    bank, _ = build_bank(matriz_config(), CONFIG.parent)
    bank.save(out / "pc68_sigma_bl_306_n64.npz")
    print(f"pc68_sigma_bl_306_n64.npz: {bank.u.shape[0]} arreglos × {bank.u.shape[1]} unidades, "
          f"{bank.f.size} frecuencias")
    if solo_matriz:
        return
    for name, cfg in configs().items():
        bank, _ = build_bank(cfg, CONFIG.parent)
        bank.save(out / name)
        g = bank.gains
        print(f"{name}: σ_Bl={cfg['sigma_rel']['bl']:.3f}  |g| std en 1 kHz = {np.abs(g[..., 9]).std():.3f}, "
              f"fase std = {np.degrees(np.angle(g[..., 0])).std():.1f}° en 125 Hz")
    bank, _ = build_bank(fir_config(), CONFIG.parent)
    bank = replace(bank, u=bank.u.astype(np.complex64))
    bank.save(out / "pc68_sigma_bl_306_fft4096.npz")
    print(f"pc68_sigma_bl_306_fft4096.npz: {bank.f.size} frecuencias, {bank.f[0]:.2f}–{bank.f[-1]:.2f} Hz")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    main(Path(args[0]) if args else ROOT.parent / "AcousticBeamforming" / "data" / "source_banks",
         solo_matriz="--solo-matriz" in sys.argv)
