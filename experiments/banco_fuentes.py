"""Genera los bancos de fuentes PC68-4 para AcousticBeamforming (contrato .npz, versión 1).

Usa la misma ruta que cualquier usuario de la cadena de diseño:
``simulation.bank_builder.build_bank`` con ``experiments/configs/banco_pc68.json``.

Nominal: PC68-4 con bobina LR2 ajustada a la medición REW al aire libre (Bl fijo en 2,579 T·m,
masa añadida). Escenarios de variabilidad (bloqueo B2): σ_Bl ∈ {2, 5, 10, 30,6} %, con los σ de
la tesis para Re, Mms, Cms y Rms. Todos los σ son supuestos sin verificar (docs/auditoria.md §6).

Uso: python experiments/banco_fuentes.py [directorio_salida]
     (por defecto ../AcousticBeamforming/data/source_banks)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_source_modeling.simulation.bank_builder import build_bank  # noqa: E402

CONFIG = ROOT / "experiments" / "configs" / "banco_pc68.json"
SIGMA_BL = (0.02, 0.05, 0.10, 0.306)
SEED = 2026


def configs() -> dict[str, dict]:
    base = json.loads(CONFIG.read_text(encoding="utf-8"))
    out = {}
    for s in SIGMA_BL:
        tag = f"{int(round(s * 1000)):03d}"
        out[f"pc68_sigma_bl_{tag}.npz"] = {**base, "sigma_rel": {**base["sigma_rel"], "bl": s},
                                           "seed": SEED + int(round(s * 1000)),
                                           "notes": "generado por AcousticSourceModeling/experiments/banco_fuentes.py"}
    return out


def main(out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    for name, cfg in configs().items():
        bank, _ = build_bank(cfg, CONFIG.parent)
        bank.save(out / name)
        g = bank.gains
        print(f"{name}: σ_Bl={cfg['sigma_rel']['bl']:.3f}  |g| std en 1 kHz = {np.abs(g[..., 9]).std():.3f}, "
              f"fase std = {np.degrees(np.angle(g[..., 0])).std():.1f}° en 125 Hz")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / "AcousticBeamforming" / "data" / "source_banks")
