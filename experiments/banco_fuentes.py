"""Genera los bancos de fuentes PC68-4 para AcousticBeamforming (contrato .npz, versión 1).

Nominal: PC68-4 con bobina LR2 ajustada a la medición REW al aire libre (Bl fijo en 2,579 T·m).
Escenarios de variabilidad (bloqueo B2): σ_Bl ∈ {2, 5, 10, 30,6} %, con los σ de la tesis para
Re, Mms, Cms y Rms. Todos los σ son supuestos sin verificar (ver docs/auditoria.md §6).

Uso: python experiments/banco_fuentes.py [directorio_salida]
     (por defecto ../AcousticBeamforming/data/source_banks)
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_source_modeling.data.loaders import pc68_free_air  # noqa: E402
from acoustic_source_modeling.models.transducer import TSParameters  # noqa: E402
from acoustic_source_modeling.physics.air import AirProperties  # noqa: E402
from acoustic_source_modeling.simulation.montecarlo import LEGACY_SIGMA_REL  # noqa: E402
from acoustic_source_modeling.simulation.source_bank import generate_source_bank  # noqa: E402
from acoustic_source_modeling.validation.fitting import fit_free_air  # noqa: E402

REW_5G = TSParameters(re=3.8, bl=2.579, mms=2.16e-3, cms=0.873e-3, rms=0.550, sd=0.00212,
                      le=0.304e-3, name="PC68-4 Matriz_Total.m (REW, masa añadida 5 g)")
# Tercios de octava nominales (IEC 61260) de 125 Hz a 4 kHz
F = np.array([125, 160, 200, 250, 315, 400, 500, 630, 800, 1000, 1250, 1600, 2000, 2500, 3150, 4000.0])
SIGMA_BL = (0.02, 0.05, 0.10, 0.306)
N_ARRAYS, N_SOURCES, SEED = 120, 16, 2026


def main(out: Path) -> None:
    warnings.simplefilter("ignore", RuntimeWarning)
    out.mkdir(parents=True, exist_ok=True)
    fa = pc68_free_air().band(10, 20000).decimate_log(400)
    fit = fit_free_air(fa.f, fa.z, REW_5G, "lr2")
    nominal = TSParameters(re=fit.ts.re, bl=fit.ts.bl, mms=fit.ts.mms, cms=fit.ts.cms, rms=fit.ts.rms,
                           sd=fit.ts.sd, name="PC68-4, LR2 ajustado a ZE_Aire_Libre_5gr.txt")
    air = AirProperties.from_temperature(20.0)
    for s in SIGMA_BL:
        sigma = {**LEGACY_SIGMA_REL, "bl": s}
        bank = generate_source_bank(nominal, fit.coil, air, F, N_ARRAYS, N_SOURCES, sigma,
                                    seed=SEED + int(round(s * 1000)), vg=2.83,
                                    notes="generado por AcousticSourceModeling/experiments/banco_fuentes.py")
        path = out / f"pc68_sigma_bl_{int(round(s * 1000)):03d}.npz"
        bank.save(path)
        g = bank.gains
        print(f"{path.name}: σ_Bl={s:.3f}  |g| std en 1 kHz = {np.abs(g[..., 9]).std():.3f}, "
              f"fase std = {np.degrees(np.angle(g[..., 0])).std():.1f}° en 125 Hz")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / "AcousticBeamforming" / "data" / "source_banks")
