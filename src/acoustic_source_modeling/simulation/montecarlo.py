"""Variabilidad de parámetros Thiele–Small por Monte Carlo.

Cada parámetro se multiplica por (1 + σ_rel·ε), con ε ~ N(0, 1) independiente, como en
``legacy/main_final_2020/TSD.m``. Diferencias con el código de 2020:

* el generador lleva semilla (``numpy.random.Generator``): las corridas son reproducibles;
* los σ son configurables y no tienen valores por defecto: deben venir de una fuente citada
  (:data:`LEGACY_SIGMA_REL` guarda los de la tesis, Fig. 31, cuyo valor para Bl no se pudo verificar,
  VALIDACION.md §3.6; la tabla es internamente incoherente, docs/plan_datos_externos.md, V3);
* las muestras no positivas se rechazan y se vuelven a sortear (truncamiento), y se informa
  la fracción rechazada. Con σ_Bl = 30,6 % la probabilidad de Bl ≤ 0 es Φ(−1/0,306) ≈ 5·10⁻⁴.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping

import numpy as np

from ..models.transducer import TSParameters

# Atribuidos por la presentación de la tesis a S. Laurin y K. Reichard, "Determining Manufacture
# Variation in Loudspeakers Through Measurement of Thiele/Small Parameters", AES Conv. 125,
# paper 7590 (2008), https://www.aes.org/e-lib/browse.cfm?elib=14741.
# NO verificados contra el paper (texto de pago). Usar solo para reproducir la tesis.
LEGACY_SIGMA_REL: Mapping[str, float] = {
    "bl": 0.306, "re": 0.0073, "mms": 0.0512, "cms": 0.0757, "rms": 0.0747,
}


@dataclass(frozen=True)
class Sample:
    params: list[TSParameters]
    rejected_fraction: float


def sample_ts(nominal: TSParameters, sigma_rel: Mapping[str, float], n: int,
              rng: np.random.Generator) -> Sample:
    for k, s in sigma_rel.items():
        if not hasattr(nominal, k):
            raise KeyError(f"parámetro desconocido: {k}")
        if s < 0:
            raise ValueError("σ negativo")
    out: list[TSParameters] = []
    draws = 0
    while len(out) < n:
        draws += 1
        factors = {k: 1 + s * rng.standard_normal() for k, s in sigma_rel.items()}
        if all(v > 0 for v in factors.values()):
            out.append(nominal.scaled(**factors))
    return Sample(out, rejected_fraction=1 - n / draws)
