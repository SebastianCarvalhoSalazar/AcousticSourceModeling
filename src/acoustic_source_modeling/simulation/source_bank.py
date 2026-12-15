"""Banco de fuentes para AcousticBeamforming: contrato de intercambio entre repositorios.

Para cada arreglo simulado y cada fuente se calcula la velocidad volumétrica U (m³/s, fasor RMS,
e^{jωt}) que entrega el altavoz con la tensión ``vg``, con parámetros TS sorteados por
Monte Carlo alrededor del nominal. AcousticBeamforming usa la ganancia compleja
g = U / U_nominal: un filtro diseñado para fuentes nominales produce, con la fuente real,
la velocidad volumétrica g·q.

Formato ``.npz`` (versión 1):

* ``f`` [n_f] Hz
* ``U`` [n_arrays, n_sources, n_f] complejo, m³/s RMS
* ``U_nominal`` [n_f] complejo, m³/s RMS
* ``radius`` escalar, m (radio equivalente del pistón, sqrt(Sd/π))
* ``vg`` escalar, V RMS
* ``metadata`` cadena JSON: modelo, parámetros nominales, σ, semilla, supuestos.

Supuestos (documentados también en ``metadata``):

* cada altavoz en pantalla infinita, cargado solo por su propia impedancia de radiación (se
  desprecia el acoplamiento mutuo entre altavoces del arreglo);
* pistón rígido: sin modos del diafragma;
* los parámetros de la bobina (LR2) no varían entre unidades (no hay datos de su dispersión).
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Mapping

import numpy as np
from numpy.typing import NDArray

from ..models.source import LoudspeakerSystem
from ..models.transducer import TSParameters, VoiceCoilModel
from ..physics.air import AirProperties
from ..physics.radiation import RadiationModel
from .montecarlo import sample_ts

FORMAT_VERSION = 1


@dataclass(frozen=True)
class SourceBank:
    f: NDArray[np.float64]
    u: NDArray[np.complex128]  # [n_arrays, n_sources, n_f]
    u_nominal: NDArray[np.complex128]
    radius: float
    vg: float
    metadata: dict

    @property
    def gains(self) -> NDArray[np.complex128]:
        return self.u / self.u_nominal

    def save(self, path: str | Path) -> None:
        np.savez_compressed(path, f=self.f, U=self.u, U_nominal=self.u_nominal,
                            radius=self.radius, vg=self.vg,
                            metadata=json.dumps(self.metadata, ensure_ascii=False))

    @classmethod
    def load(cls, path: str | Path) -> "SourceBank":
        d = np.load(path, allow_pickle=False)
        meta = json.loads(str(d["metadata"]))
        if meta.get("format_version") != FORMAT_VERSION:
            raise ValueError("versión de formato no soportada")
        return cls(d["f"], d["U"], d["U_nominal"], float(d["radius"]), float(d["vg"]), meta)


def generate_source_bank(nominal: TSParameters, coil: VoiceCoilModel, air: AirProperties,
                         f: NDArray[np.float64], n_arrays: int, n_sources: int,
                         sigma_rel: Mapping[str, float], seed: int, vg: float = 2.83,
                         notes: str = "", rear: RadiationModel | None = None) -> SourceBank:
    """``rear``: carga de la cara trasera. ``None`` (por defecto) es la de siempre, el pistón en pantalla
    infinita (las dos caras radian); con una :class:`~acoustic_source_modeling.physics.enclosure.ClosedBox`
    la cara trasera da a una caja cerrada y solo radia la delantera."""
    rng = np.random.default_rng(seed)
    system = {} if rear is None else {"rear": rear}
    f = np.asarray(f, dtype=float)
    sample = sample_ts(nominal, sigma_rel, n_arrays * n_sources, rng)
    u = np.empty((n_arrays * n_sources, f.size), dtype=complex)
    for i, ts in enumerate(sample.params):
        u[i] = LoudspeakerSystem(ts, coil, air, **system).solve(f, vg=vg).u_mouth
    u_nom = LoudspeakerSystem(nominal, coil, air, **system).solve(f, vg=vg).u_mouth
    meta = {
        "format_version": FORMAT_VERSION,
        "generator": "acoustic_source_modeling.simulation.source_bank.generate_source_bank",
        "model": ("LoudspeakerSystem: pantalla infinita, radiación de pistón exacta en ambas caras" if rear is None
                  else "LoudspeakerSystem: cara delantera en pantalla infinita (radiación de pistón exacta), "
                       f"cara trasera cargada por {type(rear).__name__}"),
        **({} if rear is None else {"rear": {type(rear).__name__: asdict(rear)}}),
        "convention": "e^{jwt}, fasores RMS, U en m^3/s",
        "nominal": {k: (float(v) if not isinstance(v, str) else v) for k, v in asdict(nominal).items()},
        "coil": {type(coil).__name__: {k: float(v) for k, v in asdict(coil).items()}},
        "air": {k: float(v) for k, v in asdict(air).items()},
        "sigma_rel": dict(sigma_rel), "seed": seed, "rejected_fraction": sample.rejected_fraction,
        "assumptions": ["sin acoplamiento mutuo entre altavoces", "pistón rígido",
                        "bobina LR2 sin variación entre unidades"],
        "notes": notes,
    }
    return SourceBank(f, u.reshape(n_arrays, n_sources, f.size), u_nom, nominal.radius, vg, meta)
