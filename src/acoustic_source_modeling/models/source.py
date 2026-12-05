"""Sistema completo: altavoz → (tubo opcional) → terminación radiante.

Variables de salida (fasores RMS, e^{jωt}):

* ``ze``: impedancia eléctrica de entrada.
* ``u_diaphragm``: velocidad del diafragma; ``excursion_peak`` = √2·|u|/ω.
* ``p_mouth``, ``u_mouth``: presión y velocidad volumétrica en la boca (= diafragma si no hay tubo).
* ``p_axis``: presión en el eje a distancia r de una boca en pantalla infinita, campo lejano
  p = jωρ0 U e^{−jkr} / (2πr) (Beranek & Mellow, ec. 13.101 en el eje). Solo es correcta
  para r en campo lejano (r ≫ a y r ≫ ka²) y con terminación en pantalla.
* ``acoustic_power``: Re{p U*} en la boca (el código de 2020 omitía el conjugado).

Masa de aire: el Mms de Thiele–Small incluye la masa de radiación de las dos caras,
2·M_M1 = 16ρa³/3 en pantalla (Beranek & Mellow, ec. 6.5). Se resta M_M1 por cada cara cuya
carga se modela explícitamente (``front`` siempre; ``rear`` si no es ``None``). El código de
2020 restaba las dos caras pero solo modelaba la delantera (``legacy_system``).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ..physics.air import AirProperties
from ..physics.radiation import BaffledPiston, RadiationModel, UnflangedLowKa
from .transducer import IdealInductor, TSParameters, VoiceCoilModel, electrodynamic_abcd
from .twoport import identity
from .waveguide import LegacyViscousTube, Waveguide


@dataclass(frozen=True)
class Response:
    f: NDArray[np.float64]
    ze: NDArray[np.complex128]
    current: NDArray[np.complex128]
    u_diaphragm: NDArray[np.complex128]
    p_mouth: NDArray[np.complex128]
    u_mouth: NDArray[np.complex128]
    p_axis: NDArray[np.complex128]
    r: float

    @property
    def omega(self) -> NDArray[np.float64]:
        return 2 * np.pi * self.f

    @property
    def excursion_peak(self) -> NDArray[np.float64]:
        return np.sqrt(2) * np.abs(self.u_diaphragm) / self.omega

    @property
    def acoustic_power(self) -> NDArray[np.float64]:
        return np.real(self.p_mouth * np.conj(self.u_mouth))

    def spl_axis(self, pref: float = 20e-6) -> NDArray[np.float64]:
        return 20 * np.log10(np.abs(self.p_axis) / pref)


@dataclass(frozen=True)
class LoudspeakerSystem:
    ts: TSParameters
    coil: VoiceCoilModel
    air: AirProperties
    termination: RadiationModel = field(default_factory=BaffledPiston)
    waveguide: Waveguide | None = None
    rear: RadiationModel | None = field(default_factory=BaffledPiston)
    air_mass_faces_subtracted: float | None = None  # None: automático (1 o 2 caras)

    def air_mass_one_face(self) -> float:
        return 8 * self.air.rho * self.ts.radius**3 / 3

    def solve(self, f: ArrayLike, vg: float = 2.83, r: float = 1.0) -> Response:
        f = np.asarray(f, dtype=float)
        w = 2 * np.pi * f
        a = self.ts.radius
        faces = self.air_mass_faces_subtracted
        if faces is None:
            faces = 1 + (self.rear is not None)
        m = self.ts.mms - faces * self.air_mass_one_face()
        z_rear = None
        if self.rear is not None:
            z_rear = self.ts.sd**2 * self.rear.acoustic_impedance(w, self.air, a)
        chain = electrodynamic_abcd(self.ts, self.coil, w, moving_mass=m, extra_mechanical=z_rear)
        mouth_radius = a if self.waveguide is None else self.waveguide.radius
        z_term = self.termination.acoustic_impedance(w, self.air, mouth_radius)
        guide = identity(w.shape) if self.waveguide is None else self.waveguide.abcd(w, self.air)
        z_d = guide.input_impedance(z_term)
        v = np.full(w.shape, vg, dtype=complex)
        ze = chain.input_impedance(z_d)
        p_d = chain.output_effort(v, z_d)
        u_d = p_d / z_d
        p_m = guide.output_effort(p_d, z_term)
        u_m = p_m / z_term
        k = w / self.air.c
        p_axis = 1j * w * self.air.rho * u_m * np.exp(-1j * k * r) / (2 * np.pi * r)
        return Response(f=f, ze=ze, current=v / ze, u_diaphragm=u_d / self.ts.sd, p_mouth=p_m,
                        u_mouth=u_m, p_axis=p_axis, r=r)



# --- Modo legacy -------------------------------------------------------------------------

LEGACY_TUBE_RADIUS = 0.022  # m, SrcModeling.m


def legacy_system(ts: TSParameters, air: AirProperties, length: float,
                  tube_radius: float = LEGACY_TUBE_RADIUS) -> LoudspeakerSystem:
    """Reproduce ``SrcModeling.m`` (2020): inductor ideal, Mmd = Mms − 16ρa³/3, tubo con
    pérdida viscosa, terminación sin pestaña con δ = 0.61 y sin carga trasera.

    Con ``length = 0`` el tubo es transparente, pero la terminación sigue usando el radio
    del tubo (0.022 m), como en el original.
    """
    return LoudspeakerSystem(ts=ts, coil=IdealInductor(ts.le), air=air,
                             termination=UnflangedLowKa.legacy(),
                             waveguide=LegacyViscousTube(tube_radius, length), rear=None,
                             air_mass_faces_subtracted=2)
