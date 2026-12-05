import numpy as np
import pytest

from acoustic_source_modeling.models.source import LoudspeakerSystem
from acoustic_source_modeling.models.transducer import LR2, IdealInductor, TSParameters
from acoustic_source_modeling.models.waveguide import LosslessTube
from acoustic_source_modeling.physics.air import AirProperties
from acoustic_source_modeling.physics.radiation import BaffledPiston
from acoustic_source_modeling.validation.metrics import peak_frequency

# Datasheet Peerless TA6FD00-04 (Tymphany): Re 3.4 Ω, Le 0.02 mH, Bl 1.93 T m, Mms 1.43 g,
# Cms 907.7 µm/N, Sd 15.2 cm², fs 140 Hz ±15 %, sensibilidad 83.9 ±1 dB (2.83 V / 1 m).
# Rms no figura con ese nombre: se usa 0.4282 N s/m del código de 2020.
PEERLESS = TSParameters(re=3.4, bl=1.93, mms=1.43e-3, cms=907.7e-6, rms=0.4282, sd=15.2e-4,
                        le=0.02e-3, name="Peerless TA6FD00-04 datasheet")
AIR = AirProperties.from_temperature(20.0)


def test_ts_derived_quantities():
    assert np.isclose(PEERLESS.fs, 1 / (2 * np.pi * np.sqrt(1.43e-3 * 907.7e-6)))
    assert np.isclose(PEERLESS.qts, PEERLESS.qms * PEERLESS.qes / (PEERLESS.qms + PEERLESS.qes))
    with pytest.raises(ValueError):
        TSParameters(re=-1, bl=1, mms=1, cms=1, rms=1, sd=1)


def test_peerless_infinite_baffle_against_datasheet():
    f = np.arange(50.0, 2001.0, 0.5)
    r = LoudspeakerSystem(PEERLESS, IdealInductor(PEERLESS.le), AIR).solve(f, vg=2.83, r=1.0)
    fs_model = peak_frequency(f, r.ze, 80, 300)
    assert 140 * 0.85 <= fs_model <= 140 * 1.15
    spl_1k = r.spl_axis()[np.argmin(abs(f - 1000))]
    assert abs(spl_1k - 83.9) <= 1.0


def test_power_balance():
    """P_eléctrica = pérdidas en la bobina + pérdidas mecánicas + potencia radiada (ambas caras)."""
    f = np.geomspace(30, 3000, 50)
    w = 2 * np.pi * f
    coil = LR2(l1=5e-5, l2=1.2e-4, r2=5.0)
    sys = LoudspeakerSystem(PEERLESS, coil, AIR, termination=BaffledPiston(),
                            waveguide=LosslessTube(0.03, 0.2), rear=BaffledPiston())
    r = sys.solve(f, vg=2.83)
    p_el = np.real(2.83 * np.conj(r.current))
    p_coil = np.abs(r.current) ** 2 * np.real(coil.blocked_impedance(w, PEERLESS.re))
    p_mech = np.abs(r.u_diaphragm) ** 2 * PEERLESS.rms
    z_rear = BaffledPiston().acoustic_impedance(w, AIR, PEERLESS.radius)
    p_rear = np.abs(r.u_diaphragm * PEERLESS.sd) ** 2 * np.real(z_rear)
    assert np.allclose(p_el, p_coil + p_mech + p_rear + r.acoustic_power, rtol=1e-9)


def test_axis_pressure_far_field_formula():
    f = np.array([1000.0])
    r = LoudspeakerSystem(PEERLESS, IdealInductor(PEERLESS.le), AIR).solve(f, r=2.0)
    expected = AIR.rho * f * np.abs(r.u_mouth) / 2.0  # |jωρU/(2πr)|
    assert np.allclose(np.abs(r.p_axis), expected)


def test_ideal_inductor_is_lr2_with_zero_r2_branch():
    w = np.array([1e3, 1e4])
    assert np.allclose(LR2(1e-4, 1e-3, 1e-12).blocked_impedance(w, 3.0),
                       IdealInductor(1e-4).blocked_impedance(w, 3.0))
