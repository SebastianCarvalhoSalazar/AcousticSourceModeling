import numpy as np

from acoustic_source_modeling.models.source import LoudspeakerSystem
from acoustic_source_modeling.models.transducer import LR2, TSParameters
from acoustic_source_modeling.physics.air import AirProperties
from acoustic_source_modeling.simulation.source_bank import SourceBank, generate_source_bank

TS = TSParameters(re=4.88, bl=2.579, mms=2.23e-3, cms=0.855e-3, rms=0.546, sd=0.00212)
COIL = LR2(5.8e-5, 1.2e-4, 5.07)
AIR = AirProperties.from_temperature(20.0)
F = np.array([125.0, 1000.0, 4000.0])


def test_zero_sigma_gives_unit_gain_and_nominal_matches_solver():
    b = generate_source_bank(TS, COIL, AIR, F, 2, 3, {"bl": 0.0}, seed=0)
    assert b.u.shape == (2, 3, 3)
    assert np.allclose(b.gains, 1)
    assert np.allclose(b.u_nominal, LoudspeakerSystem(TS, COIL, AIR).solve(F).u_mouth)


def test_roundtrip_and_reproducibility(tmp_path):
    b1 = generate_source_bank(TS, COIL, AIR, F, 3, 4, {"bl": 0.05, "mms": 0.05}, seed=7)
    b2 = generate_source_bank(TS, COIL, AIR, F, 3, 4, {"bl": 0.05, "mms": 0.05}, seed=7)
    assert np.array_equal(b1.u, b2.u)
    b1.save(tmp_path / "bank.npz")
    b3 = SourceBank.load(tmp_path / "bank.npz")
    assert np.array_equal(b3.u, b1.u) and b3.metadata["seed"] == 7
    assert np.isclose(b3.radius, TS.radius)


def test_bl_variation_scales_mass_controlled_output():
    # por encima de fs y con Re dominante, U ∝ Bl/(Re·Sd·jωM): variación de Bl de ±5 %
    # produce una variación de |U| del mismo orden en 1 kHz
    b = generate_source_bank(TS, COIL, AIR, np.array([1000.0]), 50, 16, {"bl": 0.05}, seed=1)
    rel = np.abs(b.gains[..., 0]).std()
    assert 0.02 < rel < 0.08


def test_units_do_not_depend_on_frequency_grid():
    """Con la misma semilla, las unidades sorteadas no dependen de las frecuencias pedidas: un banco
    en la rejilla de una FFT (filtros FIR) contiene los mismos altavoces que el de tercios de octava."""
    sig = {"bl": 0.3, "re": 0.01, "mms": 0.05, "cms": 0.07, "rms": 0.07}
    a = generate_source_bank(TS, COIL, AIR, np.array([125.0, 1000.0]), 3, 4, sig, seed=7)
    b = generate_source_bank(TS, COIL, AIR, np.array([60.0, 125.0, 500.0, 1000.0]), 3, 4, sig, seed=7)
    assert np.array_equal(a.u[..., 0], b.u[..., 1]) and np.array_equal(a.u[..., 1], b.u[..., 3])
