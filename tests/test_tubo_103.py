"""Tubo de 1,03 m: fuente de Thévenin, fuente simple y trazabilidad con el script de 2020.

tests/golden/legacy_tubo_103.csv se generó en Octave 8.4 con
legacy/validacion_ver10_2020/Lossles_And_Lossly_Transmission_Line.m sin modificar
(tests/golden/generar_golden.m).
"""

import importlib.util
from pathlib import Path

import numpy as np
import pytest

from acoustic_source_modeling.data.loaders import tube_103
from acoustic_source_modeling.models.thevenin import AcousticTheveninSource
from acoustic_source_modeling.models.twoport import identity
from acoustic_source_modeling.models.waveguide import LegacyViscousTube, LosslessTube
from acoustic_source_modeling.physics.air import AirProperties
from acoustic_source_modeling.physics.radiation import UnflangedLowKa, simple_source_pressure

ROOT = Path(__file__).resolve().parents[1]
GOLDEN = ROOT / "tests" / "golden" / "legacy_tubo_103.csv"


def _experiment():
    spec = importlib.util.spec_from_file_location("validacion_tubo_103", ROOT / "experiments" / "validacion_tubo_103.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.measurement
@pytest.mark.parametrize("tube,col_mouth,col_far", [(LosslessTube, 1, 3), (LegacyViscousTube, 2, 4)])
def test_legacy_reproduces_octave(tube, col_mouth, col_far):
    g = np.loadtxt(GOLDEN, delimiter=",", comments="#")
    exp = _experiment()
    m = tube_103()
    idx = (g[:, 0] - 1).astype(int)
    sol, _ = exp.solve(m, tube, UnflangedLowKa(end_correction=0.6, warn=False), exp.legacy_air())
    w = 2 * np.pi * m.f
    far = simple_source_pressure(sol.u_out, w, exp.legacy_air(), 0.5, 2 * np.pi)
    assert np.max(np.abs(exp.spl(sol.p_out)[idx] - g[:, col_mouth])) < 1e-9
    assert np.max(np.abs(exp.spl(far)[idx] - g[:, col_far])) < 1e-9


@pytest.mark.measurement
def test_loader_shapes():
    m = tube_103()
    assert m.f.shape == m.ps.shape == m.zs.shape == m.p_mouth.shape == m.p_far.shape == (3200,)
    assert m.f[0] == 1 and m.f[-1] == 3200
    assert np.all(m.p_mouth > 0) and np.all(m.p_far > 0)


def test_thevenin_limits():
    rng = np.random.default_rng(0)
    ps = rng.normal(size=5) + 1j * rng.normal(size=5)
    zl = rng.uniform(1, 2, 5) + 1j * rng.normal(size=5)
    zs = rng.uniform(1, 2, 5) + 1j * rng.normal(size=5)
    # Red trivial: divisor de tensión
    d = AcousticTheveninSource(ps, zs).drive(identity((5,)), zl)
    np.testing.assert_allclose(d.p_out, ps * zl / (zl + zs), rtol=1e-14)
    np.testing.assert_allclose(d.u_out, ps / (zl + zs), rtol=1e-14)
    # Fuente ideal de presión: p_in = Ps para cualquier red
    air = AirProperties.from_temperature(20.0)
    w = 2 * np.pi * np.array([100.0, 700.0, 1500.0])
    t = LosslessTube(0.0125, 1.03).abcd(w, air)
    zr = UnflangedLowKa().acoustic_impedance(w, air, 0.0125)
    d = AcousticTheveninSource(np.ones(3, complex), np.zeros(3, complex)).drive(t, zr)
    np.testing.assert_allclose(d.p_in, 1.0, rtol=1e-14)
    # Conservación de la potencia en un tubo sin pérdidas: Re{p U*} igual en los dos extremos
    np.testing.assert_allclose((d.p_in * d.u_in.conj()).real, (d.p_out * d.u_out.conj()).real, rtol=1e-9)


def test_simple_source_pressure():
    air = AirProperties.from_temperature(20.0)
    w, q, r, a = 2 * np.pi * 500.0, 1e-4, 0.5, 0.0125
    p4 = simple_source_pressure(q, w, air, r)
    assert np.isclose(abs(p4), w * air.rho * q / (4 * np.pi * r), rtol=1e-14)
    # Ω = 2π es el doble y coincide con la fórmula de pistón en pantalla del script de 2020
    p2 = simple_source_pressure(q, w, air, r, 2 * np.pi)
    k, u0 = w / air.c, q / (np.pi * a**2)
    legacy = 0.5j * air.z0 * u0 * (a / r) * (k * a) * np.exp(-1j * k * r)
    assert np.isclose(p2, legacy, rtol=1e-14) and np.isclose(p2, 2 * p4, rtol=1e-14)


def test_pressure_inside_tube():
    exp = _experiment()
    air = AirProperties.from_temperature(21.0)
    w = 2 * np.pi * np.array([300.0, 1200.0, 2500.0])
    zr = UnflangedLowKa(warn=False).acoustic_impedance(w, air, exp.RADIUS)
    rng = np.random.default_rng(1)
    src = AcousticTheveninSource(rng.normal(size=3) + 1j, 1e6 * (1 + 1j * rng.normal(size=3)))
    full = src.drive(LosslessTube(exp.RADIUS, exp.LENGTH).abcd(w, air), zr)
    # x = 0: plano de la boca
    np.testing.assert_allclose(exp.pressure_inside(full, LosslessTube, air, w, 0.0), full.p_out, rtol=1e-14)
    # x = 0,03 m: igual a la salida de un tubo 0,03 m más corto cargado con el tramo final
    x = 0.03
    tail = LosslessTube(exp.RADIUS, x).abcd(w, air)
    head = src.drive(LosslessTube(exp.RADIUS, exp.LENGTH - x).abcd(w, air), tail.input_impedance(zr))
    np.testing.assert_allclose(exp.pressure_inside(full, LosslessTube, air, w, x), head.p_out, rtol=1e-10)
