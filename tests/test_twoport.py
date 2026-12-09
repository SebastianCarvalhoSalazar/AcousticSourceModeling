import numpy as np

from acoustic_source_modeling.models.twoport import (gyrator, identity, series, transformer,
                                                      transmission_line)

W = np.linspace(100, 1e4, 7)


def test_determinants():
    # elementos recíprocos: det = 1; girador: det = −1
    assert np.allclose(np.linalg.det(series(3 + 2j * W).m), 1)
    assert np.allclose(np.linalg.det(transformer(0.01, W.shape).m), 1)
    assert np.allclose(np.linalg.det(transmission_line(W / 343 - 0.01j, 50 + 1j, 0.3).m), 1)
    assert np.allclose(np.linalg.det(gyrator(2.0, W.shape).m), -1)


def test_matched_line_and_identity():
    zc = 412.0 / 0.01
    line = transmission_line(W / 343, zc, 1.7)
    assert np.allclose(line.input_impedance(zc), zc)
    assert np.allclose(identity(W.shape).input_impedance(5 + 1j), 5 + 1j)


def test_gyrator_reflects_impedance():
    bl, zm = 2.0, 1 + 3j
    assert np.isclose((gyrator(bl) @ series(zm)).input_impedance(0), bl**2 / zm)


def test_transformer_scales_impedance():
    s, za = 0.002, 1e5 + 2e5j
    assert np.isclose(transformer(s).input_impedance(za), s**2 * za)


def test_quarter_wave_closed_tube_is_short():
    # tubo cerrado (carga infinita) de λ/4: impedancia de entrada nula
    c, length = 343.0, 0.25
    w = np.array([2 * np.pi * c / (4 * length)])
    line = transmission_line(w / c, 1e5, length)
    assert abs(line.input_impedance(1e30)[0]) < 1e-6 * 1e5
