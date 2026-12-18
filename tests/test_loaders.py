"""Lectores de archivos de medición: cada uno recibe la ruta y lee un formato documentado.

El paquete no trae carpetas por defecto ni funciones atadas a las mediciones de la tesis
(esas están en ``experiments/datos_tesis.py``). Las pruebas usan archivos sintéticos escritos aquí.
"""

import numpy as np
import pytest
from scipy.io import savemat

from acoustic_source_modeling.data import loaders
from acoustic_source_modeling.data.loaders import load_rew_impedance, load_tube_measurement, load_zma


def test_package_has_no_hardcoded_folders_or_thesis_loaders():
    for nombre in ("REPO_ROOT", "LEGACY_MEASUREMENTS", "pc68_free_air", "pc68_tube_206", "pc68_dayton_zma", "tube_103"):
        assert not hasattr(loaders, nombre), nombre


def test_rew_text_three_columns(tmp_path):
    p = tmp_path / "z.txt"
    p.write_text("10 8.0 0\n100 4.0 90\n1000 5.0 -45\n")
    m = load_rew_impedance(p)
    assert m.source == "z.txt"
    np.testing.assert_allclose(m.f, [10, 100, 1000])
    np.testing.assert_allclose(m.z, [8.0, 4.0j, 5.0 * np.exp(-1j * np.pi / 4)], atol=1e-12)


def test_rew_text_rejects_two_columns(tmp_path):
    p = tmp_path / "z.txt"
    p.write_text("10 8.0\n100 4.0\n")
    with pytest.raises(ValueError, match="3 columnas"):
        load_rew_impedance(p)


def test_zma_skips_comments_and_reads_tabs(tmp_path):
    p = tmp_path / "d.zma"
    p.write_bytes("* Dayton Audio DATS\r\n* comentario\r\n20\t6.5\t10\r\n\r\n200\t3.9\t-5\r\n".encode("latin-1"))
    m = load_zma(p)
    np.testing.assert_allclose(m.f, [20, 200])
    np.testing.assert_allclose(np.abs(m.z), [6.5, 3.9])
    np.testing.assert_allclose(np.angle(m.z, deg=True), [10, -5])


def _tubo(tmp_path, n=4, **cambios):
    ps = np.arange(1, n + 1) * (1 + 1j)
    zs = np.full(n, 2 - 1j)
    pm, pf = np.arange(n, dtype=float) ** 2, np.full(n, 9.0)
    src = {"Ps": ps[None, :], "Zs": zs[None, :]}
    meas = {"p_mouth": pm[None, :], "p_farfield": pf[None, :]}
    for k, v in cambios.items():
        (src if k in ("Ps", "Zs") else meas)[k] = v
        if v is None:
            (src if k in ("Ps", "Zs") else meas).pop(k)
    savemat(tmp_path / "s.mat", src)
    savemat(tmp_path / "m.mat", meas)
    return tmp_path / "s.mat", tmp_path / "m.mat", ps, zs, pm, pf


def test_tube_measurement_grid_and_magnitudes(tmp_path):
    s, m, ps, zs, pm, pf = _tubo(tmp_path)
    t = load_tube_measurement(s, m, f0=50.0, df=2.5)
    np.testing.assert_allclose(t.f, [50, 52.5, 55, 57.5])
    np.testing.assert_allclose(t.ps, ps)
    np.testing.assert_allclose(t.zs, zs)
    np.testing.assert_allclose(t.p_mouth, np.sqrt(pm))
    np.testing.assert_allclose(t.p_far, np.sqrt(pf))


def test_tube_measurement_names_missing_variables(tmp_path):
    s, m, *_ = _tubo(tmp_path, Zs=None, p_farfield=None)
    with pytest.raises(ValueError, match=r"s\.mat:Zs.*m\.mat:p_farfield"):
        load_tube_measurement(s, m)


def test_tube_measurement_rejects_length_mismatch(tmp_path):
    s, m, *_ = _tubo(tmp_path, p_mouth=np.ones((1, 3)))
    with pytest.raises(ValueError, match="mismo número de puntos"):
        load_tube_measurement(s, m)


def test_tube_measurement_rejects_negative_autospectrum(tmp_path):
    s, m, *_ = _tubo(tmp_path, p_farfield=-np.ones((1, 4)))
    with pytest.raises(ValueError, match="no negativos"):
        load_tube_measurement(s, m)


@pytest.mark.parametrize("f0,df", [(0.0, 1.0), (1.0, 0.0), (-1.0, 1.0)])
def test_tube_measurement_rejects_bad_grid(tmp_path, f0, df):
    s, m, *_ = _tubo(tmp_path)
    with pytest.raises(ValueError, match="positivos"):
        load_tube_measurement(s, m, f0=f0, df=df)
