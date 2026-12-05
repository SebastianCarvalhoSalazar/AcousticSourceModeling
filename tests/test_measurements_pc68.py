"""Pruebas contra las mediciones REW del Dayton PC68-4 (legacy/validacion_ver10_2020).

Verifican que la corrección de la bobina (LR2) mejora la predicción **fuera de la muestra
de ajuste**: (a) ajuste en 10 Hz–2 kHz y evaluación en 2–20 kHz; (b) ajuste al aire libre y
evaluación en la medición con tubo de 20,6 cm por encima de 1 kHz.
Los umbrales son conservadores frente a los valores obtenidos (docs/resultados).
"""

import warnings

import numpy as np
import pytest

from acoustic_source_modeling.data.loaders import pc68_free_air, pc68_tube_206
from acoustic_source_modeling.models.transducer import IdealInductor, TSParameters
from acoustic_source_modeling.validation.fitting import fit_free_air, free_air_impedance
from acoustic_source_modeling.validation.metrics import band_mask, peak_frequency, rms_magnitude_error

pytestmark = pytest.mark.measurement

REW_5G = TSParameters(re=3.8, bl=2.579, mms=2.16e-3, cms=0.873e-3, rms=0.550, sd=0.00212,
                      le=0.304e-3, name="PC68-4, Matriz_Total.m (REW, masa añadida 5 g)")


@pytest.fixture(scope="module")
def fa():
    return pc68_free_air()


def _err(fit, meas, lo, hi):
    z = free_air_impedance(fit.ts, fit.coil, 2 * np.pi * meas.f)
    m = band_mask(meas.f, lo, hi)
    return rms_magnitude_error(z[m], meas.z[m])


def test_free_air_resonance(fa):
    assert np.isclose(peak_frequency(fa.f, fa.z, 50, 300), 116.4, atol=0.3)


def test_lr2_extrapolates_better_than_ideal_inductor(fa):
    train = fa.band(10, 2000).decimate_log(300)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ideal = fit_free_air(train.f, train.z, REW_5G, "ideal")
        lr2 = fit_free_air(train.f, train.z, REW_5G, "lr2")
    e_ideal, e_lr2 = _err(ideal, fa, 2000, 20000), _err(lr2, fa, 2000, 20000)
    assert e_lr2 < 0.4 * e_ideal
    assert e_lr2 < 1.5  # Ω (obtenido: 1.12)


def test_legacy_parameters_baseline_error(fa):
    z = free_air_impedance(REW_5G, IdealInductor(REW_5G.le), 2 * np.pi * fa.f)
    m = band_mask(fa.f, 1000, 20000)
    assert rms_magnitude_error(z[m], fa.z[m]) > 12  # Ω: error del modelo de 2020


def test_lr2_predicts_tube_measurement_above_1khz(fa):
    tube = pc68_tube_206()
    full = fa.band(10, 20000).decimate_log(400)
    lr2 = fit_free_air(full.f, full.z, REW_5G, "lr2")
    assert _err(lr2, tube, 1000, 20000) < 0.6  # Ω (obtenido: 0.43; legacy: 13.3)
