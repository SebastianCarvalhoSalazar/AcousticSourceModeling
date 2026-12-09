import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import j1, jnp_zeros

from acoustic_source_modeling.models.waveguide import KA_FIRST_TRANSVERSE_MODE
from acoustic_source_modeling.physics.directivity import (directivity_factor, piston_directivity_factor,
                                                          piston_pattern)
from acoustic_source_modeling.physics.radiation import baffled_piston_normalized


def struve_h1_integral(x):
    """H1(x) = (2x/π) ∫_0^1 sqrt(1−t²) sin(xt) dt (Abramowitz y Stegun 12.1.7, ν = 1)."""
    return 2 * x / np.pi * quad(lambda t: np.sqrt(1 - t * t) * np.sin(x * t), 0, 1, limit=200)[0]


@pytest.mark.parametrize("ka", [0.05, 0.5, 1.0, 2.0, 5.0, 12.0])
def test_baffled_piston_against_independent_struve(ka):
    z = baffled_piston_normalized(np.array([ka]))[0]
    assert np.isclose(z.real, 1 - j1(2 * ka) / ka, rtol=1e-12)
    assert np.isclose(z.imag, struve_h1_integral(2 * ka) / ka, rtol=1e-8)


def test_baffled_piston_limits():
    ka = np.array([1e-3, 1e-2])
    z = baffled_piston_normalized(ka)
    assert np.allclose(z.real, ka**2 / 2, rtol=1e-4)
    assert np.allclose(z.imag, 8 * ka / (3 * np.pi), rtol=1e-4)
    zh = baffled_piston_normalized(np.array([200.0]))[0]
    assert abs(zh.real - 1) < 1e-2 and abs(zh.imag) < 1e-2


def test_small_series_branch_is_continuous():
    z = baffled_piston_normalized(np.array([0.99999e-4, 1.00001e-4]))
    assert np.allclose(z[0], z[1], rtol=1e-3)


@pytest.mark.parametrize("ka", [0.01, 0.5, 1.0, 2.0, 4.0, 8.0])
def test_directivity_numeric_matches_closed_form(ka):
    q_num = directivity_factor(lambda t, p: piston_pattern(ka, t), half_space=True, n_theta=400)
    assert np.isclose(q_num, piston_directivity_factor(ka), rtol=1e-6)


def test_small_piston_di_is_3db_not_0db():
    q = directivity_factor(lambda t, p: piston_pattern(1e-3, t), half_space=True)
    assert np.isclose(10 * np.log10(q), 10 * np.log10(2), atol=1e-6)  # 3.01 dB


def test_monopole_full_space_q_is_one():
    q = directivity_factor(lambda t, p: np.ones_like(t), half_space=False)
    assert np.isclose(q, 1.0)


def test_dipole_q_is_three():
    q = directivity_factor(lambda t, p: np.cos(t), half_space=False)
    assert np.isclose(q, 3.0)


def test_plane_wave_cutoff_constant():
    assert np.isclose(KA_FIRST_TRANSVERSE_MODE, jnp_zeros(1, 1)[0], atol=1e-4)
