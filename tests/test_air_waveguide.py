import numpy as np
import pytest

from acoustic_source_modeling.models.waveguide import (LegacyViscousTube, LosslessTube,
                                                       ZwikkerKostenTube, plane_wave_cutoff)
from acoustic_source_modeling.physics.air import AirProperties, legacy_srcmodeling, sutherland_viscosity


def test_air_reference_values():
    air = AirProperties.from_temperature(20.0)
    assert np.isclose(air.c, 343.2, atol=0.2)
    assert np.isclose(air.rho, 1.204, atol=0.002)
    assert np.isclose(sutherland_viscosity(273.15), 1.716e-5)
    # Incropera y DeWitt, tabla A.4: aire a 300 K, μ = 184.6e-7 N s/m²
    assert np.isclose(sutherland_viscosity(300.0), 184.6e-7, rtol=0.01)


def test_legacy_viscosity_has_wrong_temperature_trend():
    # documenta el error del código de 2020: μ decrece con T
    from acoustic_source_modeling.physics.air import _legacy
    assert _legacy(30.0).mu < _legacy(20.0).mu
    assert sutherland_viscosity(303.15) > sutherland_viscosity(293.15)


AIR = AirProperties.from_temperature(20.0)


def test_zk_wide_tube_matches_kirchhoff_attenuation():
    a = 0.05
    w = 2 * np.pi * np.array([200.0, 1000.0, 3000.0])
    k = ZwikkerKostenTube(a, 1.0).wavenumber(w, AIR)
    alpha_k = (1 / (a * AIR.c)) * np.sqrt(w * AIR.mu / (2 * AIR.rho)) * (
        1 + (AIR.gamma - 1) / np.sqrt(AIR.prandtl))
    assert np.allclose(-k.imag, alpha_k, rtol=0.03)
    assert np.all(k.real > 0) and np.all(k.imag < 0)


def test_zk_narrow_tube_poiseuille_limit():
    a, w = 1e-4, 2 * np.pi * np.array([5.0, 20.0])
    tube = ZwikkerKostenTube(a, 1.0)
    rho_eff, _ = tube.effective_density_compressibility(w, AIR)
    z_per_length = 1j * w * rho_eff / tube.area
    assert np.allclose(z_per_length.real, 8 * AIR.mu / (np.pi * a**4), rtol=1e-3)
    assert np.allclose(z_per_length.imag / w, 4 / 3 * AIR.rho / tube.area, rtol=1e-3)


def test_zk_tends_to_lossless_for_large_radius():
    w = 2 * np.pi * np.array([1000.0])
    k = ZwikkerKostenTube(10.0, 1.0).wavenumber(w, AIR)
    assert np.isclose(k[0].real, w[0] / AIR.c, rtol=1e-3)


def test_zk_large_argument_is_finite():
    w = 2 * np.pi * np.array([20000.0])
    k = ZwikkerKostenTube(0.0325, 1.0).wavenumber(w, AIR)
    assert np.all(np.isfinite(k))


def test_legacy_viscous_equals_viscous_part_of_kirchhoff():
    a, w = 0.022, 2 * np.pi * np.array([500.0])
    air = legacy_srcmodeling()
    k = LegacyViscousTube(a, 1.0).wavenumber(w, air)
    assert np.isclose(-k.imag[0], (1 / (a * air.c)) * np.sqrt(w[0] * air.mu / (2 * air.rho)))


def test_cutoff_legacy_tube_values():
    c = legacy_srcmodeling().c
    assert np.isclose(plane_wave_cutoff(0.022, c), 4582, atol=5)


@pytest.mark.parametrize("cls", [LosslessTube, ZwikkerKostenTube])
def test_zero_length_tube_is_identity(cls):
    w = 2 * np.pi * np.array([100.0, 1000.0])
    t = cls(0.03, 0.0).abcd(w, AIR)
    assert np.allclose(t.m, np.eye(2))
