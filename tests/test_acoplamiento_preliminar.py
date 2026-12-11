"""Estimación preliminar del acoplamiento mutuo (docs/plan_acoplamiento_mutuo.md, fase 0).

1. La parte real de la impedancia mutua por la integral de Rayleigh coincide con la que da el balance
   de potencia en campo lejano, calculada de forma independiente:
   Re Z12 = ω²ρS²/(2πc) ∫_0^{π/2} [2J1(ka sinθ)/(ka sinθ)]² J0(kd sinθ) sinθ dθ.
2. La cuadratura converge y la aproximación de campo lejano mejora al alejar los pistones.
3. Límite de baja frecuencia: |Z12|/|Z11| → 3πa/(16d)·(1 + a²/(4d²) + …); el factor entre paréntesis es
   el promedio de 1/R sobre los dos discos (segundo orden en a/d), que la aproximación de campo
   lejano omite.
4. Sin acoplamiento, el sistema del script da exactamente las velocidades de ``LoudspeakerSystem``.
5. docs/resultados/acoplamiento_preliminar.json se regenera con experiments/acoplamiento_preliminar.py.
6. La integral de Rayleigh coincide, parte real e imaginaria, con la solución en serie de Pritchard tal como la
   da Beranek y Mellow (2012), ec. 13.339, y su límite ka ≪ 1, d ≫ a coincide con la ec. 13.340.
"""

from __future__ import annotations

import importlib.util
import json
from itertools import pairwise
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import factorial, gamma, j0, j1, jv, spherical_jn, spherical_yn

from acoustic_source_modeling.models.source import LoudspeakerSystem
from acoustic_source_modeling.physics.air import AirProperties

ROOT = Path(__file__).resolve().parents[1]
BANK = ROOT.parent / "AcousticBeamforming" / "data" / "source_banks" / "pc68_sigma_bl_306.npz"
DESIGN = ROOT.parent / "AcousticBeamforming" / "examples" / "diseno_pc68.json"
RESULT = ROOT / "docs" / "resultados" / "acoplamiento_preliminar.json"
needs_bank = pytest.mark.skipif(not BANK.exists(), reason="AcousticBeamforming no está junto a este repositorio")

spec = importlib.util.spec_from_file_location("acoplamiento_preliminar", ROOT / "experiments" / "acoplamiento_preliminar.py")
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

RHO, C, A = 1.204, 343.2, 0.02598


def _re_z12_power(f: float, d: float) -> float:
    k, w = 2 * np.pi * f / C, 2 * np.pi * f
    S = np.pi * A**2

    def g(t):
        x = k * A * np.sin(t)
        D = 1.0 if x < 1e-12 else 2 * j1(x) / x
        return D**2 * j0(k * d * np.sin(t)) * np.sin(t)

    return w**2 * RHO * S**2 / (2 * np.pi * C) * quad(g, 0, np.pi / 2, limit=200, epsabs=1e-13, epsrel=1e-10)[0]


@pytest.mark.parametrize("d", [0.089, 0.178])
@pytest.mark.parametrize("f", [125.0, 1000.0, 4000.0, 8000.0])
def test_real_part_matches_far_field_power(f, d):
    z = mod.z12_rayleigh(f, d, A, RHO, C)
    ref = _re_z12_power(f, d)
    assert z.real == pytest.approx(ref, rel=1e-7, abs=1e-12)


def test_quadrature_converges_and_far_field_limit():
    a = mod.z12_rayleigh(4000.0, 0.089, A, RHO, C, 16, 32)
    b = mod.z12_rayleigh(4000.0, 0.089, A, RHO, C, 24, 48)
    assert abs(a / b - 1) < 1e-10
    err = [abs(mod.z12_far(1000.0, d, A, RHO, C) / mod.z12_rayleigh(1000.0, d, A, RHO, C) - 1)
           for d in (0.089, 0.178, 0.356, 0.712)]
    assert all(e2 < e1 for e1, e2 in pairwise(err))
    with pytest.raises(ValueError):
        mod.z12_rayleigh(1000.0, 2 * A, A, RHO, C)


def _z12_series(f: float, d: float, n: int = 30) -> complex:
    """Impedancia mutua específica (Pa·s/m) por la serie de Beranek y Mellow (2012), ec. 13.339 (Pritchard, 1960):
    Z12 = (2ρc/√π) Σ_m Σ_n (a/d)^{m+n} Γ(m+n+1/2) J_{m+1}(ka) J_{n+1}(ka) h⁽²⁾_{m+n}(kd) / (m! n!)."""
    k = 2 * np.pi * f / C
    s = 0j
    for m in range(n):
        for q in range(n):
            h2 = spherical_jn(m + q, k * d) - 1j * spherical_yn(m + q, k * d)
            s += ((A / d) ** (m + q) * gamma(m + q + 0.5) * jv(m + 1, k * A) * jv(q + 1, k * A)
                  / (factorial(m) * factorial(q)) * h2)
    return 2 * RHO * C / np.sqrt(np.pi) * s


@pytest.mark.parametrize("d", [0.089, 0.178])
@pytest.mark.parametrize("f", [125.0, 1000.0, 4000.0, 8000.0])
def test_rayleigh_matches_beranek_mellow_series(f, d):
    """Z12 mecánica = S·Z12 específica; la serie converge para d > 2a."""
    z = mod.z12_rayleigh(f, d, A, RHO, C) / (np.pi * A**2)
    assert abs(z / _z12_series(f, d) - 1) < 1e-9


def test_far_field_low_ka_limit_beranek_mellow():
    """Ec. 13.340: con ka ≪ 1 y d ≫ a, Z12 → ρc (ka)²/2 · (sin kd + j cos kd)/kd."""
    f, d = 50.0, 1.0
    k = 2 * np.pi * f / C
    lim = RHO * C * (k * A) ** 2 / 2 * (np.sin(k * d) + 1j * np.cos(k * d)) / (k * d)
    assert abs(_z12_series(f, d) / lim - 1) < 1e-3
    assert abs(mod.z12_rayleigh(f, d, A, RHO, C) / (np.pi * A**2) / lim - 1) < 1e-3


@needs_bank
def test_low_frequency_ratio():
    with np.load(BANK, allow_pickle=False) as d:
        arr = mod.Array(json.loads(str(d["metadata"])), n=2)
    f = 20.0
    for dist, tol in ((0.089, 5e-3), (0.356, 1e-4)):
        ratio = abs(mod.z12_rayleigh(f, dist, arr.a, arr.rho, arr.c)) / abs(arr.z11(f))
        x = arr.a / dist
        assert ratio == pytest.approx(3 * np.pi * x / 16 * (1 + x**2 / 4), rel=tol)


@needs_bank
def test_uncoupled_system_reproduces_loudspeaker_system():
    with np.load(BANK, allow_pickle=False) as d:
        meta = json.loads(str(d["metadata"]))
    arr = mod.Array(meta, n=3)
    air = AirProperties(**meta["air"])
    for f in (125.0, 1000.0, 4000.0):
        A0, b = arr.system(f, 0)
        u = np.linalg.solve(A0, b * 2.83 * np.ones(3))
        ref = LoudspeakerSystem(arr.ts, arr.coil, air).solve(np.array([f]), vg=2.83).u_diaphragm[0]
        np.testing.assert_allclose(u, ref, rtol=1e-12)


@needs_bank
def test_result_file_is_reproducible():
    stored = json.loads(RESULT.read_text(encoding="utf-8"))
    new = mod.main([str(BANK)])
    assert stored["banco"] == new["banco"] == BANK.name
    for key in ("z12", "velocidades", "impedancia_electrica"):
        for s, n in zip(stored[key], new[key], strict=True):
            for k, v in s.items():
                if isinstance(v, float):
                    assert n[k] == pytest.approx(v, rel=1e-9, abs=1e-15)
                else:
                    assert n[k] == v
    if importlib.util.find_spec("acoustic_beamforming") is not None and DESIGN.exists():
        new3 = mod.part3(mod.Array(json.loads(str(np.load(BANK)["metadata"]))), BANK, DESIGN)
        for s, n in zip(stored["contraste_arreglo_nominal"], new3, strict=True):
            for k, v in s.items():
                assert n[k] == (pytest.approx(v, abs=1e-9) if isinstance(v, float) else v)
