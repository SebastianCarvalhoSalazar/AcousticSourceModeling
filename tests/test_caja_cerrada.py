"""Caja cerrada (``physics/enclosure.py``) contra Beranek y Mellow (2012), cap. 7, §7.6.

Cada prueba compara con una ecuación, una tabla o una figura del libro, o comprueba que dos formas del libro
(concentrada y modal) coinciden donde ambas valen.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.optimize import brentq

from acoustic_source_modeling.models.source import LoudspeakerSystem
from acoustic_source_modeling.models.transducer import IdealInductor, TSParameters
from acoustic_source_modeling.physics.air import AirProperties
from acoustic_source_modeling.physics.enclosure import (
    ClosedBox,
    Lining,
    closed_box_alignment,
    end_correction_factor,
    equivalent_alignment,
    f3db_ratio,
    ripple_db,
    velocity_response,
)
from acoustic_source_modeling.physics.radiation import BaffledPiston

AIR = AirProperties.from_temperature(20.0)
# Caja de la Fig. 7.11: L × L × L/2, pistón centrado, L²/S_D = 16
A = 0.05
SD = np.pi * A**2
L = np.sqrt(16 * SD)
# TS nominales del banco pc68_sigma_bl_306_n64.npz (LR2 ajustado a la medición en aire libre con 5 g)
PC68 = TSParameters(re=4.884223686938586, bl=2.579, mms=0.0022280386462378127, cms=0.0008551277620275734,
                    rms=0.5455217312629528, sd=0.00212)


def _normalized(box: ClosedBox, x):
    """Z_SB/ρ0c = Z_AB·S_D/ρ0c en función de √S_D/λ (abscisa de la Fig. 7.12)."""
    w = 2 * np.pi * np.asarray(x) * AIR.c / np.sqrt(SD)
    return box.acoustic_impedance(w, AIR, A) * SD / AIR.z0


def test_end_correction_limits_ec_7_19():
    """S_D = L²: tubo cerrado de longitud L/2, B = √π/6. S_D/L² → 0: pistón en pantalla, B → 8/(3π)."""
    assert end_correction_factor(1.0) == pytest.approx(np.sqrt(np.pi) / 6, rel=1e-12)
    s = np.array([1e-1, 1e-2, 1e-3, 1e-4])
    gap = 8 / (3 * np.pi) - np.array([end_correction_factor(v) for v in s])
    assert np.all(gap > 0) and np.all(np.diff(gap) < 0)
    assert gap[-1] < 0.025  # la serie se acerca despacio al límite


TABLA_7_2 = [  # forma, f_3dB/f_C, Q_TC, rizado [dB]
    ("Synchronous", 1.5538, 0.5000, 0.0), ("Bessel", 1.2720, 0.5774, 0.0), ("Butterworth", 1.0000, 0.7071, 0.0),
    ("Chebyshev 0.1 dB", 0.93682, 0.76736, 0.1), ("Chebyshev 0.5 dB", 0.88602, 0.86372, 0.5),
    ("Chebyshev 1 dB", 0.86234, 0.9565, 1.0), ("Chebyshev 2 dB", 0.84461, 1.1287, 2.0),
    ("Chebyshev 3 dB", 0.84090, 1.3047, 3.0), ("Chebyshev 4 dB", 0.84312, 1.4934, 4.0),
    ("Chebyshev 5 dB", 0.84842, 1.6996, 5.0), ("Chebyshev 6 dB", 0.85544, 1.9269, 6.0),
]


@pytest.mark.parametrize("name,ratio,qtc,ripple", TABLA_7_2)
def test_table_7_2(name, ratio, qtc, ripple):
    """f_3dB/f_C y rizado de la ec. 7.54. En las Chebyshev, la tabla mide −3 dB desde el pico de rizado."""
    assert f3db_ratio(qtc) == pytest.approx(ratio, rel=2e-4)
    assert ripple_db(qtc) == pytest.approx(ripple, abs=0.01)


def test_modal_low_frequency_is_lumped_ec_7_3_to_7_5():
    """Ec. 7.12 + 7.15 (pared rígida) a baja frecuencia = jωM_AB + 1/(jωC_AA), con C_AA de la ec. 7.4 y M_AB de
    las ec. 7.5 y 7.19 (deducidas del mismo desarrollo con k → 0)."""
    box = ClosedBox(L, L, L / 2)
    lb = box.lumped(AIR, A)
    for f in (5.0, 20.0):
        w = 2 * np.pi * f
        z = box.acoustic_impedance(w, AIR, A)
        assert z.real == 0
        assert z.imag == pytest.approx(lb.impedance(w).imag, rel=1e-4)
        mass = (z.imag + 1 / (w * lb.c_aa)) / w
        assert mass == pytest.approx(lb.m_ab, rel=5e-3)


def test_lined_low_frequency_is_fig_7_9_and_ec_7_7():
    """Con la capa de la Fig. 7.12 (d = L/10, Rf·d = 3ρ0c), la ec. 7.12 + 7.14 a baja frecuencia es el circuito
    de la Fig. 7.9, y su parte real es la R_AB de la ec. 7.7."""
    box = ClosedBox(L, L, L / 2, lining=Lining(L / 10, 3 * AIR.z0))
    lb = box.lumped(AIR, A)
    w = 2 * np.pi * 5.0
    assert box.acoustic_impedance(w, AIR, A) == pytest.approx(lb.impedance(w), rel=1e-4)
    va, vm = box.air_volume, box.lining_volume
    r_77 = lb.r_am / ((1 + va / (AIR.gamma * vm)) ** 2 + w**2 * lb.r_am**2 * lb.c_aa**2)
    assert lb.impedance(w).real == pytest.approx(r_77, rel=1e-12)


def test_fig_7_12_features():
    """Fig. 7.12: (a) sin capa, el primer modo (L/2 = λ/2) está en √S_D/λ = 0,25; (b) X_SB cruza cero cerca de
    √S_D/λ ≈ 0,04 (con capa); (c) con capa, a alta frecuencia R_SB ≈ ρ0c y X_SB → 0."""
    rigid = ClosedBox(L, L, L / 2)
    lined = ClosedBox(L, L, L / 2, lining=Lining(L / 10, 3 * AIR.z0))
    below, above = _normalized(rigid, 0.2499), _normalized(rigid, 0.2501)
    assert below.imag > 50 and above.imag < -50
    x0 = brentq(lambda x: _normalized(lined, x).imag, 0.01, 0.1)
    assert 0.03 < x0 < 0.05
    z = _normalized(lined, np.geomspace(2, 10, 400))
    assert z.real.mean() == pytest.approx(1.0, abs=0.05)
    assert np.abs(z.imag).mean() < 0.1


def test_mode_cut_on_is_finite():
    box = ClosedBox(L, L, L / 2, lining=Lining(L / 10, 3 * AIR.z0))
    w = 2 * np.pi * AIR.c / L  # k = 2π/L: corte exacto del modo (1, 0)
    assert np.isfinite(box.acoustic_impedance(w, AIR, A))


def test_system_matches_ec_7_49_7_50():
    """LoudspeakerSystem con la caja detrás (modelo modal) frente a la respuesta del libro, U_c =
    S_D·e_g/(Bl·Q_EC)·B_C(f) con f_C y Q_TC de las ec. 7.41–7.48. Bobina sin inductancia, como la Fig. 7.6."""
    box = ClosedBox(0.089, 0.089, 0.0445)
    f = np.geomspace(20, 400, 60)
    r = LoudspeakerSystem(PC68, IdealInductor(0.0), AIR, rear=box).solve(f, vg=2.83)
    mmd = PC68.mms - 2 * 8 * AIR.rho * PC68.radius**3 / 3
    al = closed_box_alignment(PC68.re, PC68.bl, mmd, PC68.cms, PC68.rms, PC68.sd, box.lumped(AIR, PC68.radius), AIR)
    book = PC68.sd * 2.83 / (PC68.bl * al.qec) * velocity_response(f, al.fc, al.qtc)
    assert np.max(np.abs(np.abs(r.u_mouth) / np.abs(book) - 1)) < 2e-3


def test_low_frequency_displacement_ec_7_64():
    """η0 = e_g/(ω_S·Bl·Q_ES·(1 + V_AS/V_AB)), que ignora la carga de masa; el modelo completo a 2 Hz."""
    box = ClosedBox(0.089, 0.089, 0.0445)
    r = LoudspeakerSystem(PC68, IdealInductor(0.0), AIR, rear=box).solve(np.array([2.0]), vg=2.83)
    eta = np.abs(r.u_diaphragm[0]) / (2 * np.pi * 2.0)
    vas = PC68.vas(AIR.rho, AIR.c)
    eta0 = 2.83 / (2 * np.pi * PC68.fs * PC68.bl * PC68.qes * (1 + vas / box.apparent_volume(AIR)))
    assert eta == pytest.approx(eta0, rel=0.02)


@pytest.mark.parametrize("depth", [0.03, 0.05, 0.10, 0.20])
def test_resonance_ec_7_28(depth):
    """f_C/f_S = √(1 + V_AS/V_AB) sin carga de masa (ec. 7.28); la masa cambia f_C en ~1 % (ec. 7.26)."""
    box = ClosedBox(0.089, 0.089, depth)
    mmd = PC68.mms - 2 * 8 * AIR.rho * PC68.radius**3 / 3
    eq = equivalent_alignment(PC68.re, PC68.bl, mmd, PC68.cms, PC68.rms, PC68.sd, box, BaffledPiston(), AIR)
    expected = PC68.fs * np.sqrt(1 + PC68.vas(AIR.rho, AIR.c) / box.apparent_volume(AIR))
    assert eq.fc == pytest.approx(expected, rel=0.015)


def test_equivalent_alignment_consistency():
    """Caja L × L × L/2: alineación del modelo modal = concentrada (ec. 7.45–7.48). Con la cara trasera en
    pantalla en vez de caja, devuelve f_S y Q_TS de los TS."""
    mmd = PC68.mms - 2 * 8 * AIR.rho * PC68.radius**3 / 3
    args = (PC68.re, PC68.bl, mmd, PC68.cms, PC68.rms, PC68.sd)
    box = ClosedBox(0.089, 0.089, 0.0445)
    eq = equivalent_alignment(*args, box, BaffledPiston(), AIR)
    lu = closed_box_alignment(*args, box.lumped(AIR, PC68.radius), AIR)
    assert eq.fc == pytest.approx(lu.fc, rel=1e-3) and eq.qtc == pytest.approx(lu.qtc, rel=1e-3)
    baffle = equivalent_alignment(*args, BaffledPiston(), BaffledPiston(), AIR)
    assert baffle.fc == pytest.approx(PC68.fs, rel=1e-4) and baffle.qtc == pytest.approx(PC68.qts, rel=5e-3)


def test_invalid_geometry():
    with pytest.raises(ValueError):
        ClosedBox(0.03, 0.03, 0.05).acoustic_impedance(np.array([100.0]), AIR, 0.026)
    with pytest.raises(ValueError):
        ClosedBox(0.1, 0.1, 0.0)
    with pytest.raises(ValueError):
        end_correction_factor(1.5)


def test_comparison_figures_render_and_are_cited(tmp_path):
    """Las cuatro figuras de comparación salen del JSON publicado y docs/caja_cerrada.md las enlaza."""
    pytest.importorskip("matplotlib")
    import importlib.util
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "figuras_caja_cerrada_comparacion", root / "experiments" / "figuras_caja_cerrada_comparacion.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    paths = mod.main(tmp_path)
    doc = (root / "docs" / "caja_cerrada.md").read_text(encoding="utf-8")
    assert len(paths) == 4
    for p in paths:
        assert p.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
        assert f"(resultados/{p.name})" in doc, p.name
        assert (root / "docs" / "resultados" / p.name).exists(), p.name
