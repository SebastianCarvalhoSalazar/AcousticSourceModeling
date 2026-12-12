"""Escenario 1 del plan de acoplamiento mutuo en la matriz 8 × 8 de AcousticBeamforming.

1. Las unidades reconstruidas reproducen la U del banco de 64 unidades, y sin acoplamiento la evaluación reproduce
   el contraste y la excursión publicados de la matriz (trayectoria y casos del video).
2. La matriz de impedancias de las 64 unidades es recíproca y pasiva, y la potencia que radia coincide con la
   integral de |p|² sobre el hemisferio calculada con ``baffled_piston`` de AcousticBeamforming.
3. docs/resultados/acoplamiento_matriz.json se regenera (subconjunto) con los mismos números y su veredicto es
   coherente con sus filas y con el criterio.
4. Las cifras citadas en docs/plan_acoplamiento_mutuo.md §4g salen del JSON.
"""

from __future__ import annotations

import importlib.util
import json
import re
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
ABF = ROOT.parent / "AcousticBeamforming"
BANK = ABF / "data" / "source_banks" / "pc68_sigma_bl_306_n64.npz"
RESULT = ROOT / "docs" / "resultados" / "acoplamiento_matriz.json"
PLAN = ROOT / "docs" / "plan_acoplamiento_mutuo.md"

pytestmark = pytest.mark.skipif(
    not BANK.exists() or not (ABF / "results" / "matriz_8x8" / "direcciones.npz").exists()
    or importlib.util.find_spec("acoustic_beamforming") is None,
    reason="AcousticBeamforming (con la matriz 8 × 8) no está junto a este repositorio o no está instalado")


def _mod():
    spec = importlib.util.spec_from_file_location("acoplamiento_matriz", ROOT / "experiments" / "acoplamiento_matriz.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def mod():
    return _mod()


@pytest.fixture(scope="module")
def stored():
    return json.loads(RESULT.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def subset(mod):
    return mod.main([str(ABF)], frames=[0, 500], bandas=(125.0, 1000.0))


def test_uncoupled_reproduces_bank_and_published_matrix(stored, subset):
    for r in (stored, subset):
        assert r["reconstruccion_error_rel_max"] < 1e-12
        assert r["trayectoria"]["max_abs_dif_contraste_sin_acoplamiento_vs_publicado_dB"] < 1e-9
        for d in r["capitulos"]["dif_sin_acoplamiento_vs_publicado"].values():
            assert abs(d["contraste_p50_dB"]) < 1e-9 and abs(d["excursion_p95_rel"]) < 1e-9
    assert stored["trayectoria"]["n_instantes"] == 1080
    assert len(stored["bandas"]["filas"]) == 32
    assert stored["banco_sha256"] == json.loads((ABF / "results" / "matriz_8x8" / "resumen.json")
                                                .read_text(encoding="utf-8"))["banco_sha256"]


def test_mutual_matrix_reciprocal_passive_and_power_balance(mod):
    from acoustic_beamforming.propagation import baffled_piston
    from acoustic_beamforming.steering import hemisphere_points, planar_array

    from acoustic_source_modeling.physics.radiation import baffled_piston_normalized

    var = mod._var
    units = var.Units(BANK)
    pos = planar_array(8, 8, 0.089)
    rho, c, a, sd = units.air.rho, units.air.c, units.a, units.sd
    # posiciones de un arreglo lineal: la versión plana da lo mismo que la de una coordenada
    lin = np.arange(4) * 0.089
    assert np.array_equal(var.mutual_matrix(500.0, lin, a, units.air),
                          var.mutual_matrix(500.0, np.c_[lin, np.zeros((4, 2))], a, units.air))
    rng = np.random.default_rng(1)
    u = rng.normal(size=64) + 1j * rng.normal(size=64)
    pts, R = hemisphere_points(60000), 50.0
    for f in (125.0, 1000.0):
        w = 2 * np.pi * f
        Z = var.mutual_matrix(f, pos, a, units.air)
        Zt = Z + np.eye(64) * rho * c * sd * baffled_piston_normalized(np.array([w / c * a]))[0]
        assert np.allclose(Z, Z.T, rtol=0, atol=1e-15 * np.abs(Z).max())
        ev = np.linalg.eigvalsh(Zt.real)
        assert ev.min() > -1e-12 * ev.max()
        p = baffled_piston(pos, R * pts, f, a, c=c, rho=rho) @ (u * sd)
        radiated = np.mean(np.abs(p) ** 2) / (rho * c) * 2 * np.pi * R**2
        assert np.real(u.conj() @ Zt.real @ u) == pytest.approx(radiated, rel=1e-3)


def test_subset_matches_stored_and_verdict_is_consistent(stored, subset):
    by_key = {(r["nombre"], r["f_hz"]): r for r in stored["bandas"]["filas"]}
    for r in subset["bandas"]["filas"]:
        s = by_key[(r["nombre"], r["f_hz"])]
        for faces in (1, 2):
            for k, v in r[f"cambio_{faces}_caras"].items():
                assert v == pytest.approx(s[f"cambio_{faces}_caras"][k], rel=1e-9, abs=1e-12)
    caps = {r["nombre"]: r for r in stored["capitulos"]["filas"]}
    for r in subset["capitulos"]["filas"]:
        assert r["cambio_2_caras"]["delta_AC_p50_dB"] == pytest.approx(caps[r["nombre"]]["cambio_2_caras"]["delta_AC_p50_dB"],
                                                                     rel=1e-9, abs=1e-12)
    crit = stored["criterio"]
    for grupo in ("capitulos", "bandas"):
        filas = [r for r in stored[grupo]["filas"] if r["nombre"] != "sin_robustez"]
        for faces in (1, 2):
            v = stored["veredicto"][grupo][f"{faces}_caras"]
            dac = max(abs(r[f"cambio_{faces}_caras"]["delta_AC_p50_dB"]) for r in filas)
            dx = max(abs(r[f"cambio_{faces}_caras"]["cambio_rel_excursion_p95"]) for r in filas)
            assert v["max_abs_delta_AC_p50_dB"] == pytest.approx(dac)
            assert v["despreciable"] == (dac < crit["delta_AC_p50_dB_max"] and dx < crit["cambio_rel_excursion_p95_max"])


def _fmt(x, nd):
    return f"{x:.{nd}f}".replace(".", ",").replace("-", "−")


def test_plan_cites_the_stored_numbers(stored):
    text = PLAN.read_text(encoding="utf-8")
    sec = text[text.index("**g) Escenario 1 en la matriz 8 × 8"):text.index("## 5. Plan de implementación")]
    v = stored["veredicto"]
    filas = {(r["nombre"], r["f_hz"]): r for r in stored["bandas"]["filas"]}
    expected = [
        _fmt(v["trayectoria"]["2_caras"]["max_abs_delta_AC_p50_dB"], 3),
        _fmt(100 * v["trayectoria"]["2_caras"]["max_abs_cambio_rel_excursion_p95"], 1),
        _fmt(v["capitulos"]["2_caras"]["max_abs_delta_AC_p50_dB"], 3),
        _fmt(v["bandas"]["1_caras"]["max_abs_delta_AC_p50_dB"], 2),
        _fmt(filas[("frente", 125.0)]["cambio_2_caras"]["delta_AC_p50_dB"], 2),
        _fmt(filas[("frente", 160.0)]["cambio_2_caras"]["delta_AC_p50_dB"], 2),
        _fmt(filas[("frente", 125.0)]["sin_acoplamiento"]["AC_dB"]["p50"], 1),
        _fmt(filas[("frente", 125.0)]["cambio_2_caras"]["max_abs_delta_AC_por_arreglo_dB"], 1),
    ]
    missing = [e for e in expected if e not in sec]
    assert not missing, f"el plan no cita {missing}"
    assert re.search(r"no\s+es\s+despreciable", sec)
