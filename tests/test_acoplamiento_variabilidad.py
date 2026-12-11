"""Escenario 1 del plan de acoplamiento mutuo: filtros actuales en arreglos con variación y acoplamiento.

1. Las unidades reconstruidas desde la semilla reproducen la U de los bancos publicados.
2. Sin acoplamiento, la evaluación reproduce el desempeño publicado del diseño robusto.
3. docs/resultados/acoplamiento_variabilidad.json se regenera (subconjunto de bandas) y su veredicto
   es coherente con sus filas.
4. Las cifras citadas en docs/plan_acoplamiento_mutuo.md §4f salen del JSON.
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
ABF = ROOT.parent / "AcousticBeamforming"
RESULT = ROOT / "docs" / "resultados" / "acoplamiento_variabilidad.json"
PLAN = ROOT / "docs" / "plan_acoplamiento_mutuo.md"

pytestmark = pytest.mark.skipif(
    not (ABF / "data" / "source_banks" / "pc68_sigma_bl_306.npz").exists()
    or importlib.util.find_spec("acoustic_beamforming") is None,
    reason="AcousticBeamforming no está junto a este repositorio o no está instalado")


def _mod():
    spec = importlib.util.spec_from_file_location("acoplamiento_variabilidad",
                                                  ROOT / "experiments" / "acoplamiento_variabilidad.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def stored():
    return json.loads(RESULT.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def subset():
    return _mod().main([str(ABF)], only=(125.0, 1000.0, 2000.0))


def test_reconstruction_and_uncoupled_match_bank(stored, subset):
    assert stored["reconstruccion_error_rel_max"] < 1e-12
    assert stored["fir_reconstruccion_error_rel_max"] < 1e-6  # U del banco FFT en complex64
    assert stored["error_rel_q_robusto_vs_design_array"] < 1e-12
    for rows in stored["tercios"].values():
        assert all(r["error_rel_sin_acoplamiento_vs_banco"] < 1e-12 for r in rows)
    assert subset["reconstruccion_error_rel_max"] < 1e-12


def test_uncoupled_reproduces_published_robust_design(stored):
    report = json.loads((ABF / "results" / "diseno_pc68" / "diseno.json").read_text(encoding="utf-8"))
    rows = {r["f_hz"]: r for r in stored["tercios"]["robusto"]}
    checked = 0
    for p in report["performance"]:
        r = rows[float(p["f_Hz"])]["caras_0"]
        assert r["AC_dB"]["p50"] == pytest.approx(p["actual"]["AC_dB"]["p50"], abs=1e-9)
        assert r["excursion_max_unidad_m"]["p95"] == pytest.approx(p["excursion_peak_m"]["p95_max_unit"], rel=1e-9)
        checked += 1
    assert checked == 16


def test_subset_regenerates(stored, subset):
    for name, rows in subset["tercios"].items():
        ref = {r["f_hz"]: r for r in stored["tercios"][name]}
        for r in rows:
            for faces in (0, 1, 2):
                assert r[f"caras_{faces}"]["AC_dB"]["p50"] == pytest.approx(ref[r["f_hz"]][f"caras_{faces}"]["AC_dB"]["p50"], abs=1e-9)
            assert r["cambio_2_caras"]["delta_AC_p50_dB"] == pytest.approx(
                ref[r["f_hz"]]["cambio_2_caras"]["delta_AC_p50_dB"], abs=1e-9)


def test_verdict_matches_rows(stored):
    mod = _mod()
    for name, rows in stored["tercios"].items():
        assert mod.verdict(rows) == stored["veredicto"][name]
    assert mod.verdict(stored["fir"]["bins"]) == stored["veredicto"]["fir"]


def test_plan_quotes_json(stored):
    text = PLAN.read_text(encoding="utf-8")
    v = stored["veredicto"]
    rob = v["robusto"]["2_caras"]["max_abs_delta_AC_p50_dB"]
    fir = v["fir"]["2_caras"]["max_abs_delta_AC_p50_dB"]
    xmax = max(v[m]["2_caras"]["max_abs_cambio_rel_excursion_p95"] for m in ("robusto", "robusto_xmax", "fir"))
    for s in (f"{rob:.2f}".replace(".", ","), f"{fir:.2f}".replace(".", ","), f"{100 * xmax:.1f} %".replace(".", ",")):
        assert s in text, s
