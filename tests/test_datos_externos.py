"""Catálogo de datos externos (data/external/catalogo_2a4.csv) y verificación V1.

1. El catálogo es completo y trazable: columnas fijas, identificadores únicos, clase de fuente,
   URL https con hash SHA-256 y fecha de consulta, y valores numéricos donde los hay.
2. docs/resultados/coherencia_fichas.json se regenera con experiments/coherencia_fichas.py.
3. Las cifras de la tabla de V1 en docs/plan_datos_externos.md salen de ese JSON.
4. El archivo de impedancia del PC68-4 del legacy es el ZMA oficial de Dayton Audio (hash
   registrado en docs/datos.md).
5. El lector ZMA y la verificación V2: el JSON se regenera (el PC68-4 siempre; PC83-4 y PS95-8
   solo si sus paquetes están en data/external/descargas/, que no se guardan) y las cifras de la
   tabla de V2 salen de ese JSON.
6. La tabla de σ de la tesis (Fig. 31): sus filas son las de LEGACY_SIGMA_REL, el JSON se regenera y
   las cifras del análisis de V3 salen de él.
"""

import csv
import hashlib
import importlib.util
import json
import math
import re
from datetime import date
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
CATALOG = ROOT / "data" / "external" / "catalogo_2a4.csv"
RESULTS = ROOT / "docs" / "resultados" / "coherencia_fichas.json"
NUMERIC = ("tamano_pulg", "re_ohm", "le_mH", "fs_Hz", "qms", "qes", "qts", "mms_g", "cms_mm_N", "rms_kg_s",
           "bl_Tm", "sd_cm2", "vas", "vd_cm3", "xmax_mm", "spl_dB")


def _es(x: float, nd: int) -> str:
    return f"{x:.{nd}f}".replace(".", ",").replace("-", "−")


def _rows():
    return list(csv.DictReader(CATALOG.open(encoding="utf-8")))


def test_catalog_is_traceable():
    rows = _rows()
    assert len(rows) >= 13 and len({r["id"] for r in rows}) == len(rows)
    for r in rows:
        assert None not in r and None not in r.values(), r["id"]  # sin columnas de más ni de menos
        assert r["clase_fuente"] in {"A", "B", "C"}
        date.fromisoformat(r["consultado"])
        assert r["url_ficha"].startswith("https://") and re.fullmatch(r"[0-9a-f]{64}", r["sha256_ficha"]), r["id"]
        if r["url_datos"]:
            assert r["url_datos"].startswith("https://") and re.fullmatch(r"[0-9a-f]{64}", r["sha256_datos"])
        assert 2 <= float(r["tamano_pulg"]) <= 4
        for k in NUMERIC:
            if r[k]:
                assert float(r[k]) > 0, (r["id"], k)
        assert r["vas_unidad"] in {"L", "ft3"}
        if r["xmax_mm"]:
            assert r["xmax_definicion"], r["id"]


def _load_experiment(name: str = "coherencia_fichas"):
    spec = importlib.util.spec_from_file_location(name, ROOT / "experiments" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_v1_results_regenerate(tmp_path):
    new = _load_experiment().main(tmp_path / "v1.json")
    ref = json.loads(RESULTS.read_text(encoding="utf-8"))
    assert new["summary"] == ref["summary"]
    for k, d in ref["drivers"].items():
        assert new["drivers"][k]["checks"].keys() == d["checks"].keys()
        for c, x in d["checks"].items():
            assert math.isclose(new["drivers"][k]["checks"][c]["computed"], x["computed"], rel_tol=1e-12)


def test_v1_table_matches_results():
    text = (ROOT / "docs" / "plan_datos_externos.md").read_text(encoding="utf-8")
    r = json.loads(RESULTS.read_text(encoding="utf-8"))
    failed = r["summary"]["failed"]
    n_failed = sum(len(v) for v in failed.values())
    assert f"{r['summary']['n_checks']} comprobaciones en {r['summary']['n_drivers']} fichas; {n_failed} no cumplen" in text
    expected = []
    for k, checks in failed.items():
        for c in checks:
            x = r["drivers"][k]["checks"][c]
            nd = 2 if abs(100 * x["rel_dev"]) < 1 or abs(abs(x["rel_dev"]) - x["rel_tol"]) < 1e-3 else 1
            expected.append(f"{'+' if x['rel_dev'] > 0 else ''}{_es(100 * x['rel_dev'], nd)} %")
            expected.append(f"{_es(100 * x['rel_tol'], nd)} %")
    missing = [e for e in expected if e not in text]
    assert not missing, missing


def test_legacy_pc68_impedance_is_dayton_zma():
    data = (ROOT / "legacy" / "validacion_ver10_2020" / "PC68-4_dats.txt").read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    assert digest == "06952757663bf83ed2e17eba0a39a60f942cbf9ac91496a233b86a5af2103e53"
    text = (ROOT / "docs" / "datos.md").read_text(encoding="utf-8")
    assert f"`{digest[:8]}…{digest[-7:]}`" in text


V2 = ROOT / "docs" / "resultados" / "ajuste_impedancias.json"


def test_zma_parser():
    import sys
    sys.path.insert(0, str(ROOT / "src"))
    from acoustic_source_modeling.data.loaders import parse_zma
    from datos_tesis import pc68_dayton_zma

    m = pc68_dayton_zma()
    assert len(m.f) == 344 and m.f[0] == 1.029 and m.f[-1] == 20642.546
    assert np.isclose(abs(m.z[0]), 3.850) and np.isclose(np.angle(m.z[0], deg=True), -1.043)
    t = parse_zma("* comentario\r\n\r\n10\t4.0\t0\r\n20\t5.0\t90\r\n", "x")
    assert np.allclose(t.f, [10, 20]) and np.allclose(t.z, [4.0, 5.0j])
    with pytest.raises(ValueError):
        parse_zma("20 4 0\n10 4 0\n", "desordenado")
    with pytest.raises(ValueError):
        parse_zma("* solo comentarios\n", "vacío")


def test_v2_results_regenerate():
    mod = _load_experiment("ajuste_impedancias")
    ref = json.loads(V2.read_text(encoding="utf-8"))
    ids = ["dayton_pc68-4"] + [d for d in ("dayton_pc83-4", "dayton_ps95-8")
                               if (mod.DOWNLOADS / f"{d}_data.zip").exists()]
    for d in ids:
        new = json.loads(json.dumps(mod.analyze(d, download=False)))
        assert new == ref["drivers"][d], d
    assert all(v["passes_criterion"] == (v["lr2"]["fit_band"]["rms_pct"] < 5) for v in ref["drivers"].values())


def test_v2_table_matches_results():
    text = (ROOT / "docs" / "plan_datos_externos.md").read_text(encoding="utf-8")
    r = json.loads(V2.read_text(encoding="utf-8"))
    names = {"dayton_pc68-4": "PC68-4", "dayton_pc83-4": "PC83-4", "dayton_ps95-8": "PS95-8"}

    def es(x):
        return f"{x:.2f}".replace(".", ",")

    for k, v in r["drivers"].items():
        lr2 = v["lr2"]["fit_band"]
        f = lr2["f_max_Hz"]
        f_txt = f"{f / 1000:.1f} kHz".replace(".", ",") if f >= 1000 else f"{f:.0f} Hz"
        row = (f"| {names[k]} | {es(v['dats_params_ideal_inductor']['rms_pct'])} | "
               f"{es(v['ideal']['fit_band']['rms_pct'])} | **{es(lr2['rms_pct'])}** "
               f"({es(lr2['max_abs_pct'])} a {f_txt}) | {es(v['lr2']['holdout_test_2-20kHz']['rms_pct'])} | "
               f"{es(v['lr2_re_fixed_dats']['fit_band']['rms_pct'])} | "
               f"{'Cumple' if v['passes_criterion'] else 'No cumple'} |")
        assert row in text, row


V3 = ROOT / "docs" / "resultados" / "tabla_sigma_tesis.json"


def test_v3_thesis_table(tmp_path):
    import sys
    sys.path.insert(0, str(ROOT / "src"))
    from acoustic_source_modeling.simulation.montecarlo import LEGACY_SIGMA_REL

    mod = _load_experiment("tabla_sigma_tesis")
    pub = mod.PUBLISHED_REL_PCT
    rows = {"bl": "Bl", "re": "Re", "mms": "Mms", "cms": "Cms", "rms": "Rms_wm_Qes"}
    assert {k: round(100 * v, 2) for k, v in LEGACY_SIGMA_REL.items()} == {k: pub[r] for k, r in rows.items()}
    new = mod.main(tmp_path / "v3.json")
    ref = json.loads(V3.read_text(encoding="utf-8"))
    assert new == ref
    for k, v in pub.items():  # σ/promedio, con media unidad de la última cifra publicada
        tol = (0.05 if v >= 10 else 0.005) + 0.006  # la tabla da 3 cifras significativas
        assert abs(ref["relative_sigma_recomputed_pct"][k] - v) <= tol, k
    text = (ROOT / "docs" / "plan_datos_externos.md").read_text(encoding="utf-8")
    sg, mn = ref["sigmas"], ref["means"]

    def es(x, nd=1):
        return f"{x:.{nd}f}".replace(".", ",")

    for t in (f"{es(sg['qes_first_order_pct'])} % (primer orden); {es(sg['qes_implied_by_sigma_bl_pct'])} %",
              f"{es(sg['zmax_implied_by_sigma_bl_pct'])} % (Monte Carlo)",
              f"{es(sg['bl_first_order_from_zmax_pct'])} % (primer orden); {es(sg['bl_implied_by_sigma_zmax_pct'])} %",
              f"{es(sg['bl_first_order_from_qes_pct'])} % (primer orden)",
              f"da {es(mn['qes_from_bl']['computed'], 3)} y",
              f"da {es(mn['qes_from_zmax']['computed'], 3)}, frente",
              f"({es(mn['zmax']['rel_dev_pct'], 2).replace('-', '−')} %)",
              f"(+{es(mn['bl_from_zmax']['rel_dev_pct'], 2)} %)"):
        assert t in text, t
    assert max(abs(mn[k]["rel_dev_pct"]) for k in ("fs", "k", "vas", "rm", "qts")) <= 0.51


def test_v2_v3_figures(tmp_path):
    """Las figuras de V2 y V3 se dibujan desde los resultados publicados y están citadas.

    V3 siempre. V2 repite el ajuste y exige el error RMS del JSON; necesita los paquetes de PC83-4 y
    PS95-8 en data/external/descargas/ (no se guardan ni se descargan en la prueba).
    """
    pytest.importorskip("matplotlib")
    mod = _load_experiment("figuras_v2_v3")
    names = ["v2_impedancias.png", "v3_tabla_sigma.png"]
    mod.fig_v3(tmp_path / names[1])
    v2 = _load_experiment("ajuste_impedancias")
    if all((v2.DOWNLOADS / f"{d}_data.zip").exists() for d in ("dayton_pc83-4", "dayton_ps95-8")):
        mod.fig_v2(tmp_path / names[0], download=False)
    else:
        names = names[1:]
    for n in names:
        p = tmp_path / n
        assert p.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n" and p.stat().st_size > 10_000
    for n in ("v2_impedancias.png", "v3_tabla_sigma.png"):
        assert (ROOT / "docs" / "resultados" / n).exists(), n
        assert f"docs/resultados/{n}" in (ROOT / "README.md").read_text(encoding="utf-8"), n
        assert f"resultados/{n}" in (ROOT / "docs" / "plan_datos_externos.md").read_text(encoding="utf-8"), n


def test_audit_section_7_matches_results():
    """Las cifras de auditoria.md §7 salen de los JSON de V1–V3 y, si está al lado, del de V4."""
    text = (ROOT / "docs" / "auditoria.md").read_text(encoding="utf-8")
    sec = text[text.index("## 7. Verificación con datos externos"):]
    v1 = json.loads(RESULTS.read_text(encoding="utf-8"))["summary"]
    failed = v1["failed"]
    expected = [f"{sum(map(len, failed.values()))} de {v1['n_checks']} comprobaciones",
                f"en {len(failed)} de {v1['n_drivers']} fichas"]
    v2 = json.loads(V2.read_text(encoding="utf-8"))["drivers"]
    ids = ("dayton_pc68-4", "dayton_pc83-4", "dayton_ps95-8")
    lr2 = [_es(v2[d]["lr2"]["fit_band"]["rms_pct"], 2) for d in ids]
    hold = [_es(v2[d]["lr2"]["holdout_test_2-20kHz"]["rms_pct"], 2) for d in ids]
    ideal = sorted(v2[d]["ideal"]["fit_band"]["rms_pct"] for d in ids)
    re = sorted(v2[d]["lr2"]["vs_dats_pct"]["re"] for d in ids)
    expected += [f"{lr2[0]}, {lr2[1]} y {lr2[2]} %", f"{hold[0]}, {hold[1]} y {hold[2]} %",
                 f"inductor ideal {_es(ideal[0], 2)}–{_es(ideal[-1], 2)} %", f"{_es(re[0], 1)}–{_es(re[-1], 1)} %"]
    s = json.loads(V3.read_text(encoding="utf-8"))["sigmas"]
    expected += [f"σ_Bl = {_es(s['bl_published_pct'], 1)} %, σ_Qes sería {_es(s['qes_first_order_pct'], 1)} %",
                 f"la tabla da {_es(s['qes_published_pct'], 2)} %", f"σ_Bl ≈ {_es(s['bl_first_order_from_qes_pct'], 1)} %"]
    v4 = ROOT.parent / "AcousticBeamforming" / "results" / "altavoces_v4.json"
    if v4.exists():
        r = json.loads(v4.read_text(encoding="utf-8"))["drivers"]
        c = sorted(d["designs"]["0.100"]["contrast_1k_dB"] for d in r.values())
        p = {k: r[f"dayton_{k}_sigma_bl_306"]["designs"]["0.100"]["level_at_xmax_p50_pa"]
             for k in ("pc68_4", "pc83_4", "ps95_8")}
        i = r["dayton_pc68_4_sigma_bl_306"]["f_Hz"].index(160.0)
        gain = [20 * math.log10(p[k][i] / p["pc68_4"][i]) for k in ("pc83_4", "ps95_8")]
        expected += [f"({_es(c[0], 2)}–{_es(c[-1], 2)} dB)", f"sube {_es(gain[0], 2)} dB (PC83-4) y {_es(gain[1], 2)} dB (PS95-8)"]
    missing = [e for e in expected if e not in sec]
    assert not missing, missing


def test_b2_decision_matches_beamforming_results():
    """Fila B2 de auditoria.md: la decisión (diseñar con 30,6 %, desempeño como intervalo) y lo que
    se afirma de su aplicación en AcousticBeamforming. Los números se comprueban si el repositorio
    hermano está disponible."""
    row = next(ln for ln in (ROOT / "docs" / "auditoria.md").read_text(encoding="utf-8").splitlines()
               if ln.startswith("| B2 |"))
    assert "Decidido por el autor (2026-12-10)" in row and "B2 sigue abierto" in row
    assert "pendiente de confirmación" not in row
    abf = ROOT.parent / "AcousticBeamforming" / "results"
    paths = [abf / n / "diseno.json" for n in ("diseno_pc68", "diseno_pc68_xmax")]
    if not all(p.exists() for p in paths):
        pytest.skip("AcousticBeamforming no está junto a este repositorio")
    designs = [json.loads(p.read_text(encoding="utf-8")) for p in paths]
    if "evaluation_banks" not in designs[0]:
        pytest.skip("la copia local de AcousticBeamforming es anterior a evaluation_banks")
    for d in designs:
        assert d["source_model"]["sigma_rel"]["bl"] == 0.306
        assert sorted(b["sigma_rel"]["bl"] for b in d["evaluation_banks"]) == [0.02, 0.05, 0.1, 0.306]
        assert len(d["performance"]) == 16
        for e in d["performance"]:
            by = e["sigma_interval"]["by_bank"]
            assert min(by, key=lambda k: by[k]["AC_dB_p50"]) == "diseño"
            assert max(by, key=lambda k: by[k]["err_all_p50"]) == "diseño"
    x = designs[1]
    assert x["limits"]["xmax_m"] == 0.002 and "en los cuatro bancos" in row and "2,0 mm" in row
    assert all(e["sigma_interval"]["excursion_p95_max_unit_m"]["max"] < 0.002 for e in x["performance"])
