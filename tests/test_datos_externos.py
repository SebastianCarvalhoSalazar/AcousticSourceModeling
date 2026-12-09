"""Catálogo de datos externos (data/external/catalogo_2a4.csv) y verificación V1.

1. El catálogo es completo y trazable: columnas fijas, identificadores únicos, clase de fuente,
   URL https con hash SHA-256 y fecha de consulta, y valores numéricos donde los hay.
2. docs/resultados/coherencia_fichas.json se regenera con experiments/coherencia_fichas.py.
3. Las cifras de la tabla de V1 en docs/plan_datos_externos.md salen de ese JSON.
4. El archivo de impedancia del PC68-4 del legacy es el ZMA oficial de Dayton Audio (hash
   registrado en docs/datos.md).
"""

import csv
import hashlib
import importlib.util
import json
import math
import re
from datetime import date
from pathlib import Path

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


def _load_experiment():
    spec = importlib.util.spec_from_file_location("coherencia_fichas", ROOT / "experiments" / "coherencia_fichas.py")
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
