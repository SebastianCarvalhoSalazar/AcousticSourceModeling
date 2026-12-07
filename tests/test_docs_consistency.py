"""Los resultados citados en la documentación salen de docs/resultados/validacion_pc68.json, y
ese JSON se puede regenerar con experiments/validacion_pc68.py.

La regeneración se compara con rtol = 1e-6 (y una unidad del último decimal guardado), no bit a
bit: con otras versiones de NumPy/SciPy (p. ej. Python 3.10 en CI) el optimizador del ajuste
termina en parámetros que difieren ~1e-9 relativo, sin cambiar ninguna cifra citada.
"""

import importlib.util
import json
import math
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "docs" / "resultados" / "validacion_pc68.json"
pytestmark = pytest.mark.measurement


def _es(x: float, nd: int) -> str:
    """Número con coma decimal, como en la documentación."""
    return f"{x:.{nd}f}".replace(".", ",")


@pytest.fixture(scope="module")
def committed():
    return json.loads(RESULTS.read_text())


def _close(a, b, path=""):
    if isinstance(b, dict):
        assert isinstance(a, dict) and a.keys() == b.keys(), path
        for k in b:
            _close(a[k], b[k], f"{path}/{k}")
    elif isinstance(b, list):
        assert isinstance(a, list) and len(a) == len(b), path
        for i, (u, v) in enumerate(zip(a, b)):
            _close(u, v, f"{path}[{i}]")
    elif isinstance(b, float):
        decimals = len(repr(b).split(".")[1]) if "." in repr(b) and "e" not in repr(b) else 17
        atol = 10.0 ** -decimals if decimals < 12 else 0.0
        assert math.isclose(a, b, rel_tol=1e-6, abs_tol=atol), f"{path}: {a!r} != {b!r}"
    else:
        assert a == b, path


def test_results_regenerate(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("validacion_pc68", ROOT / "experiments" / "validacion_pc68.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    monkeypatch.setattr(mod, "OUT", tmp_path)
    mod.main()
    _close(json.loads((tmp_path / "validacion_pc68.json").read_text()), json.loads(RESULTS.read_text()))


def test_audit_numbers_match_results(committed):
    text = (ROOT / "docs" / "auditoria.md").read_text()
    r = committed
    expected = [
        _es(r["free_air_legacy_params"]["1000-20000"], 2),                    # 12,85
        _es(r["holdout_frequency"]["ideal"]["test_2000-20000"], 2),           # 4,83
        _es(r["holdout_frequency"]["lr2"]["test_2000-20000"], 2),             # 1,12
        _es(r["tube"]["lr2_fit/unflanged_lowka"]["err"]["1000-20000"], 2),    # 0,43
        _es(r["tube"]["quarter_wave"]["f_measured"], 1),                      # 405,8
        _es(r["tube"]["quarter_wave_vs_length"]["0.207"], 1),                 # 407,1
        _es(r["tube"]["quarter_wave_vs_length"]["0.206"], 1),                 # 408,8
        _es(r["tube"]["quarter_wave"]["dZ_model"], 2),                        # 4,64
        _es(r["tube"]["H1_refit_with_tube"]["fs_model"], 1),                  # 114,6
        _es(abs(r["tube"]["H1_refit_with_tube"]["cms_change_pct"]), 1),       # 12,4
        _es(r["peerless"]["physical"]["fs"], 1),                              # 139,6
        _es(r["peerless"]["physical"]["spl_1k"], 2),                          # 84,35
    ]
    missing = [e for e in expected if e not in text]
    assert not missing, f"auditoria.md no cita estos valores del JSON: {missing}"
