"""Los resultados citados en la documentación salen de docs/resultados/validacion_pc68.json y
validacion_tubo_103.json, y esos JSON se pueden regenerar con experiments/validacion_pc68.py y validacion_tubo_103.py.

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


TUBE_RESULTS = ROOT / "docs" / "resultados" / "validacion_tubo_103.json"


def _signed(x: float, nd: int = 2) -> str:
    return ("+" if x >= 0 else "−") + _es(abs(x), nd)


def test_tube_103_results_regenerate(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("validacion_tubo_103", ROOT / "experiments" / "validacion_tubo_103.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    monkeypatch.setattr(mod, "OUT", tmp_path)
    mod.main()
    _close(json.loads((tmp_path / "validacion_tubo_103.json").read_text()), json.loads(TUBE_RESULTS.read_text()))


def test_tube_103_audit_numbers_match_results():
    text = (ROOT / "docs" / "auditoria.md").read_text()
    r = json.loads(TUBE_RESULTS.read_text())
    t = "550-2880"

    def row(b):
        return f"{_es(b['rms'], 2)} | {_signed(b['bias'])} | {_es(b['std'], 2)}"

    expected = [row(r["mouth_plane"]["legacy_sin_perdidas"][t]), row(r["mouth_plane"]["legacy_viscoso"][t]),
                row(r["mic_inside"]["sin_perdidas"][t]), row(r["mic_inside"]["zwikker_kosten"][t])]
    scan = r["mic_position_scan"]
    expected += [_es(scan["0.00"]["std"], 2), _es(scan["0.04"]["std"], 2) + " dB en 4 cm",
                 _es(scan["0.05"]["std"], 2) + " dB; " + _es(scan["0.06"]["std"], 2) + " dB en 6 cm",
                 _es(r["mic_inside"]["zwikker_kosten"][t]["bias"], 2) + " dB por encima",
                 "(" + _signed(r["mouth_plane"]["zwikker_kosten"][t]["bias"]) + " dB)",
                 _es(r["mic_inside"]["zwikker_kosten"]["20-200"]["std"], 2) + " dB"]
    for model in ("sin_perdidas", "zwikker_kosten"):
        p = r["peaks"][model]
        expected += [_es(abs(p["mean_dHz"]), 1) + " Hz por debajo (" + _signed(p["mean_rel_pct"]) + " %)"]
        f = r["far_field"][f"{model}/4pi"]
        expected.append(" | ".join([_signed(f[b]["bias"]) for b in ("200-550", t, "2880-3200")]
                                   + [_es(f[t]["std"], 2)]))
    lens = [v["std"] for v in r["length_sensitivity"].values()]
    expected += [str(r["peaks"]["zwikker_kosten"]["matched"]) + " máximos",
                 _es(r["peaks"]["zwikker_kosten"]["max_abs_rel_pct"], 2) + " %",
                 f"de {_es(min(lens), 2)} a {_es(max(lens), 2)} dB",
                 _es(-r["ratio_far_mic"][t]["bias"], 2) + " dB por debajo",
                 "forma de solo " + _es(r["ratio_far_mic"][t]["std"], 2) + " dB",
                 _es(r["data"]["ka_max"], 2), _es(r["data"]["f_ka_0.5"] / 1000, 2) + " kHz",
                 _es(r["data"]["plane_wave_cutoff_Hz"] / 1000, 2) + " kHz",
                 f'{_es(r["data"]["mouth_min_20_100Hz"]["spl"], 1)} dB SPL en {r["data"]["mouth_min_20_100Hz"]["f"]:.0f} Hz']
    missing = [e for e in expected if e not in text]
    assert not missing, f"auditoria.md no cita estos valores de validacion_tubo_103.json: {missing}"
