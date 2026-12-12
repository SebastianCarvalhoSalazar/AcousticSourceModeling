"""Experimento de la caja cerrada en la matriz 8 × 8 (``experiments/caja_cerrada.py``).

1. La parte de la unidad se regenera (subconjunto de profundidades) con los mismos números del JSON.
2. La parte de la matriz se regenera para una caja en dos bandas con un banco de esas frecuencias: el banco con caja
   tiene las mismas unidades que el publicado y los mismos resultados que el JSON.
3. El veredicto del acoplamiento con una cara sale de las filas y del criterio.
4. Las cifras de docs/caja_cerrada.md salen del JSON.
"""

from __future__ import annotations

import importlib.util
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
ABF = ROOT.parent / "AcousticBeamforming"
BANK = ABF / "data" / "source_banks" / "pc68_sigma_bl_306_n64.npz"
RESULT = ROOT / "docs" / "resultados" / "caja_cerrada.json"
DOC = ROOT / "docs" / "caja_cerrada.md"

pytestmark = pytest.mark.skipif(
    not BANK.exists() or importlib.util.find_spec("acoustic_beamforming") is None,
    reason="AcousticBeamforming (con la matriz 8 × 8) no está junto a este repositorio o no está instalado")


def _mod():
    spec = importlib.util.spec_from_file_location("caja_cerrada", ROOT / "experiments" / "caja_cerrada.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def stored():
    return json.loads(RESULT.read_text(encoding="utf-8"))


def _close(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            _close(a[k], b[k])
    elif isinstance(a, list):
        assert np.allclose(a, b, rtol=1e-9, atol=1e-12)
    elif isinstance(a, float):
        assert a == pytest.approx(b, rel=1e-9, abs=1e-12)
    else:
        assert a == b


def test_unit_part_regenerates(stored):
    cc = _mod()
    r = cc.main([str(ABF)], profundidades=(0.05, 0.20), casos=())
    _close(r["referencia_pantalla"], stored["referencia_pantalla"])
    by_key = {(u["lado_m"], u["profundidad_m"], u["forro"]): u for u in stored["unidad"]}
    for u in r["unidad"]:
        _close(u, by_key[(u["lado_m"], u["profundidad_m"], u["forro"])])


def test_matrix_part_regenerates_for_two_bands(stored, tmp_path):
    cc = _mod()
    import sys

    sys.path.insert(0, str(ABF / "src"))
    from acoustic_beamforming import steering

    from acoustic_source_modeling.simulation.source_bank import generate_source_bank

    md = cc._load(ABF / "experiments" / "matriz_direccion.py", "matriz_direccion")
    cfg = json.loads((ABF / "examples" / "matriz_8x8.json").read_text(encoding="utf-8"))
    units = cc._var.Units(BANK)
    box = cc.caja(cc.LADO_M, 0.10, True, units.air)
    k = [0, 9]  # 125 Hz y 1 kHz
    bank = generate_source_bank(units.nominal, units.coil, units.air, units.f[k], *units.u_bank.shape[:2],
                                units.meta["sigma_rel"], units.meta["seed"], vg=units.vg, rear=box)
    path = tmp_path / "caja_100mm.npz"
    bank.save(path)
    assert bank.metadata["rear"]["ClosedBox"]["lz"] == pytest.approx(0.10 - cc.FORRO_ESPESOR_M)
    assert cc.BoxUnits(path, box).check_reconstruction(arrays=slice(40, 42)) < 1e-12
    rows = cc.matriz(ABF, path, box, cfg, md, steering, "caja 100 mm con forro (1 cara)")
    ref = {(r["caso"], r["direccion"], r["f_hz"]): r for r in stored["matriz"]["filas"]}
    assert len(rows) == 4
    for r in rows:
        _close(r, ref[(r["caso"], r["direccion"], r["f_hz"])])


def test_coupling_verdict(stored):
    m = stored["matriz"]
    assert m["max_abs_dif_referencia_vs_acoplamiento_matriz_dB"] < 1e-9
    assert all(v < 1e-12 for v in m["reconstruccion_error_rel_max"].values())
    publicado = json.loads((ROOT / "docs" / "resultados" / "acoplamiento_matriz.json").read_text(encoding="utf-8"))
    for caso in {r["caso"] for r in m["filas"]}:
        sel = [r for r in m["filas"] if r["caso"] == caso]
        dac = max(abs(r["cambio_acoplamiento"]["delta_AC_p50_dB"]) for r in sel)
        dx = max(abs(r["cambio_acoplamiento"]["cambio_rel_excursion_p95"]) for r in sel)
        if sel[0]["caras_acopladas"] == 1:
            assert dac < 0.5 and dx < 0.05  # criterio del plan, §6
        else:
            assert dac == pytest.approx(publicado["veredicto"]["bandas"]["2_caras"]["max_abs_delta_AC_p50_dB"], rel=1e-9)


def _f(x: float, nd: int) -> str:
    return f"{x:.{nd}f}".replace(".", ",").replace("-", "−")


def _signed(x: float, nd: int = 2) -> str:
    return ("+" if x >= 0 else "−") + f"{abs(x):.{nd}f}".replace(".", ",")


def test_doc_cites_the_stored_numbers(stored):
    text = DOC.read_text(encoding="utf-8")
    ref = stored["referencia_pantalla"]
    assert f"| {_f(ref['tension_en_xmax_v'][0], 2)} V |" in text
    unit = {(u["profundidad_m"]): u for u in stored["unidad"] if u["lado_m"] == 0.089 and u["forro"]}
    for prof in (0.03, 0.05, 0.10, 0.20, 0.40):
        u = unit[prof]
        d125 = u["spl_1m_db"][0] - ref["spl_1m_db"][0]
        row = (f"| {prof * 100:g} cm | {_f(u['volumen_aire_l'], 2)} L | {u['fc_hz']:.0f} Hz | {_f(u['qtc'], 2)} | "
               f"{_f(u['rizado_db'], 1)} dB | {_signed(d125, 1)} dB | {_f(u['tension_en_xmax_v'][0], 2)} V |")
        assert row in text, row
    filas = stored["matriz"]["filas"]
    base = {(r["direccion"], r["f_hz"]): r for r in filas if r["caras_acopladas"] == 2}
    for prof in (5, 10, 20):
        sel = [r for r in filas if r["caso"] == f"caja {prof * 10} mm con forro (1 cara)"]
        dac = [r["AC_dB"]["p50"] - base[(r["direccion"], r["f_hz"])]["AC_dB"]["p50"] for r in sel]
        key = "nivel_max_antes_de_xmax_db_spl"
        dl = [(r[key]["p5"] - base[(r["direccion"], r["f_hz"])][key]["p5"], r["f_hz"]) for r in sel]
        low = [d for d, f in dl if f <= 200]
        high = max(abs(d) for d, f in dl if f >= 250)
        cpl = max(abs(r["cambio_acoplamiento"]["delta_AC_p50_dB"]) for r in sel)
        cx = max(abs(r["cambio_acoplamiento"]["cambio_rel_excursion_p95"]) for r in sel)
        row = (f"| {prof} cm | {_signed(min(dac))} a {_signed(max(dac))} dB | {_signed(min(low))} a {_signed(max(low))} dB "
               f"| ≤ {_f(high, 2)} dB | {_f(cpl, 2)} dB | {_f(100 * cx, 2)} % |")
        assert row in text, row
    m = re.search(r"Pantalla, 2 caras \(referencia\) \| — \| — \| — \| (\d+,\d+) dB", text)
    ref_cpl = max(abs(r["cambio_acoplamiento"]["delta_AC_p50_dB"]) for r in filas if r["caras_acopladas"] == 2)
    assert m and m.group(1) == _f(ref_cpl, 2)


def test_doc_design_criterion_table(stored):
    """La tabla del criterio (§7) sale del JSON: Q_TC, rizado y ω_C/184 (ec. 7.56) con forro, 89 y 77 mm."""
    text = DOC.read_text(encoding="utf-8")
    unit = {(u["lado_m"], u["profundidad_m"]): u for u in stored["unidad"] if u["forro"]}
    for prof in (0.05, 0.075, 0.10, 0.15, 0.20):
        cells = []
        for lado in (0.089, 0.077):
            u = unit[(lado, prof)]
            assert u["qtc"] < 2 * math.pi * u["fc_hz"] / 184  # ec. 7.56: no restringe en este barrido
            cells += [_f(u["qtc"], 2), f"{_f(u['rizado_db'], 1)} dB", _f(2 * math.pi * u["fc_hz"] / 184, 1)]
        row = f"| {_f(prof * 100, 1).removesuffix(',0')} cm | " + " | ".join(cells) + " |"
        assert row in text, row
    # El criterio (rizado ≤ 2 dB) se cumple desde 10 cm con 89 mm y desde 15 cm con 77 mm, como dice el texto.
    first = {lado: min(p for (lz, p), u in unit.items() if lz == lado and u["rizado_db"] <= 2.0)
             for lado in (0.089, 0.077)}
    assert first == {0.089: 0.10, 0.077: 0.15}
