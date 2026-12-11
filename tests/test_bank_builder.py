"""Generador de bancos desde configuración (primer paso de la cadena de diseño de arreglos)."""

import json
import warnings
from pathlib import Path

import numpy as np
import pytest

from acoustic_source_modeling.data.loaders import pc68_free_air
from acoustic_source_modeling.models.source import LoudspeakerSystem
from acoustic_source_modeling.models.transducer import TSParameters
from acoustic_source_modeling.physics.air import AirProperties
from acoustic_source_modeling.simulation.bank_builder import build_bank, main
from acoustic_source_modeling.simulation.source_bank import SourceBank, generate_source_bank
from acoustic_source_modeling.validation.fitting import fit_free_air

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "experiments" / "configs" / "banco_pc68.json"
SIBLING_BANK = ROOT.parent / "AcousticBeamforming" / "data" / "source_banks" / "pc68_sigma_bl_020.npz"


def small_config(**over):
    cfg = json.loads(CONFIG.read_text(encoding="utf-8"))
    cfg.update({"frequencies_hz": [125, 1000, 4000], "n_arrays": 3, "n_sources": 4}, **over)
    return cfg


def test_builder_matches_direct_pipeline():
    """La configuración reproduce exactamente el ajuste y el Monte Carlo hechos a mano."""
    cfg = small_config()
    bank, summary = build_bank(cfg, CONFIG.parent)
    ini = cfg["initial"]
    ts0 = TSParameters(**{k: ini[k] for k in ("re", "bl", "mms", "cms", "rms", "sd")}, le=ini["le"])
    meas = pc68_free_air().band(10, 20000).decimate_log(400)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        fit = fit_free_air(meas.f, meas.z, ts0, "lr2")
        ref = generate_source_bank(fit.ts, fit.coil, AirProperties.from_temperature(20.0),
                                   np.array([125.0, 1000.0, 4000.0]), 3, 4, cfg["sigma_rel"], seed=cfg["seed"])
    assert np.array_equal(bank.u, ref.u) and np.array_equal(bank.u_nominal, ref.u_nominal)
    assert bank.metadata["provenance"]["bl"] == cfg["bl_provenance"]
    assert cfg["sigma_provenance"] in bank.metadata["notes"]
    assert summary["rms_rel_error"] < 0.05  # ajuste LR2 al aire libre: 3,6 %


@pytest.mark.skipif(not SIBLING_BANK.exists(), reason="AcousticBeamforming no está junto a este repositorio")
def test_builder_reproduces_published_bank():
    """Bit a bit con las versiones con que se generó; entre versiones de SciPy el ajuste
    (least_squares) cambia en ~1e-10 relativo (medido con SciPy 1.15)."""
    bank, _ = build_bank(json.loads(CONFIG.read_text(encoding="utf-8")), CONFIG.parent)
    assert np.allclose(bank.u, np.load(SIBLING_BANK)["U"], rtol=1e-8, atol=0)


FIR_BANK = SIBLING_BANK.with_name("pc68_sigma_bl_306_fft4096.npz")


@pytest.mark.skipif(not FIR_BANK.exists(), reason="AcousticBeamforming no está junto a este repositorio")
def test_fir_bank_reproduces_published_bank():
    """El banco para filtros FIR (rejilla FFT, U en complex64) se regenera con experiments/banco_fuentes.py."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("banco_fuentes", ROOT / "experiments" / "banco_fuentes.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    cfg = mod.fir_config()
    ref = np.load(FIR_BANK)
    assert np.allclose(cfg["frequencies_hz"], ref["f"], rtol=0, atol=1e-9)
    small = {**cfg, "frequencies_hz": cfg["frequencies_hz"][::60]}
    bank, _ = build_bank(small, CONFIG.parent)
    assert ref["U"].dtype == np.complex64
    assert np.allclose(bank.u, ref["U"][..., ::60], rtol=1e-6, atol=0)


@pytest.mark.skipif(not SIBLING_BANK.with_name("dayton_pc68_4_sigma_bl_306.npz").exists(),
                    reason="AcousticBeamforming no está junto a este repositorio")
def test_v4_banks_reproduce_published_banks():
    """Los bancos de V4 se regeneran con experiments/bancos_v4.py (PC83-4 y PS95-8 solo si sus
    paquetes de Dayton están descargados en data/external/descargas/, que no se guardan)."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("bancos_v4", ROOT / "experiments" / "bancos_v4.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    dl = ROOT / "data" / "external" / "descargas"
    ids = ("dayton_pc68-4",) + tuple(d for d in ("dayton_pc83-4", "dayton_ps95-8") if (dl / f"{d}_data.zip").exists())
    for name, cfg in mod.configs(ids, download=False).items():
        ref = np.load(SIBLING_BANK.with_name(name))
        bank, _ = build_bank(cfg, CONFIG.parent)
        assert np.allclose(bank.u, ref["U"], rtol=1e-9, atol=0), name


@pytest.mark.parametrize("key", ["bl_provenance", "sigma_provenance"])
def test_provenance_is_mandatory(key):
    cfg = small_config()
    del cfg[key]
    with pytest.raises(ValueError, match=key):
        build_bank(cfg, CONFIG.parent)
    with pytest.raises(ValueError, match=key):
        build_bank(small_config(**{key: "  "}), CONFIG.parent)


def test_invalid_frequencies_rejected():
    with pytest.raises(ValueError, match="frequencies_hz"):
        build_bank(small_config(frequencies_hz=[1000, 125]), CONFIG.parent)


def test_cli_writes_loadable_bank(tmp_path):
    cfg_path = tmp_path / "cfg.json"
    cfg = small_config(impedance_file=str((CONFIG.parent / small_config()["impedance_file"]).resolve()))
    cfg_path.write_text(json.dumps(cfg))
    main([str(cfg_path), "-o", str(tmp_path / "b.npz")])
    b = SourceBank.load(tmp_path / "b.npz")
    assert b.u.shape == (3, 4, 3)


def test_mouth_volume_velocity_is_sd_times_diaphragm_velocity():
    """AcousticBeamforming calcula la excursión como √2|U|/(ω·Sd) a partir del banco."""
    ts = TSParameters(re=4.88, bl=2.579, mms=2.23e-3, cms=0.855e-3, rms=0.546, sd=0.00212)
    from acoustic_source_modeling.models.transducer import LR2
    r = LoudspeakerSystem(ts, LR2(5.8e-5, 1.2e-4, 5.07), AirProperties.from_temperature(20.0)).solve(
        np.array([125.0, 1000.0]))
    assert np.allclose(r.u_mouth, ts.sd * r.u_diaphragm)
    assert np.allclose(r.excursion_peak, np.sqrt(2) * np.abs(r.u_mouth) / (r.omega * ts.sd))


MATRIZ_BANK = SIBLING_BANK.with_name("pc68_sigma_bl_306_n64.npz")


@pytest.mark.skipif(not MATRIZ_BANK.exists(), reason="AcousticBeamforming no está junto a este repositorio")
def test_matriz_bank_reproduces_published_bank():
    """El banco de 64 unidades por arreglo (matriz 8 × 8) se regenera con experiments/banco_fuentes.py: mismo
    escenario, semilla y frecuencias que pc68_sigma_bl_306.npz; sus 16 primeras unidades del arreglo 0 son las
    del banco de 16."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("banco_fuentes", ROOT / "experiments" / "banco_fuentes.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    cfg = mod.matriz_config()
    ref = np.load(MATRIZ_BANK)
    assert ref["U"].shape == (120, 64, 16)
    base = np.load(SIBLING_BANK.with_name("pc68_sigma_bl_306.npz"))
    assert np.array_equal(ref["f"], base["f"])
    assert json.loads(str(ref["metadata"]))["sigma_rel"] == json.loads(str(base["metadata"]))["sigma_rel"]
    assert np.allclose(ref["U"][0, :16], base["U"][0], rtol=1e-12, atol=0)
    bank, _ = build_bank(cfg, CONFIG.parent)
    assert np.allclose(bank.u, ref["U"], rtol=1e-8, atol=0)
