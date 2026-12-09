"""Bancos de fuentes para la verificación V4 (docs/plan_datos_externos.md): PC68-4, PC83-4 y PS95-8
ajustados a las impedancias publicadas por Dayton Audio (DATS), para comparar en
AcousticBeamforming el diseño de arreglo con cada altavoz.

Misma ruta que los bancos del proyecto (``simulation.bank_builder.build_bank``) y la misma
configuración que ``configs/banco_pc68.json`` salvo el altavoz:

* impedancia: ZMA del paquete oficial (el del PC68-4 es el del repositorio; los otros se extraen
  del paquete descargado en ``data/external/descargas/``, con su SHA-256 comprobado);
* valores iniciales y Bl: TS de DATS del mismo paquete (``ajuste_impedancias.DATS``); Bl fijo;
* Sd: el de la ficha técnica (catálogo), no el diámetro de pistón que informa DATS;
* σ: los mismos supuestos que el banco de referencia ``pc68_sigma_bl_306`` (tesis, sin verificar,
  bloqueo B2) y la misma semilla, de modo que los tres bancos usan los mismos números aleatorios.

El PC68-4 se incluye con la impedancia de Dayton (no con la medición REW del proyecto) para que los
tres altavoces salgan del mismo sistema de medida.

Uso: python experiments/bancos_v4.py [directorio_salida]
     (por defecto ../AcousticBeamforming/data/source_banks)
"""

from __future__ import annotations

import csv
import importlib.util
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_source_modeling.simulation.bank_builder import build_bank  # noqa: E402

BASE = ROOT / "experiments" / "configs" / "banco_pc68.json"
SEED = 2332  # la del banco de referencia pc68_sigma_bl_306 (banco_fuentes.py: 2026 + 306)
SIGMA_BL = 0.306


def _v2():
    spec = importlib.util.spec_from_file_location("ajuste_impedancias", ROOT / "experiments" / "ajuste_impedancias.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def zma_path(v2, driver_id: str, download: bool = True) -> Path:
    """Ruta a un ZMA en disco (bank_builder lee archivos de tres columnas)."""
    if driver_id == "dayton_pc68-4":
        return ROOT / "legacy" / "validacion_ver10_2020" / "PC68-4_dats.txt"
    zf = v2.package(driver_id, download=download)
    v2.check_dats_transcription(driver_id, zf)
    name = f"ZMA/{v2.DATS[driver_id]['modelo']}.zma"
    out = v2.DOWNLOADS / f"{driver_id}.zma"
    out.write_bytes(zf.read(name))
    return out


def configs(ids: tuple[str, ...] | None = None, download: bool = True) -> dict[str, dict]:
    v2 = _v2()
    base = json.loads(BASE.read_text(encoding="utf-8"))
    sd = {r["id"]: float(r["sd_cm2"]) * 1e-4 for r in csv.DictReader(open(v2.CATALOG, encoding="utf-8"))}
    out = {}
    for driver_id, d in v2.DATS.items():
        if ids is not None and driver_id not in ids:
            continue
        ts = v2.dats_ts(d)
        out[f"{driver_id.replace('-', '_')}_sigma_bl_306.npz"] = {
            **base,
            "impedance_file": str(zma_path(v2, driver_id, download)),
            "initial": {"re": ts.re, "bl": ts.bl, "mms": ts.mms, "cms": ts.cms, "rms": ts.rms,
                        "sd": sd[driver_id], "le": ts.le},
            "name": f"Dayton {d['modelo']}",
            "bl_provenance": f"DATS (Dayton Audio), TEXT/{d['modelo']}_dats.txt del paquete de datos; "
                             "el paquete no dice cómo se midió",
            "sigma_rel": {**base["sigma_rel"], "bl": SIGMA_BL},
            "sigma_provenance": "σ de la tesis (Fig. 31), sin verificar (bloqueo B2); los mismos que "
                                "pc68_sigma_bl_306",
            "seed": SEED,
            "notes": "generado por AcousticSourceModeling/experiments/bancos_v4.py (verificación V4); "
                     "Sd de la ficha técnica",
            "output": f"{driver_id.replace('-', '_')}_sigma_bl_306.npz",
        }
    return out


def main(out: Path) -> dict:
    out.mkdir(parents=True, exist_ok=True)
    summary = {}
    for name, cfg in configs().items():
        bank, s = build_bank(cfg, BASE.parent)
        bank.save(out / name)
        summary[name] = s
        print(f"{name}: fs = {s['fs_hz']} Hz, Qts = {s['qts']}, error relativo RMS del ajuste = "
              f"{100 * s['rms_rel_error']:.2f} %")
    return summary


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / "AcousticBeamforming" / "data" / "source_banks")
