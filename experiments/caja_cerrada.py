"""Caja cerrada detrás de cada PC68-4 de la matriz 8 × 8: respuesta, excursión frente a Xmax y acoplamiento con
una sola cara (decisión D1 resuelta físicamente).

Pregunta: si cada unidad de la matriz se monta en su propia caja cerrada, en vez de radiar por las dos caras a una
pantalla infinita (modelo del banco publicado), ¿cuánto cambian la respuesta en baja frecuencia, la excursión, la
tensión que piden los filtros y el contraste, y cuánto pesa el acoplamiento mutuo que queda (solo la cara
delantera, c = 1)?

Modelo (``physics/enclosure.py``, Beranek y Mellow 2012, §7.6): impedancia de la caja por la expansión modal de la
ec. 7.12 (pared trasera rígida, ec. 7.15, o con capa absorbente, ec. 7.14); la cara delantera sigue en pantalla
infinita con la radiación exacta del pistón. Alineación (f_C, Q_TC) del modelo completo con
``equivalent_alignment``; las pruebas la comparan con las ec. 7.24–7.48.

Lo que NO se sabe y se barre (el arreglo no se ha construido):
- la profundidad de la caja: de 2 a 40 cm;
- el lado interior: 89 mm, la cota superior que permite la separación de la matriz con paredes de espesor nulo;
  cualquier pared real lo reduce (se informa también 77 mm, paredes de 12 mm, solo como sensibilidad);
- el forro: sin forro, o 12,5 mm en la pared trasera con Rf·d = 3ρ0c. El libro sugiere 12,5 mm para cajas cuya
  mayor dimensión es menor de 0,5 m (§7.6) y usa Rf·d = 3ρ0c en la Fig. 7.12 por ser el óptimo a alta frecuencia;
  no es un material concreto medido.

Supuestos que se heredan: pistón rígido, paredes rígidas, pistón cuadrado equivalente centrado en su celda, sin
fugas, sin restar el volumen del altavoz, cajas independientes (sin acoplamiento trasero entre unidades), cara
delantera en pantalla infinita (la matriz mide 0,71 m: por debajo de ~480 Hz, λ > 0,71 m, esa hipótesis es
optimista, igual que en el banco publicado). Es una simulación: no hay matriz construida ni medida.

Uso: python experiments/caja_cerrada.py RAIZ_ACOUSTICBEAMFORMING [SALIDA.json]
"""

from __future__ import annotations

import importlib.util
import json
import sys
import tempfile
from dataclasses import asdict
from pathlib import Path

import numpy as np

from acoustic_source_modeling.models.source import LoudspeakerSystem
from acoustic_source_modeling.physics.enclosure import (
    ClosedBox,
    Lining,
    equivalent_alignment,
    ripple_db,
)
from acoustic_source_modeling.physics.radiation import BaffledPiston, baffled_piston_normalized
from acoustic_source_modeling.simulation.source_bank import generate_source_bank


def _load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_mat = _load(Path(__file__).with_name("acoplamiento_matriz.py"), "acoplamiento_matriz")
_var = _mat._var

LADO_M = 0.089
LADO_SENSIBILIDAD_M = 0.077
PROFUNDIDADES_M = (0.02, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20, 0.30, 0.40)
FORRO_ESPESOR_M = 0.0125
CASOS_MATRIZ_M = (0.05, 0.10, 0.20)  # profundidades evaluadas en la matriz, con forro
XMAX_M = 0.002  # PC68-4, ficha del fabricante (docs/datos.md)


def caja(lado: float, profundidad: float, forro: bool, air) -> ClosedBox:
    """``profundidad``: interior total; con forro, el aire ocupa ``profundidad − 12,5 mm``."""
    if not forro:
        return ClosedBox(lado, lado, profundidad)
    return ClosedBox(lado, lado, profundidad - FORRO_ESPESOR_M, lining=Lining(FORRO_ESPESOR_M, 3 * air.z0))


class BoxUnits(_var.Units):
    """Unidades del banco con la cara trasera cargada por ``rear`` en vez de la pantalla infinita."""

    def __init__(self, path: Path, rear):
        super().__init__(path)
        self.rear = rear

    def check_reconstruction(self, arrays=_var.EVAL, freqs=None) -> float:
        idx = np.arange(self.f.size) if freqs is None else freqs
        err = 0.0
        for i in range(self.ts.shape[0])[arrays]:
            for j in range(0, self.ts.shape[1], 9):
                u = LoudspeakerSystem(self.ts[i, j], self.coil, self.air, rear=self.rear).solve(self.f[idx], vg=self.vg).u_mouth
                err = max(err, float(np.max(np.abs(u - self.u_bank[i, j, idx]) / np.abs(self.u_bank[i, j, idx]))))
        return err

    def unit_terms(self, k: int, arrays=_var.EVAL):
        """Igual que ``Units.unit_terms`` con S_D²·Z_caja en lugar de la radiación de la cara trasera."""
        w = 2 * np.pi * self.f[k]
        rho = self.air.rho
        z_front = rho * self.air.c * self.sd * baffled_piston_normalized(np.array([w / self.air.c * self.a]))[0]
        z_rear = self.sd**2 * complex(self.rear.acoustic_impedance(np.array([w]), self.air, self.a)[0])
        sel = self.ts[arrays]
        zt = np.empty(sel.shape, complex)
        b = np.empty(sel.shape, complex)
        for i in range(sel.shape[0]):
            for j, ts in enumerate(sel[i]):
                ze = complex(self.coil.blocked_impedance(np.array([w]), ts.re)[0])
                m = ts.mms - 2 * 8 * rho * self.a**3 / 3
                zt[i, j] = ts.rms + 1j * w * m + 1 / (1j * w * ts.cms) + z_front + z_rear + ts.bl**2 / ze
                b[i, j] = ts.bl / ze
        return zt, b


def unidad(units, rear, f_dense: np.ndarray) -> dict:
    """Unidad nominal con la carga trasera ``rear``: alineación y respuesta en las bandas del banco."""
    ts, air = units.nominal, units.air
    mmd = ts.mms - 2 * 8 * air.rho * ts.radius**3 / 3
    al = equivalent_alignment(ts.re, ts.bl, mmd, ts.cms, ts.rms, ts.sd, rear, BaffledPiston(), air)
    r = LoudspeakerSystem(ts, units.coil, air, rear=rear).solve(units.f, vg=units.vg)
    rd = LoudspeakerSystem(ts, units.coil, air, rear=rear).solve(f_dense, vg=units.vg)
    x = r.excursion_peak
    return {"fc_hz": al.fc, "qtc": al.qtc, "qec": al.qec, "qmc": al.qmc, "rizado_db": ripple_db(al.qtc),
            "spl_1m_db": r.spl_axis().tolist(), "excursion_pico_mm": (1e3 * x).tolist(),
            "tension_en_xmax_v": (units.vg * XMAX_M / x).tolist(),
            "denso": {"spl_1m_db": rd.spl_axis().tolist(), "excursion_pico_mm": (1e3 * rd.excursion_peak).tolist()}}


def matriz(abf: Path, units_bank_path: Path, rear, cfg: dict, md, steering, label: str) -> list[dict]:
    """PM robusto (método publicado) rediseñado con el banco ``units_bank_path``, en las 16 bandas, al frente y
    hacia φ = 40°: contraste, excursión, tensión pedida y cambio con acoplamiento de la cara delantera (c = 1)."""
    units = _var.Units(units_bank_path) if rear is None else BoxUnits(units_bank_path, rear)
    faces = 2 if rear is None else 1
    pos = None
    filas = []
    for k, f in enumerate(units.f):
        m = md.Matriz({**cfg, "f_Hz": float(f), "banco": str(units_bank_path)}, abf / "examples")
        pos = m.pos
        us = np.stack([steering.direction(*_mat.DIRECCIONES_BANDAS[n]) for n in _mat.DIRECCIONES_BANDAS])
        q = np.stack([m.design(u)[0] for u in us])
        V = q * units.vg / units.u_nominal[k]
        bright, dark = _mat.masks(m.ev, us, cfg["evaluacion"], steering.angle_between_deg)
        w = 2 * np.pi * f
        Zmut = _var.mutual_matrix(float(f), pos, units.a, units.air)
        ac0, x0, l0 = _mat.metrics(_mat.transfer(units, k, Zmut, 0), V, m.H_ev, bright, dark, w, units.sd)
        ac1, x1, _ = _mat.metrics(_mat.transfer(units, k, Zmut, faces), V, m.H_ev, bright, dark, w, units.sd)
        for j, name in enumerate(_mat.DIRECCIONES_BANDAS):
            filas.append({
                "caso": label, "direccion": name, "f_hz": float(f),
                "AC_dB": _mat._pct(ac0[:, j]), "excursion_max_unidad_m": _mat._pct(x0[:, j]),
                "nivel_brillante_pa": _mat._pct(l0[:, j]),
                # modelo lineal: el filtro escalado hasta que la unidad con más excursión llega a Xmax
                "nivel_max_antes_de_xmax_db_spl": _mat._pct(20 * np.log10(XMAX_M * l0[:, j] / x0[:, j] / 20e-6)),
                "tension_max_unidad_v": float(np.abs(V[j]).max()),
                "caras_acopladas": faces,
                "cambio_acoplamiento": {
                    "delta_AC_p50_dB": float(np.median(ac1[:, j]) - np.median(ac0[:, j])),
                    "cambio_rel_excursion_p95": float(np.percentile(x1[:, j], 95) / np.percentile(x0[:, j], 95) - 1),
                    "max_abs_delta_AC_por_arreglo_dB": float(np.max(np.abs(ac1[:, j] - ac0[:, j])))}})
    return filas


def main(argv: list[str], profundidades=PROFUNDIDADES_M, casos=CASOS_MATRIZ_M, n_arrays: int | None = None) -> dict:
    if not argv:
        raise SystemExit(__doc__)
    abf = Path(argv[0]).resolve()
    sys.path.insert(0, str(abf / "src"))
    from acoustic_beamforming import steering

    md = _load(abf / "experiments" / "matriz_direccion.py", "matriz_direccion")
    cfg = json.loads((abf / "examples" / "matriz_8x8.json").read_text(encoding="utf-8"))
    bank_path = (abf / "examples" / cfg["banco"]).resolve()
    units = _var.Units(bank_path)
    air, ts = units.air, units.nominal
    f_dense = np.geomspace(50, 4000, 200)
    result = {
        "supuestos": ["caja rectangular rígida por unidad (sin acoplamiento trasero entre unidades), pistón cuadrado "
                      "equivalente centrado; impedancia por la ec. 7.12 de Beranek y Mellow (2012)",
                      "cara delantera en pantalla infinita con radiación exacta, como el banco publicado",
                      f"lado interior {LADO_M * 1e3:.0f} mm = separación de la matriz (cota superior, paredes de "
                      "espesor nulo)",
                      f"forro: {FORRO_ESPESOR_M * 1e3:.1f} mm en la pared trasera, Rf·d = 3ρ0c (valores del libro, "
                      "no de un material medido)",
                      "TS nominales y σ del banco pc68_sigma_bl_306_n64.npz; bobina LR2 igual en todas las unidades",
                      "Xmax = 2,0 mm (ficha del fabricante)", "simulación: no hay matriz construida ni medida"],
        "banco_referencia_sha256": md.sha256(bank_path),
        "f_bandas_hz": units.f.tolist(), "f_denso_hz": f_dense.tolist(),
        "vas_l": ts.vas(air.rho, air.c) * 1e3, "fs_hz": ts.fs, "qts": ts.qts,
        "referencia_pantalla": unidad(units, BaffledPiston(), f_dense),
    }

    filas = []
    for lado in (LADO_M, LADO_SENSIBILIDAD_M):
        for prof in profundidades:
            for forro in (False, True):
                if forro and prof <= FORRO_ESPESOR_M + 0.005:
                    continue
                b = caja(lado, prof, forro, air)
                fila = {"lado_m": lado, "profundidad_m": prof, "forro": forro, "volumen_aire_l": b.air_volume * 1e3,
                        "volumen_aparente_l": b.apparent_volume(air) * 1e3,
                        "primer_modo_axial_hz": air.c / (2 * b.lz),
                        "limite_modelo_concentrado_hz": b.lumped_max_frequency(air)}
                fila.update(unidad(units, b, f_dense) if lado == LADO_M else
                            {k: v for k, v in unidad(units, b, f_dense).items() if k in ("fc_hz", "qtc", "rizado_db")})
                filas.append(fila)
    result["unidad"] = filas

    if casos:
        n = units.u_bank.shape[0] if n_arrays is None else n_arrays
        if n != units.u_bank.shape[0]:
            raise ValueError("la evaluación en la matriz usa todos los arreglos del banco")
        meta = units.meta
        with tempfile.TemporaryDirectory() as tmp:
            filas_m = matriz(abf, bank_path, None, cfg, md, steering, "pantalla (banco publicado, 2 caras)")
            recon = {}
            for prof in casos:
                b = caja(LADO_M, prof, True, air)
                bank = generate_source_bank(ts, units.coil, air, units.f, n, units.u_bank.shape[1],
                                            meta["sigma_rel"], meta["seed"], vg=units.vg, rear=b,
                                            notes=f"caja cerrada {LADO_M * 1e3:.0f}×{LADO_M * 1e3:.0f}×{prof * 1e3:.0f} mm "
                                                  "con forro (experiments/caja_cerrada.py)")
                path = Path(tmp) / f"caja_{prof * 1e3:.0f}mm.npz"
                bank.save(path)
                recon[f"{prof * 1e3:.0f}mm"] = BoxUnits(path, b).check_reconstruction(arrays=slice(_var.EVAL.start, _var.EVAL.start + 2))
                filas_m += matriz(abf, path, b, cfg, md, steering, f"caja {prof * 1e3:.0f} mm con forro (1 cara)")
        publicado = json.loads((Path(__file__).parents[1] / "docs" / "resultados" / "acoplamiento_matriz.json")
                               .read_text(encoding="utf-8"))["bandas"]["filas"]
        ref = {(r["nombre"], r["f_hz"]): r["sin_acoplamiento"]["AC_dB"]["p50"] for r in publicado}
        dif_ref = max(abs(r["AC_dB"]["p50"] - ref[(r["direccion"], r["f_hz"])]) for r in filas_m
                      if r["caras_acopladas"] == 2)
        result["matriz"] = {"filas": filas_m, "reconstruccion_error_rel_max": recon,
                            "max_abs_dif_referencia_vs_acoplamiento_matriz_dB": dif_ref,
                            "caja": {"lado_m": LADO_M, "forro": asdict(Lining(FORRO_ESPESOR_M, 3 * air.z0))}}
    if len(argv) > 1:
        Path(argv[1]).write_text(json.dumps(result, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    r = main(sys.argv[1:])
    print(json.dumps({"fs": r["fs_hz"], "qts": r["qts"], "vas_l": r["vas_l"],
                      "unidad": [{k: f[k] for k in ("lado_m", "profundidad_m", "forro", "volumen_aire_l", "fc_hz", "qtc",
                                                     "rizado_db")} for f in r["unidad"]]}, indent=1, ensure_ascii=False))
