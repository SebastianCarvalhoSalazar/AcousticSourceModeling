"""Lectores de archivos de medición. Cada función recibe la ruta del archivo; no hay carpetas por defecto.

Formatos:

- **REW, texto de impedancia** (``load_rew_impedance``): tres columnas separadas por espacios,
  frecuencia [Hz], |Z| [Ω] y fase [°], sin encabezado. Es lo que exporta REW como texto de impedancia.
- **ZMA** (``load_zma``, ``parse_zma``): las mismas tres columnas, separadas por espacios o tabuladores;
  se ignoran las líneas vacías y las de comentario que empiezan por ``*``. Es el formato de DATS y de
  los paquetes de datos de fabricantes como Dayton Audio. Se lee en latin-1.
- **Medición en tubo, MATLAB** (``load_tube_measurement``): dos archivos ``.mat`` (versión 5, legibles con
  ``scipy.io.loadmat``). El de la fuente tiene ``Ps`` (fuerza de la fuente) y ``Zs`` (impedancia acústica
  de la fuente), complejos; el de la medición, ``p_mouth`` y ``p_farfield``, autoespectros |p|² no
  negativos. Todos con el mismo número de puntos. Los archivos no guardan la frecuencia: se pasa la
  primera y el paso.

Las mediciones de la tesis (``legacy/validacion_ver10_2020`` del repositorio, descritas en ``docs/datos.md``)
no forman parte del paquete; ``experiments/datos_tesis.py`` las lee con estas funciones.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.io import loadmat


@dataclass(frozen=True)
class ImpedanceMeasurement:
    f: NDArray[np.float64]
    z: NDArray[np.complex128]
    source: str

    def band(self, fmin: float, fmax: float) -> "ImpedanceMeasurement":
        m = (self.f >= fmin) & (self.f <= fmax)
        return ImpedanceMeasurement(self.f[m], self.z[m], self.source)

    def decimate_log(self, n: int) -> "ImpedanceMeasurement":
        """Submuestreo aproximadamente logarítmico (n puntos), para ajustes."""
        target = np.geomspace(self.f[0], self.f[-1], n)
        idx = np.unique(np.searchsorted(self.f, target).clip(0, len(self.f) - 1))
        return ImpedanceMeasurement(self.f[idx], self.z[idx], self.source)


def load_rew_impedance(path: str | Path) -> ImpedanceMeasurement:
    path = Path(path)
    d = np.loadtxt(path)
    if d.ndim != 2 or d.shape[1] < 3:
        raise ValueError(f"{path}: se esperaban 3 columnas (f, |Z|, fase°)")
    z = d[:, 1] * np.exp(1j * np.deg2rad(d[:, 2]))
    return ImpedanceMeasurement(d[:, 0], z, path.name)


def parse_zma(text: str, source: str) -> ImpedanceMeasurement:
    """Lee un ZMA: f [Hz], |Z| [Ω], fase [°]; ignora líneas vacías y comentarios ``*``."""
    rows = []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("*"):
            continue
        parts = line.split()
        if len(parts) < 3:
            raise ValueError(f"{source}: línea con menos de 3 columnas: {line!r}")
        rows.append([float(x) for x in parts[:3]])
    d = np.asarray(rows)
    if d.size == 0:
        raise ValueError(f"{source}: sin datos")
    if np.any(np.diff(d[:, 0]) <= 0) or np.any(d[:, 1] <= 0):
        raise ValueError(f"{source}: frecuencias no crecientes o |Z| no positivo")
    return ImpedanceMeasurement(d[:, 0], d[:, 1] * np.exp(1j * np.deg2rad(d[:, 2])), source)


def load_zma(path: str | Path) -> ImpedanceMeasurement:
    path = Path(path)
    return parse_zma(path.read_text(encoding="latin-1"), path.name)


@dataclass(frozen=True)
class TubeMeasurement:
    """Fuente de Thévenin (ps, zs) y presiones medidas |p| (raíz del autoespectro).

    ``p_mouth``: micrófono cerca de la boca del tubo; ``p_far``: campo lejano. Dónde estaba cada
    micrófono depende de la medición (para la de la tesis, ``docs/datos.md``).
    """

    f: NDArray[np.float64]
    ps: NDArray[np.complex128]
    zs: NDArray[np.complex128]
    p_mouth: NDArray[np.float64]
    p_far: NDArray[np.float64]


def load_tube_measurement(source_path: str | Path, measured_path: str | Path,
                          f0: float = 1.0, df: float = 1.0) -> TubeMeasurement:
    """Lee una medición en tubo de dos archivos MATLAB (formato descrito arriba).

    ``f0`` y ``df`` [Hz] dan la rejilla de frecuencias f = f0 + k·df, k = 0..N-1, que los ``.mat`` no guardan.
    Devuelve |p| como la raíz de los autoespectros.
    """
    if f0 <= 0 or df <= 0:
        raise ValueError("f0 y df deben ser positivos")
    src, meas = loadmat(Path(source_path)), loadmat(Path(measured_path))
    faltan = [f"{Path(source_path).name}:{k}" for k in ("Ps", "Zs") if k not in src]
    faltan += [f"{Path(measured_path).name}:{k}" for k in ("p_mouth", "p_farfield") if k not in meas]
    if faltan:
        raise ValueError(f"faltan variables: {', '.join(faltan)}")
    ps, zs = src["Ps"].ravel(), src["Zs"].ravel()
    pm, pf = meas["p_mouth"].ravel(), meas["p_farfield"].ravel()
    if ps.size == 0 or not (ps.shape == zs.shape == pm.shape == pf.shape):
        raise ValueError(f"Ps, Zs, p_mouth y p_farfield deben tener el mismo número de puntos "
                         f"({ps.size}, {zs.size}, {pm.size}, {pf.size})")
    if np.iscomplexobj(pm) or np.iscomplexobj(pf) or np.any(pm < 0) or np.any(pf < 0):
        raise ValueError("p_mouth y p_farfield deben ser autoespectros reales no negativos")
    return TubeMeasurement(f0 + df * np.arange(ps.size), ps.astype(complex), zs.astype(complex),
                           np.sqrt(pm), np.sqrt(pf))
