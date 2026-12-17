"""Cargadores de mediciones.

Formato REW exportado (``legacy/validacion_ver10_2020/ZE_*.txt``): tres columnas
frecuencia [Hz], |Z| [Ω], fase [°], separadas por espacios, sin encabezado.

Formato ZMA (paquetes de datos de Dayton Audio, exportados por DATS): las mismas tres columnas,
separadas por tabuladores, con fin de línea CRLF y líneas de comentario que empiezan por ``*``.
``legacy/validacion_ver10_2020/PC68-4_dats.txt`` es un ZMA (idéntico a ``ZMA/PC68-4.zma`` del
paquete oficial; ver ``docs/datos.md``).

Tubo de 1,03 m (``source_data.mat``, ``measured_data.mat``, MATLAB 5.0, 17-oct-2019): vectores
1×3200 en f = 1..3200 Hz, resolución 1 Hz. Según el enunciado del curso ("Proyecto Final - V2"):
``Ps`` (fuerza de la fuente) y ``Zs`` (impedancia acústica de la fuente) caracterizan un driver
de compresión SAMMI NSU-50N, medidos en tubo de impedancia por función de transferencia con
múltiples micrófonos; ``p_mouth`` es la presión dentro del tubo, 30 mm antes de la boca
(micrófono de 1/4"), y ``p_farfield`` la presión axial a 0,5 m en cámara anecoica (1/2").
Que ``p_mouth`` y ``p_farfield`` sean autoespectros |p|² lo dice el comentario del script de
2020; su calibración absoluta no está documentada.

Los lectores de formato (``load_rew_impedance``, ``parse_zma``, ``load_zma``) sirven para cualquier
archivo. Las funciones de las mediciones de la tesis (``pc68_*``, ``tube_103``) leen
``legacy/validacion_ver10_2020`` de un clon del repositorio: esos datos no van en el paquete
instalado. Aceptan ``root`` para indicar esa carpeta; por defecto usan la del repositorio.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.io import loadmat

REPO_ROOT = Path(__file__).resolve().parents[3]
LEGACY_MEASUREMENTS = REPO_ROOT / "legacy" / "validacion_ver10_2020"


def _mediciones(root: str | Path | None) -> Path:
    """Carpeta de las mediciones de la tesis, con un error claro si no está disponible."""
    carpeta = LEGACY_MEASUREMENTS if root is None else Path(root)
    if not carpeta.is_dir():
        raise FileNotFoundError(
            f"no se encuentran las mediciones de la tesis en {carpeta}. No vienen en el paquete "
            "instalado: clone https://github.com/SebastianCarvalhoSalazar/AcousticSourceModeling y "
            "pase root=<clon>/legacy/validacion_ver10_2020, o instale el clon en modo editable."
        )
    return carpeta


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


def pc68_dayton_zma(root: str | Path | None = None) -> ImpedanceMeasurement:
    """Impedancia del PC68-4 medida por Dayton Audio (DATS, aire libre, 0,280 Vrms)."""
    return load_zma(_mediciones(root) / "PC68-4_dats.txt")


def pc68_free_air(root: str | Path | None = None) -> ImpedanceMeasurement:
    return load_rew_impedance(_mediciones(root) / "ZE_Aire_Libre_5gr.txt")


def pc68_tube_206(root: str | Path | None = None) -> ImpedanceMeasurement:
    return load_rew_impedance(_mediciones(root) / "ZE_Tubo_20.6CM.txt")


@dataclass(frozen=True)
class TubeMeasurement:
    """Fuente de Thévenin (ps, zs) y presiones medidas |p| (raíz del autoespectro).

    ``p_mouth``: micrófono interior, 30 mm antes de la boca (no en el plano de la boca).
    """

    f: NDArray[np.float64]
    ps: NDArray[np.complex128]
    zs: NDArray[np.complex128]
    p_mouth: NDArray[np.float64]
    p_far: NDArray[np.float64]


def tube_103(root: str | Path | None = None) -> TubeMeasurement:
    carpeta = _mediciones(root)
    src = loadmat(carpeta / "source_data.mat")
    meas = loadmat(carpeta / "measured_data.mat")
    ps, zs = src["Ps"].ravel(), src["Zs"].ravel()
    pm, pf = meas["p_mouth"].ravel(), meas["p_farfield"].ravel()
    if not (ps.shape == zs.shape == pm.shape == pf.shape == (3200,)):
        raise ValueError("se esperaban vectores de 3200 puntos")
    if np.any(pm < 0) or np.any(pf < 0):
        raise ValueError("un autoespectro no puede ser negativo")
    return TubeMeasurement(np.arange(1.0, 3201.0), ps.astype(complex), zs.astype(complex),
                           np.sqrt(pm), np.sqrt(pf))
