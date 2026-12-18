"""Mediciones de la tesis (``legacy/validacion_ver10_2020``), leídas con los lectores del paquete.

Este módulo es del repositorio, no del paquete: las mediciones no se distribuyen con
``acoustic-source-modeling``. Lo usan los experimentos y las pruebas. Procedencia y unidades de cada
archivo: ``docs/datos.md``.

- ``ZE_Aire_Libre_5gr.txt`` y ``ZE_Tubo_20.6CM.txt``: impedancia del Dayton PC68-4 medida con REW
  (texto de tres columnas).
- ``PC68-4_dats.txt``: ZMA de Dayton Audio (DATS), idéntico a ``ZMA/PC68-4.zma`` del paquete oficial.
- ``source_data.mat`` y ``measured_data.mat`` (MATLAB 5.0, 17-oct-2019): tubo de 1,03 m, vectores
  1×3200 en f = 1..3200 Hz, resolución 1 Hz. Según el enunciado del curso ("Proyecto Final - V2"),
  ``Ps`` y ``Zs`` caracterizan un driver de compresión SAMMI NSU-50N, medidos en tubo de impedancia
  por función de transferencia con múltiples micrófonos; ``p_mouth`` es la presión dentro del tubo,
  30 mm antes de la boca (micrófono de 1/4"), y ``p_farfield`` la presión axial a 0,5 m en cámara
  anecoica (1/2"). Que sean autoespectros |p|² lo dice el comentario del script de 2020; su
  calibración absoluta no está documentada.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from acoustic_source_modeling.data.loaders import (  # noqa: E402
    ImpedanceMeasurement,
    TubeMeasurement,
    load_rew_impedance,
    load_tube_measurement,
    load_zma,
)

MEDICIONES = ROOT / "legacy" / "validacion_ver10_2020"


def pc68_free_air() -> ImpedanceMeasurement:
    """PC68-4 al aire libre, con masa añadida de 5 g en la medición del proyecto (REW)."""
    return load_rew_impedance(MEDICIONES / "ZE_Aire_Libre_5gr.txt")


def pc68_tube_206() -> ImpedanceMeasurement:
    """PC68-4 con el tubo de 20,6 cm en la cara delantera (REW)."""
    return load_rew_impedance(MEDICIONES / "ZE_Tubo_20.6CM.txt")


def pc68_dayton_zma() -> ImpedanceMeasurement:
    """Impedancia del PC68-4 medida por Dayton Audio (DATS, aire libre, 0,280 Vrms)."""
    return load_zma(MEDICIONES / "PC68-4_dats.txt")


def tube_103() -> TubeMeasurement:
    """Tubo de 1,03 m: 3200 puntos, f = 1..3200 Hz."""
    m = load_tube_measurement(MEDICIONES / "source_data.mat", MEDICIONES / "measured_data.mat", f0=1.0, df=1.0)
    if m.f.size != 3200:
        raise ValueError(f"se esperaban 3200 puntos en la medición del tubo de 1,03 m, hay {m.f.size}")
    return m
