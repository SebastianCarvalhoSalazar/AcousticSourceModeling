"""Cargadores de las mediciones de la tesis: carpeta explícita y error claro sin el repositorio.

Los datos de ``legacy/validacion_ver10_2020`` no van en el paquete instalado; estas pruebas
fijan que ``root`` lee lo mismo que la carpeta por defecto y que, sin datos, el error dice qué hacer.
"""

import numpy as np
import pytest

from acoustic_source_modeling.data import loaders
from acoustic_source_modeling.data.loaders import pc68_dayton_zma, pc68_free_air, pc68_tube_206, tube_103

FUNCIONES = [pc68_dayton_zma, pc68_free_air, pc68_tube_206, tube_103]


@pytest.mark.parametrize("fn", [pc68_dayton_zma, pc68_free_air, pc68_tube_206])
def test_explicit_root_reads_the_same_impedance(fn):
    a, b = fn(), fn(root=loaders.LEGACY_MEASUREMENTS)
    assert np.array_equal(a.f, b.f) and np.array_equal(a.z, b.z) and a.source == b.source


def test_explicit_root_reads_the_same_tube():
    a, b = tube_103(), tube_103(root=str(loaders.LEGACY_MEASUREMENTS))
    for campo in ("f", "ps", "zs", "p_mouth", "p_far"):
        assert np.array_equal(getattr(a, campo), getattr(b, campo))


@pytest.mark.parametrize("fn", FUNCIONES)
def test_missing_root_gives_actionable_error(fn, tmp_path):
    with pytest.raises(FileNotFoundError, match="root="):
        fn(root=tmp_path / "no_existe")


@pytest.mark.parametrize("fn", FUNCIONES)
def test_installed_package_without_repository_data(fn, tmp_path, monkeypatch):
    # Instalado desde un wheel, la carpeta por defecto no existe: el error debe decir cómo obtenerla.
    monkeypatch.setattr(loaders, "LEGACY_MEASUREMENTS", tmp_path / "site-packages" / "legacy")
    with pytest.raises(FileNotFoundError, match="No vienen en el paquete instalado"):
        fn()
