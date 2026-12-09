"""Trazabilidad MATLAB ↔ Python: el modo legacy reproduce SrcModeling.m (Octave 8.4).

Las referencias de tests/golden/ se generaron ejecutando legacy/main_final_2020/SrcModeling.m
con los valores del Peerless TA6FD00-04 de Main.m. Python las reproduce por una cascada ABCD
independiente, no por la forma cerrada A11/A21 del código original.
"""

from pathlib import Path

import numpy as np
import pytest

from acoustic_source_modeling.models.source import legacy_system
from acoustic_source_modeling.models.transducer import TSParameters
from acoustic_source_modeling.physics.air import legacy_srcmodeling

GOLDEN = Path(__file__).parent / "golden"
PEERLESS_MAIN = TSParameters(re=3.4, bl=1.93, mms=0.0014, cms=0.9077e-3, rms=0.4282, sd=0.00152,
                             le=0.02e-3, name="Peerless TA6FD00-04 (Main.m)")


@pytest.mark.parametrize("length,tag", [(0.0, "l000"), (0.207, "l207")])
def test_legacy_reproduces_octave(length, tag):
    g = np.loadtxt(GOLDEN / f"legacy_srcmodeling_peerless_{tag}.csv", delimiter=",", comments="#")
    r = legacy_system(PEERLESS_MAIN, legacy_srcmodeling(), length).solve(g[:, 0], vg=2.83)
    ze = g[:, 1] + 1j * g[:, 2]
    um = g[:, 3] + 1j * g[:, 4]
    assert np.max(np.abs(r.ze - ze) / np.abs(ze)) < 1e-12
    assert np.max(np.abs(r.u_mouth - um) / np.abs(um)) < 1e-12
    assert np.max(np.abs(r.spl_axis() - g[:, 5])) < 1e-10
