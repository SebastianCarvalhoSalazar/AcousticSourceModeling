import numpy as np

from acoustic_source_modeling.models.transducer import LR2, TSParameters
from acoustic_source_modeling.simulation.montecarlo import LEGACY_SIGMA_REL, sample_ts
from acoustic_source_modeling.validation.fitting import fit_free_air, free_air_impedance

NOM = TSParameters(re=4.7, bl=2.5, mms=2.2e-3, cms=0.86e-3, rms=0.55, sd=0.00212, le=6e-5)


def test_montecarlo_reproducible_and_unbiased():
    s1 = sample_ts(NOM, LEGACY_SIGMA_REL, 4000, np.random.default_rng(1))
    s2 = sample_ts(NOM, LEGACY_SIGMA_REL, 4000, np.random.default_rng(1))
    assert [p.bl for p in s1.params] == [p.bl for p in s2.params]
    bl = np.array([p.bl for p in s1.params]) / NOM.bl
    assert abs(bl.mean() - 1) < 0.02 and abs(bl.std() - 0.306) < 0.02
    assert all(p.bl > 0 for p in s1.params)
    assert np.array([p.sd for p in s1.params]).std() == 0  # Sd no se varía


def test_fit_recovers_synthetic_lr2():
    f = np.geomspace(10, 20000, 400)
    coil = LR2(l1=6e-5, l2=1.2e-4, r2=5.0)
    rng = np.random.default_rng(0)
    z = free_air_impedance(NOM, coil, 2 * np.pi * f) * (1 + 1e-3 * rng.standard_normal(f.size))
    start = TSParameters(re=3.8, bl=NOM.bl, mms=2.0e-3, cms=1.0e-3, rms=0.5, sd=NOM.sd, le=3e-4)
    r = fit_free_air(f, z, start, "lr2")
    assert r.success
    for k in ("re", "mms", "cms", "rms"):
        assert np.isclose(getattr(r.ts, k), getattr(NOM, k), rtol=0.01), k
    assert np.isclose(r.coil.r2, 5.0, rtol=0.05)


def test_fit_with_fixed_re_keeps_re():
    f = np.geomspace(10, 20000, 400)
    coil = LR2(l1=6e-5, l2=1.2e-4, r2=5.0)
    z = free_air_impedance(NOM, coil, 2 * np.pi * f)
    start = TSParameters(re=NOM.re, bl=NOM.bl, mms=2.0e-3, cms=1.0e-3, rms=0.5, sd=NOM.sd, le=3e-4)
    r = fit_free_air(f, z, start, "lr2", fix_re=True)
    assert r.success and r.ts.re == NOM.re
    for k in ("mms", "cms", "rms"):
        assert np.isclose(getattr(r.ts, k), getattr(NOM, k), rtol=0.01), k
