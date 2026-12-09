# AcousticSourceModeling

DOI: 10.13140/RG.2.2.25151.74407

In line array systems, it is assumed that all sources are equal to guarantee a correct performance in the sound radiation of these, however, in practice this does not happen, since some components of the sources, which are characterized as Thiele Small parameters are rarely equal despite being of the same model, making the performance of a line array affected. The present project aimed to evaluate the effects of varying Thiele Small parameters in line arrays with and without a coupled transmission line. For this purpose, an analytical model of the acoustic source with a coupled transmission line waveguide based on Thiele Small parameters was developed and a methodology for the random variation of these parameters based on real statistics was implemented. 

<img src="https://raw.githubusercontent.com/SebastianCarvalhoSalazar/AcousticSourceModeling/master/Assets/AcousticField.gif" width="80%"></img>

## Citation

S. Carvalho Salazar and F. Carvajal Sánchez, *Evaluación del efecto de la variabilidad de los parámetros Thiele Small en un arreglo lineal de altavoces a través de un modelo analítico de fuente acústica*, undergraduate thesis (sound engineering), 2020. DOI: [10.13140/RG.2.2.25151.74407](https://doi.org/10.13140/RG.2.2.25151.74407). The thesis PDF is intentionally not stored in this repository.

## Legacy code

The original MATLAB code (2019–2020), measurement data and an independent validation report (2026) are archived in [`legacy/`](legacy/README.md). See [`legacy/validacion_2026/VALIDACION.md`](legacy/validacion_2026/VALIDACION.md) for known implementation issues before reusing results.

## Python package (in progress)

`src/acoustic_source_modeling/` is a new implementation, not a line-by-line translation. Its physics is checked against the literature and against measurements.

```bash
python -m pip install -e ".[dev]"
python -m pytest -q                       # 66 tests, < 10 s
python experiments/validacion_pc68.py     # regenerates docs/resultados/
python experiments/validacion_tubo_103.py # 1.03 m tube validation
```

```python
from acoustic_source_modeling.models.source import LoudspeakerSystem
from acoustic_source_modeling.models.transducer import TSParameters, IdealInductor
from acoustic_source_modeling.physics.air import AirProperties

ts = TSParameters(re=3.4, bl=1.93, mms=1.43e-3, cms=907.7e-6, rms=0.4282, sd=15.2e-4, le=0.02e-3)
r = LoudspeakerSystem(ts, IdealInductor(ts.le), AirProperties.from_temperature(20)).solve([1000.0])
print(r.spl_axis())   # ≈ 84.4 dB at 2.83 V / 1 m (datasheet: 83.9 ± 1 dB)
```

Key results so far:

- **Traceability**: the legacy mode reproduces the 2020 MATLAB model to a relative error of about 1e-15 (`tests/test_legacy_golden.py`).
- **Voice-coil losses (LR2)**: they cut the high-frequency impedance error of the 2020 model from 12.8 Ω to 0.43 Ω. This was measured on data not used for fitting.
- **Thermoviscous tube model (Zwikker–Kosten)**: it predicts the measured quarter-wave tube resonance within 0.3–0.7 % (tube length 20.6–20.7 cm). An open discrepancy in low-frequency loading is documented as blocker B1.
- **Array design chain with AcousticBeamforming**: `python -m acoustic_source_modeling.simulation.bank_builder config.json` fits the model to a measured impedance and writes a Monte Carlo source bank. The provenance of Bl and of the spreads is mandatory in the config. AcousticBeamforming then designs per-driver voltage filters and reports the expected contrast, level, voltage and excursion on simulated arrays not used in the design (see [`docs/integracion.md`](docs/integracion.md)).
- **1.03 m tube driven by a measured Thévenin source** (compression driver, anechoic, unflanged; setup from the original course assignment): with the in-tube microphone at its documented position (30 mm inside the mouth, not at the mouth plane as the 2020 script assumed), the spectral-shape error in the source's trusted band drops from 3.86 to 2.19 dB. The 19 resonances are predicted 0.58 % low on average. Absolute levels are not validated: the two microphones disagree by a nearly flat ~17 dB relative to any acoustic model, which points to calibration (blocker B8).

Documentation (in Spanish; index and traceability matrix in [`docs/README.md`](docs/README.md)):

- [`docs/auditoria.md`](docs/auditoria.md): scientific audit, equation traceability, blockers.
- [`docs/arquitectura.md`](docs/arquitectura.md): architecture decisions, work plan, integration contract.
- [`docs/fisica.md`](docs/fisica.md): equations, validity ranges and tests.
- [`docs/datos.md`](docs/datos.md): data provenance.
- [`docs/referencias.md`](docs/referencias.md): bibliography with verification status.
- [`docs/integracion.md`](docs/integracion.md): source-bank contract with [AcousticBeamforming](https://github.com/SebastianCarvalhoSalazar/AcousticBeamforming), which uses these loudspeaker models to study how Thiele–Small variability degrades acoustic contrast (`experiments/banco_fuentes.py` writes the banks).
