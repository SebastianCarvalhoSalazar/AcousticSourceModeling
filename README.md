# AcousticSourceModeling

DOI: 10.13140/RG.2.2.25151.74407

In line array systems, it is assumed that all sources are equal to guarantee a correct performance in the sound radiation of these, however, in practice this does not happen, since some components of the sources, which are characterized as Thiele Small parameters are rarely equal despite being of the same model, making the performance of a line array affected. The present project aimed to evaluate the effects of varying Thiele Small parameters in line arrays with and without a coupled transmission line. For this purpose, an analytical model of the acoustic source with a coupled transmission line waveguide based on Thiele Small parameters was developed and a methodology for the random variation of these parameters based on real statistics was implemented. 

<img src="https://raw.githubusercontent.com/SebastianCarvalhoSalazar/AcousticSourceModeling/master/Assets/AcousticField.gif" width="80%" alt="Animated sound field of a line array from the original study">

*Sound field of a line array, from the original degree project (2020; its MATLAB code is archived in `legacy/`).*

<!-- ecosystem:start (identical in AcousticSourceModeling, AcousticBeamforming and ElectroacousticSimulator) -->
## Ecosystem

Three repositories form one electroacoustic simulation chain. Each can be used on its own; the arrows show what flows between them.

```mermaid
flowchart LR
  ASM["<b>AcousticSourceModeling</b><br/>loudspeaker and duct physics,<br/>validated against measurements"]
  ABF["<b>AcousticBeamforming</b><br/>sound-zone filter design,<br/>robust to unit-to-unit variability"]
  SIM["<b>ElectroacousticSimulator</b><br/>interactive web app<br/>and MCP server for agents"]
  ASM -- "source bank file (.npz v1)" --> ABF
  ASM -- "Python API" --> SIM
  ABF -- "Python API" --> SIM
```

| Repository | Role | Depends on |
|---|---|---|
| [AcousticSourceModeling](https://github.com/SebastianCarvalhoSalazar/AcousticSourceModeling) | Physics: Thiele–Small loudspeaker with LR2 voice coil, piston radiation, lossy ducts (Zwikker–Kosten), Thévenin sources, Monte Carlo source banks | NumPy, SciPy |
| [AcousticBeamforming](https://github.com/SebastianCarvalhoSalazar/AcousticBeamforming) | Array processing: pressure matching (robust, Tikhonov, `pinv`), acoustic contrast control, array design tool, implementable FIR filters, steerable 8 × 8 planar matrix | NumPy, SciPy; reads source banks written by AcousticSourceModeling (file contract, no import) |
| [ElectroacousticSimulator](https://github.com/SebastianCarvalhoSalazar/ElectroacousticSimulator) | Visualizer and MCP server: runs both packages, plots their results next to the measurements and exposes the same simulations as MCP tools for agents | both packages; optional extras: Streamlit and Plotly (`[app]`), MCP Python SDK (`[mcp]`) |

The source-bank contract is specified in `docs/integracion.md`, identical in AcousticSourceModeling and AcousticBeamforming.
<!-- ecosystem:end -->

## Citation

S. Carvalho Salazar and F. Carvajal Sánchez, *Evaluación del efecto de la variabilidad de los parámetros Thiele Small en un arreglo lineal de altavoces a través de un modelo analítico de fuente acústica*, undergraduate thesis (sound engineering), 2020. DOI: [10.13140/RG.2.2.25151.74407](https://doi.org/10.13140/RG.2.2.25151.74407). The thesis PDF is intentionally not stored in this repository.

## Legacy code

The original MATLAB code (2019–2020), measurement data and an independent validation report (2026) are archived in [`legacy/`](https://github.com/SebastianCarvalhoSalazar/AcousticSourceModeling/blob/master/legacy/README.md). See [`legacy/validacion_2026/VALIDACION.md`](https://github.com/SebastianCarvalhoSalazar/AcousticSourceModeling/blob/master/legacy/validacion_2026/VALIDACION.md) for known implementation issues before reusing results.

## Python package

`src/acoustic_source_modeling/` is a new implementation, not a line-by-line translation. Its physics is checked against the literature and against measurements.

From PyPI: `python -m pip install acoustic-source-modeling` (add `[plot]` for figures). The package holds the models and the file readers; the measurements, experiments and documentation stay in this repository, so clone it to rerun them. Release steps: [`docs/publicacion.md`](https://github.com/SebastianCarvalhoSalazar/AcousticSourceModeling/blob/master/docs/publicacion.md).

```bash
python -m pip install -e ".[dev]"
python -m pytest -q                       # 156 tests, about 2 min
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

`acoustic_source_modeling.data.loaders` reads measurement files from the path you give; it has no default folders:

| Function | Format |
|---|---|
| `load_rew_impedance(path)` | REW impedance text export: frequency [Hz], \|Z\| [Ω], phase [°], whitespace-separated, no header |
| `load_zma(path)`, `parse_zma(text, source)` | ZMA (DATS, manufacturer data packages): the same three columns, `*` comment lines ignored, latin-1 |
| `load_tube_measurement(source_mat, measured_mat, f0, df)` | Tube measurement in two MATLAB v5 `.mat` files: `Ps`, `Zs` (Thévenin source) and `p_mouth`, `p_farfield` (autospectra \|p\|²); the files store no frequency, so give the first one and the step |

The thesis measurements in `legacy/validacion_ver10_2020/` belong to this repository, not to the package;
`experiments/datos_tesis.py` reads them with these functions for the experiments and tests (provenance in `docs/datos.md`).

## Results

All figures are regenerated by the scripts in `experiments/` (see [`docs/resultados/`](https://github.com/SebastianCarvalhoSalazar/AcousticSourceModeling/tree/master/docs/resultados)).

**Free-air impedance of the Dayton PC68-4.** The 2020 model (ideal inductor, Re = 3.8 Ω) diverges above 2 kHz; the LR2 voice coil fitted to the REW measurement stays close to it up to 20 kHz.

<img src="https://raw.githubusercontent.com/SebastianCarvalhoSalazar/AcousticSourceModeling/master/docs/resultados/pc68_aire_libre.png" width="70%" alt="Measured and modelled free-air impedance of the PC68-4">

**Same driver loaded by a 20.6 cm tube (held-out measurement).** The Zwikker–Kosten tube model predicts the quarter-wave peak near 400 Hz; the low-frequency loading discrepancy is the open blocker B1.

<img src="https://raw.githubusercontent.com/SebastianCarvalhoSalazar/AcousticSourceModeling/master/docs/resultados/pc68_tubo.png" width="70%" alt="Measured and predicted impedance with the 20.6 cm tube">

**1.03 m tube driven by a measured Thévenin source.** Shape agreement inside the source's trusted band (grey); absolute levels are not validated because the microphones have no documented calibration (blocker B8).

<img src="https://raw.githubusercontent.com/SebastianCarvalhoSalazar/AcousticSourceModeling/master/docs/resultados/tubo_103.png" width="70%" alt="Measured and modelled pressure for the 1.03 m tube">

**Published impedances of three Dayton drivers (verification V2).** Thiele–Small model with an ideal inductor and with the LR2 voice coil, fitted to the DATS impedance files Dayton Audio publishes for the PC68-4, PC83-4 and PS95-8, with Bl fixed at the DATS value. The LR2 model meets the 5 % RMS criterion, set before the fit, for all three; the ideal inductor does not. Drawn by `experiments/figuras_v2_v3.py`.

<img src="https://raw.githubusercontent.com/SebastianCarvalhoSalazar/AcousticSourceModeling/master/docs/resultados/v2_impedancias.png" width="100%" alt="Measured and fitted impedance magnitude of three Dayton drivers, with relative error">

**Internal consistency of the thesis spread table (verification V3).** The table that gives σ_Bl = 30.6 % is not consistent with its own Qes spread and mean; the plausible σ_Bl ranges from about 3 % to about 31 % (blocker B2). Drawn by `experiments/figuras_v2_v3.py`.

<img src="https://raw.githubusercontent.com/SebastianCarvalhoSalazar/AcousticSourceModeling/master/docs/resultados/v3_tabla_sigma.png" width="100%" alt="Published versus implied standard deviations, and recomputed versus published means, from the thesis table">

Key results so far:

- **Traceability**: the legacy mode reproduces the 2020 MATLAB model to a relative error of about 1e-15 (`tests/test_legacy_golden.py`).
- **Voice-coil losses (LR2)**: they cut the high-frequency impedance error of the 2020 model from 12.8 Ω to 0.43 Ω. This was measured on data not used for fitting.
- **Thermoviscous tube model (Zwikker–Kosten)**: it predicts the measured quarter-wave tube resonance within 0.3–0.7 % (tube length 20.6–20.7 cm). An open discrepancy in low-frequency loading is documented as blocker B1.
- **Array design chain with AcousticBeamforming**: `python -m acoustic_source_modeling.simulation.bank_builder config.json` fits the model to a measured impedance and writes a Monte Carlo source bank. The provenance of Bl and of the spreads is mandatory in the config. AcousticBeamforming then designs per-driver voltage filters and reports the expected contrast, level, voltage and excursion on simulated arrays not used in the design (see [`docs/integracion.md`](https://github.com/SebastianCarvalhoSalazar/AcousticSourceModeling/blob/master/docs/integracion.md)).
- **1.03 m tube driven by a measured Thévenin source** (compression driver, anechoic, unflanged; setup from the original course assignment): with the in-tube microphone at its documented position (30 mm inside the mouth, not at the mouth plane as the 2020 script assumed), the spectral-shape error in the source's trusted band drops from 3.86 to 2.19 dB. The 19 resonances are predicted 0.58 % low on average. Absolute levels are not validated: the two microphones disagree by a nearly flat ~17 dB relative to any acoustic model, which points to calibration (blocker B8).

Documentation (in Spanish; index and traceability matrix in [`docs/README.md`](https://github.com/SebastianCarvalhoSalazar/AcousticSourceModeling/blob/master/docs/README.md)):

- [`docs/auditoria.md`](https://github.com/SebastianCarvalhoSalazar/AcousticSourceModeling/blob/master/docs/auditoria.md): scientific audit, equation traceability, blockers.
- [`docs/arquitectura.md`](https://github.com/SebastianCarvalhoSalazar/AcousticSourceModeling/blob/master/docs/arquitectura.md): architecture decisions, work plan, integration contract.
- [`docs/fisica.md`](https://github.com/SebastianCarvalhoSalazar/AcousticSourceModeling/blob/master/docs/fisica.md): equations, validity ranges and tests.
- [`docs/datos.md`](https://github.com/SebastianCarvalhoSalazar/AcousticSourceModeling/blob/master/docs/datos.md): data provenance.
- [`docs/referencias.md`](https://github.com/SebastianCarvalhoSalazar/AcousticSourceModeling/blob/master/docs/referencias.md): bibliography with verification status.
- [`docs/integracion.md`](https://github.com/SebastianCarvalhoSalazar/AcousticSourceModeling/blob/master/docs/integracion.md): source-bank contract with [AcousticBeamforming](https://github.com/SebastianCarvalhoSalazar/AcousticBeamforming), which uses these loudspeaker models to study how Thiele–Small variability degrades acoustic contrast (`experiments/banco_fuentes.py` writes the banks).
