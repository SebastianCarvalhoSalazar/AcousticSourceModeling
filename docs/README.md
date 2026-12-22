# Documentación de AcousticSourceModeling

| Documento | Contenido |
|---|---|
| [`fisica.md`](fisica.md) | Ecuaciones, rangos de validez y pruebas de cada modelo |
| [`auditoria.md`](auditoria.md) | Auditoría científica: trazabilidad con el código de 2020, correcciones con evidencia, bloqueos B1–B8 |
| [`arquitectura.md`](arquitectura.md) | Decisiones de arquitectura y plan de trabajo con estados y criterios de aceptación |
| [`datos.md`](datos.md) | Procedencia de mediciones, datasheets y salidas de referencia |
| [`plan_datos_externos.md`](plan_datos_externos.md) | Plan y estado de las verificaciones con datos publicados de otros altavoces (catálogo de 2–4", V1–V4) |
| [`plan_acoplamiento_mutuo.md`](plan_acoplamiento_mutuo.md) | Acoplamiento mutuo de radiación entre los altavoces del arreglo: literatura, estimación preliminar, prueba con variación entre unidades en el arreglo lineal y en la matriz 8 × 8, y plan opcional |
| [`caja_cerrada.md`](caja_cerrada.md) | Caja cerrada detrás de cada unidad (Beranek y Mellow 2012, cap. 7): validación contra el libro, respuesta, excursión frente a Xmax y acoplamiento con una cara en la matriz 8 × 8; criterio de diseño propuesto (§7, sin mediciones); volumen sin decidir |
| [`integracion.md`](integracion.md) | Contrato `.npz` con AcousticBeamforming (idéntico en ambos repositorios) |
| [`referencias.md`](referencias.md) | Bibliografía con estado de verificación (idéntico en ambos repositorios) |
| [`publicacion.md`](publicacion.md) | Publicación en PyPI con Trusted Publishing: configuración única y pasos de cada versión |
| [`resultados/`](resultados/) | Salidas de los scripts de `experiments/` (JSON y figuras) |
| [`../legacy/validacion_2026/VALIDACION.md`](../legacy/validacion_2026/VALIDACION.md) | Validación del código MATLAB original en Octave |

## Matriz de trazabilidad

Cada resultado citado en la documentación sale de un archivo generado por un script y está protegido por una prueba.

| Afirmación | Código | Prueba | Resultado |
|---|---|---|---|
| El modo legacy reproduce `SrcModeling.m` (error relativo ~10⁻¹⁵) | `models/source.py::legacy_system` | `tests/test_legacy_golden.py` | `tests/golden/*.csv` (Octave) |
| La directividad corregida da 3,01 dB para un pistón pequeño (el código de 2020 daba 0 dB) | `physics/directivity.py` | `tests/test_radiation_directivity.py` | — |
| La bobina LR2 reduce el error de \|Z\| entre 1 y 20 kHz de 12,8 a 0,43 Ω, sobre una medición no usada en el ajuste | `models/transducer.py::LR2`, `validation/fitting.py` | `tests/test_measurements_pc68.py` | `resultados/validacion_pc68.json` |
| El tubo Zwikker–Kosten cumple los límites de Poiseuille y de Kirchhoff | `models/waveguide.py` | `tests/test_air_waveguide.py` | — |
| La resonancia del tubo se predice entre +0,3 y +0,7 % | `experiments/validacion_pc68.py` | `tests/test_docs_consistency.py` | `resultados/validacion_pc68.json` |
| Python reproduce `Lossles_And_Lossly_Transmission_Line.m` (diferencia < 10⁻¹¹ dB) | `models/thevenin.py`, `experiments/validacion_tubo_103.py` | `tests/test_tubo_103.py` | `tests/golden/legacy_tubo_103.csv` (Octave) |
| Tubo de 1,03 m: con el micrófono a 30 mm de la boca (montaje documentado), la forma del espectro en 550–2880 Hz tiene 2,19 dB de error (3,86 dB en 2020) y las resonancias −0,58 %; nivel absoluto no validado (B8) | `experiments/validacion_tubo_103.py` | `tests/test_docs_consistency.py` | `resultados/validacion_tubo_103.json` |
| 9 de 57 comprobaciones de coherencia interna de 13 fichas técnicas de 2–4" no cumplen la tolerancia de redondeo (V1) | `experiments/coherencia_fichas.py`, `data/external/catalogo_2a4.csv` | `tests/test_datos_externos.py` | `resultados/coherencia_fichas.json` |
| El modelo TS + LR2 ajusta las impedancias publicadas de PC68-4, PC83-4 y PS95-8 con error relativo RMS de \|Z\| de 3,00, 2,59 y 2,17 % (< 5 %, V2) | `experiments/ajuste_impedancias.py`, `data/loaders.py::parse_zma` | `tests/test_datos_externos.py` | `resultados/ajuste_impedancias.json`, figura `resultados/v2_impedancias.png` (`experiments/figuras_v2_v3.py`) |
| La tabla de σ de la tesis (Fig. 31), origen de `LEGACY_SIGMA_REL`, es internamente incoherente: σ_Bl = 30,6 % exige σ_Qes ≈ 61 % y la tabla da 7,77 % (V3; B2 sigue abierto) | `experiments/tabla_sigma_tesis.py` | `tests/test_datos_externos.py` | `resultados/tabla_sigma_tesis.json`, figura `resultados/v3_tabla_sigma.png` (`experiments/figuras_v2_v3.py`) |
| Con otros altavoces el contraste del arreglo no cambia y el nivel en graves sí (V4) | `experiments/bancos_v4.py` | `tests/test_bank_builder.py` | AcousticBeamforming, `results/altavoces_v4.json` (`docs/auditoria.md` §2f) |
| Síntesis de V1–V4 en `auditoria.md` §7: los datos externos confirman la parte determinista del modelo y acotan σ_Bl a ≈ 3–31 % sin cerrar B2 | — | `tests/test_datos_externos.py::test_audit_section_7_matches_results` | JSON de V1–V3 y AcousticBeamforming `results/altavoces_v4.json` |
| `PC68-4_dats.txt` es el ZMA oficial de Dayton Audio, no una curva digitalizada | `docs/datos.md` | `tests/test_datos_externos.py` | SHA-256 |
| Los bancos de fuentes son reproducibles con su semilla | `simulation/source_bank.py` | `tests/test_source_bank.py` | AcousticBeamforming, `data/source_banks/` |
| El generador desde configuración reproduce los bancos publicados y exige la procedencia de Bl y de los σ | `simulation/bank_builder.py`, `experiments/configs/banco_pc68.json` | `tests/test_bank_builder.py` | AcousticBeamforming, `data/source_banks/` |
| Las unidades sorteadas no dependen de las frecuencias: el banco para filtros FIR (rejilla FFT de 48 kHz y 4096 puntos, U en complex64) tiene las mismas unidades que el de tercios de octava | `experiments/banco_fuentes.py` (`fir_config`) | `tests/test_source_bank.py::test_units_do_not_depend_on_frequency_grid`, `tests/test_bank_builder.py::test_fir_bank_reproduces_published_bank` | AcousticBeamforming, `data/source_banks/pc68_sigma_bl_306_fft4096.npz` |
| Banco de 64 unidades por arreglo para la matriz 8 × 8: mismo escenario (σ_Bl = 30,6 %), semilla y frecuencias que el banco de 16 | `experiments/banco_fuentes.py` (`matriz_config`; `--solo-matriz`) | `tests/test_bank_builder.py::test_matriz_bank_reproduces_published_bank` | AcousticBeamforming, `data/source_banks/pc68_sigma_bl_306_n64.npz` |
| Estimación preliminar del acoplamiento mutuo: la integral de Rayleigh coincide con el balance de potencia (< 10⁻⁷); con 16 PC68-4 nominales la velocidad cambia ≤ 3,8 % y el contraste de los diseños regularizados < 0,05 dB (arreglo nominal, sin validar experimentalmente) | `experiments/acoplamiento_preliminar.py` | `tests/test_acoplamiento_preliminar.py` | `resultados/acoplamiento_preliminar.json` |
| Con variación entre unidades y acoplamiento mutuo simulado, los filtros actuales del arreglo lineal de 16 (robusto, Xmax, Tikhonov, FIR) cambian la mediana del contraste ≤ 0,14 dB y la excursión p95 ≤ 0,9 %: despreciable con el criterio fijado antes de calcular (simulación, sin medición) | `experiments/acoplamiento_variabilidad.py` | `tests/test_acoplamiento_variabilidad.py` | `resultados/acoplamiento_variabilidad.json` |
| En la matriz 8 × 8 de AcousticBeamforming, con el mismo criterio: despreciable para todos sus filtros publicados (trayectoria a 1 kHz y casos del video; mediana del contraste ≤ 0,024 dB, excursión p95 ≤ 1,4 %). Con el diseño robusto recalculado en las 16 bandas, despreciable con una cara acoplada; con dos caras, no a 125 Hz al frente (−0,90 dB). Sin acoplamiento reproduce lo publicado; la matriz de impedancias es pasiva y su potencia coincide con la del hemisferio (simulación, sin medición) | `experiments/acoplamiento_matriz.py` | `tests/test_acoplamiento_matriz.py` | `resultados/acoplamiento_matriz.json` |
| La caja cerrada (`physics/enclosure.py`) reproduce el cap. 7 de Beranek y Mellow (2012): la Tabla 7.2 completa (< 2·10⁻⁴), la Fig. 7.12, el circuito concentrado de la Fig. 7.9 y las ec. 7.7, 7.19, 7.28, 7.49–7.50 y 7.64 | `physics/enclosure.py`, `models/source.py` (`rear`) | `tests/test_caja_cerrada.py` | — |
| Con una caja cerrada por unidad en la matriz 8 × 8 (89 × 89 mm, 5–20 cm, con forro) y el diseño robusto recalculado, el acoplamiento que queda (cara delantera) cambia el contraste ≤ 0,25 dB: despreciable. La caja cambia el contraste y el nivel antes de Xmax solo por debajo de 250 Hz (simulación, caja sin decidir) | `experiments/caja_cerrada.py`, `experiments/figura_caja_cerrada.py`, `experiments/figuras_caja_cerrada_comparacion.py` | `tests/test_caja_cerrada_matriz.py` | `resultados/caja_cerrada.json`, figuras `resultados/caja_cerrada*.png` |
| Los números de `auditoria.md` coinciden con el JSON regenerado | — | `tests/test_docs_consistency.py` | — |

## Cómo reproducir todo

```bash
python -m pip install -e ".[dev]"
python -m pytest -q                                   # incluye la regeneración del JSON de resultados
python experiments/validacion_pc68.py                 # docs/resultados/
python experiments/validacion_tubo_103.py             # docs/resultados/ (tubo de 1,03 m)
python experiments/coherencia_fichas.py               # docs/resultados/ (V1)
python experiments/ajuste_impedancias.py              # docs/resultados/ (V2; descarga 2 paquetes de Dayton)
python experiments/tabla_sigma_tesis.py               # docs/resultados/ (V3: tabla de σ de la tesis)
python experiments/figuras_v2_v3.py                   # docs/resultados/ (figuras de V2 y V3)
python experiments/banco_fuentes.py                   # ../AcousticBeamforming/data/source_banks/
python experiments/bancos_v4.py                       # ídem, bancos de V4 (PC68-4, PC83-4, PS95-8 de Dayton)
python experiments/caja_cerrada.py ../AcousticBeamforming docs/resultados/caja_cerrada.json   # caja cerrada (~3 min)
python experiments/figura_caja_cerrada.py             # docs/resultados/caja_cerrada.png
python experiments/figuras_caja_cerrada_comparacion.py  # docs/resultados/caja_cerrada_*.png (con y sin caja)
python -m acoustic_source_modeling.simulation.bank_builder config.json   # banco para otro altavoz o geometría
octave --no-gui legacy/validacion_2026/pruebas_fisicas.m   # validación del código original
```

Las salidas de Octave de `tests/golden/` se regeneran con `REPO=$PWD octave --no-gui -q tests/golden/generar_golden.m`.
