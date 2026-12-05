# Auditoría científica del modelo (etapa 2)

Fecha: diciembre de 2026. Alcance: tesis (presentación final y LaTeX inicial, sin el PDF completo; ver §6), código MATLAB de `legacy/`, mediciones REW y datasheets incluidos en el repositorio, y repositorio AcousticBeamforming.

Este documento reconstruye el modelo, asigna un identificador a cada ecuación y decisión, y vincula cada una con su referencia, con el código de 2020 y con el código Python. Las pruebas de ejecución del código legacy están en [`legacy/validacion_2026/VALIDACION.md`](../legacy/validacion_2026/VALIDACION.md). Este documento no las repite: las referencia por número (§3.x).

## 1. Flujo del modelo de 2020

`Main.m` → `TSD.m` (parámetros nominales y variación aleatoria) → `SrcModeling.m` (cadena electroacústica, una fuente) → `SrcSynthesis.m` (arreglo lineal de N fuentes) → `DirectivityPattern.m` (patrón y DI) → `*Comparison.m` (métricas).

## 2. Ecuaciones, trazabilidad y estado

Convención: e^{jωt}; fasores RMS (Vg = 2,83 V).

| ID | Elemento | Ecuación | Referencia | Código 2020 | Python | Estado |
|---|---|---|---|---|---|---|
| E1 | Bobina | Z_e = Re + jωLe | Thiele (1971); Beranek & Mellow (2012), cap. 6 | `SrcModeling.m` | `IdealInductor` | **Incompleto en AF**: error de 12,8 Ω RMS (1–20 kHz) contra REW. Se agrega `LR2` (§4.1). |
| E2 | Transducción | girador Bl: e = Bl·u, i = F/Bl | Beranek & Mellow, cap. 3 y 6 | forma cerrada A11/A21 | `twoport.gyrator` | Correcto (T0; golden 1e-15) |
| E3 | Mecánica | Z_m = Rms + jωMmd + 1/(jωCms) | Beranek & Mellow, cap. 6 | `SrcModeling.m` | `electrodynamic_abcd` | Correcto |
| E4 | Masa de aire | Mmd = Mms − 2·M_M1, M_M1 = 8ρa³/3 | Beranek & Mellow, ec. 6.5 | resta las 2 caras | resta 1 cara por cada carga modelada | **Inconsistente en 2020**: resta 2 caras y modela solo la delantera (§4.2) |
| E5 | Transformador | F = Sd·p, u = U/Sd | Beranek & Mellow, cap. 3 | forma cerrada | `twoport.transformer` | Correcto |
| E6 | Tubo | ABCD de onda plana, k complejo | Beranek & Mellow §4.22–4.23 | viscoso solamente | `LosslessTube`, `LegacyViscousTube`, `ZwikkerKostenTube` | 2020: sin pérdidas térmicas; μ(T) con tendencia errónea (§3.4) |
| E7 | Validez del tubo | ka < 1,8412 (modo (1,1)) | primer cero de J1′ | no se controla | `plane_wave_cutoff` | **Violado en 2020**: tubo de 22 mm evaluado hasta 22,6 kHz con corte en 4,58 kHz |
| E8 | Terminación | Z_A del pistón en pantalla: (ρc/S)[1 − J1(2ka)/ka + jH1(2ka)/ka] | Beranek & Mellow, ec. 13.117–13.118 | aproximación sin pestaña 0,61ka, ka ≪ 1 | `BaffledPiston`; `UnflangedLowKa` | 2020: fuera de validez desde ka ≈ 0,5 (T4) |
| E9 | Campo lejano | p = jωρ0U·e^{−jkr}/(2πr)·D(θ) | Beranek & Mellow, ec. 13.101–13.102 | `PZAM_1m` | `Response.p_axis` | Correcto en el eje (T2). Inconsistente con E8 de 2020 (semiespacio con terminación sin pestaña: diferencia de 6 dB en el modelo radiante) |
| E10 | Directividad | Q = 4π / ∫ D² dΩ (peso sinθ) | definición; Beranek & Mellow cap. 13 | promedio plano | `directivity_factor` | **Error en 2020**: −3 dB a baja frecuencia (§3.1) |
| E11 | Potencia | W = Re{p·U*} | definición | `p·U` sin conjugado | `Response.acoustic_power` | Corregido |
| E12 | Variabilidad | X·(1 + σ_rel·ε), ε ~ N(0,1) | Laurin y Reichard (2008), no verificado | `TSD.m`, sin semilla | `simulation.montecarlo` | σ_Bl no verificable (§3.6). Semilla añadida |
| E13 | Distancia | r = 1 m para un arreglo de 0,89 m | criterio de Rayleigh L²/λ | `Main.m` | (etapa 5) | Campo cercano del arreglo (§3.5) |

## 3. Comparación MATLAB ↔ matemática ↔ Python

- **Reproducción exacta.** `legacy_system()` reproduce `SrcModeling.m` (Octave 8.4) con error relativo máximo de **1,1·10⁻¹⁵** en Z_E y en la velocidad volumétrica de la boca, y de 3·10⁻¹⁴ dB en SPL, para l = 0 y l = 0,207 m. Ver `tests/test_legacy_golden.py`. El cálculo pasa por la cascada de matrices ABCD, no por la forma cerrada A11/A21 de 2020. Esto verifica por segunda vía esa forma cerrada.
- **Unidades.** SI en todo el paquete, Z_A en Pa·s/m³. La impedancia mecánica de radiación es Sd²·Z_A.
- **Signos.** Con e^{jωt} la onda progresiva es e^{−jkx} y las pérdidas dan Im(k) < 0. El código de 2020 (`gama = k − jα`) es coherente con esta convención. Lo comprueba `test_zk_wide_tube_matches_kirchhoff_attenuation`.

## 4. Correcciones implementadas y su evidencia

### 4.1 Bobina a alta frecuencia (E1)

Modelo LR2: Z_e = Re + jωL1 + R2·jωL2/(R2 + jωL2), según Beranek & Mellow (2012), cap. 6. Es un modelo empírico: sus parámetros se ajustan a una medición.

Datos: mediciones REW del Dayton PC68-4 (`legacy/validacion_ver10_2020/`). Con la impedancia sola, Bl no es identificable por separado, así que **se fija Bl = 2,579 T·m** (REW, método de masa añadida de 5 g). Es un supuesto.

Error RMS de |Z| [Ω]. Fuente: `docs/resultados/validacion_pc68.json`, generado por `experiments/validacion_pc68.py`.

| Caso | 20 Hz–1 kHz | 1–20 kHz | Tipo |
|---|---|---|---|
| Parámetros de `Matriz_Total.m` (Re = 3,8, Le ideal) | 1,04 | 12,85 | sin ajuste |
| Ídem con Re = 4,73 (medido) | 0,17 | 12,97 | sin ajuste |
| Inductor ideal ajustado en 10 Hz–2 kHz, evaluado en 2–20 kHz | — | **4,83** | fuera de muestra |
| LR2 ajustado en 10 Hz–2 kHz, evaluado en 2–20 kHz | — | **1,12** | fuera de muestra |
| LR2 ajustado al aire libre, evaluado en la medición con tubo | 0,63 | **0,43** | fuera de muestra (otra medición) |

Conclusión: el error de alta frecuencia de la tesis no es "no lineal". Un modelo lineal de pérdidas en la bobina lo reduce de 12,8 Ω a 0,43 Ω fuera de la muestra de ajuste. Con el ajuste de banda completa, el LR2 da Re = 4,88 Ω (REW: 4,73 Ω), L1 = 0,058 mH, L2 = 0,121 mH, R2 = 5,07 Ω, fs = 115,3 Hz y Qts = 0,846 (REW: 0,806).

**Pendiente:** el Peerless TA6FD00-04, que es el altavoz de las simulaciones, no tiene medición de impedancia. Sus parámetros LR2 no se pueden obtener y se sigue usando Le ideal (datasheet). Ver bloqueo B4.

### 4.2 Masa de aire y carga trasera (E4)

En el modelo físico por defecto (`LoudspeakerSystem`) ambas caras radian en pantalla infinita, que es la hipótesis de la tesis ("pared infinita"). Se resta M_M1 por cada cara modelada.

Resultado para el Peerless (datasheet, 20 °C):

| | Modelo físico | Legacy | Datasheet |
|---|---|---|---|
| fs | 139,6 Hz | 143,4 Hz | 140 Hz ±15 % |
| SPL a 1 kHz (2,83 V, 1 m) | 84,35 dB | 84,81 dB | 83,9 ±1 dB |

La diferencia máxima de SPL en eje entre 1 y 20 kHz es de 0,45 dB.

### 4.3 Directividad (E10)

La integración con peso sinθ reproduce la forma cerrada Q = (ka)²/(1 − J1(2ka)/ka) con error relativo < 10⁻⁶ para ka = 0,01–8. Da 3,01 dB para un pistón pequeño, frente a los 0 dB del código de 2020. Ver `tests/test_radiation_directivity.py`.

### 4.4 Tubo (E6, E7)

Se implementó el modelo de Zwikker–Kosten (Beranek & Mellow §4.22–4.23), verificado en sus dos límites:

- **Tubo estrecho**: resistencia de Poiseuille 8μ/(πa⁴) y masa 4/3, con error < 0,1 %.
- **Tubo ancho**: atenuación de Kirchhoff, con error < 3 %.

Contra la medición con tubo de 20,6 cm (aT = 32,5 mm; corte de onda plana en 3,12 kHz):

- **Concuerda**: la resonancia de cuarto de onda del tubo aparece en la medición en **405,8 Hz** y el modelo la predice en **408,8 Hz** (+0,7 %). Es una predicción independiente: el tubo no se ajustó.
- **No concuerda en amplitud**: el pico de |Z_tubo| − |Z_libre| es de 2,19 Ω medido frente a 4,62 Ω del modelo.
- **No concuerda en baja frecuencia**: el modelo baja fs a 107,4 Hz por la masa del tubo, pero la medición queda en 116,2 Hz (aire libre: 116,4 Hz). Por eso, entre 20 Hz y 1 kHz, el modelo con tubo (0,63 Ω) es peor que ignorar el tubo (0,38 Ω).
- **Desplazamiento constante**: la medición con tubo está 0,48 Ω por debajo de la de aire libre entre 600 Hz y 20 kHz (mediana), donde el tubo no influye. Esto indica un cambio de Re entre mediciones (temperatura de la bobina, cableado), no un efecto acústico.

Ver bloqueo B1.

## 5. Bloqueos y decisiones que requieren información

| ID | Bloqueo | Qué falta | Alternativas justificadas | Decisión provisional |
|---|---|---|---|---|
| B1 | La medición con tubo muestra la resonancia del tubo, pero no la carga de masa en fs, y la amplitud medida es la mitad de la predicha | Montaje real: cómo se acopló el tubo al altavoz (¿sellado?, ¿el tubo de 33 cm² rodea el marco o el diafragma de 21 cm²?), longitud exacta (20,6 o 20,7 cm), temperatura | (a) Acople con fuga: modelarlo como impedancia en paralelo y medir su valor. (b) Remedir con acople sellado. (c) Tratar la medición solo como validación de la resonancia del tubo | (c). **No** se ajusta un factor de acople, porque sería un parámetro fenomenológico sin respaldo |
| B2 | σ_Bl = 30,6 % no verificable | Texto de Laurin y Reichard (2008) | (a) Obtener el paper. (b) Barrido de sensibilidad sobre σ_Bl (2–30 %). (c) Usar datos propios: las 4 mediciones REW con masa añadida (1, 2, 3 y 5 g) dan Bl de 2,377 a 2,579 T·m, pero eso mide la incertidumbre del método, no la variación entre unidades | (b) en la etapa 5. Los σ de la tesis se conservan solo en `LEGACY_SIGMA_REL` |
| B3 | Terminación del tubo en la medición (con o sin pestaña) | Montaje | Ambas implementadas. La resonancia del tubo discrimina entre ellas: con pestaña el modelo da 397,7 Hz (−2,0 %) y sin pestaña 408,8 Hz (+0,7 %), frente a 405,8 Hz medidos (ka = 0,24) | Sin pestaña (`UnflangedLowKa`, δ = 0,6133) para el tubo, porque es la que la medición favorece; pantalla para el altavoz solo |
| B4 | Peerless sin medición de impedancia | Medición REW del Peerless | (a) Medirlo. (b) Usar el PC68-4, que sí tiene mediciones, como altavoz de referencia de la integración | (b) para validar; Peerless con Le ideal y advertencia sobre alta frecuencia |
| B5 | Temperatura de las mediciones | Registro | 24,6 °C tomado de `Matriz_Total.m` | Supuesto documentado. c cambia 0,17 %/°C |
| B6 | Excursión de 2,1 mm frente a Xmax = 1,0 mm (Peerless, 2,83 V) | — | Limitar la tensión, o declarar el rango de validez | `Response.excursion_peak` lo expone; la etapa 5 debe verificarlo |

## 6. Lo que no se pudo verificar

- **Texto completo de la tesis**: el PDF no se incluye en el repositorio y supera el límite de descarga del conector. Referencia: DOI [10.13140/RG.2.2.25151.74407](https://doi.org/10.13140/RG.2.2.25151.74407).
- **Laurin y Reichard (2008)**, **Leach (2002)** y **Stinson (1991)**: el texto completo no es accesible desde este entorno. El modelo LR2 y las pérdidas en tubo se basan solo en Beranek & Mellow (2012). Leach (2002) se cita como antecedente, pero sus ecuaciones no se usan.
- **Datasheet del Peerless**: no incluye Rms; se usa 0,4282 N·s/m del código de 2020.
