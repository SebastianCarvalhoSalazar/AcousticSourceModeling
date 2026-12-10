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
| E9 | Campo lejano | p = jωρ0U·e^{−jkr}/(2πr)·D(θ) | Beranek & Mellow, ec. 13.101–13.102 | `PZAM_1m` | `Response.p_axis` | Correcto en el eje (T2). Inconsistente con E8 de 2020 (semiespacio con terminación sin pestaña: diferencia de 6 dB en el modelo radiante). En el tubo de 1,03 m el montaje es anecoico y sin pestaña, así que corresponde Ω = 4π (§4.5, B7) |
| E10 | Directividad | Q = 4π / ∫ D² dΩ (peso sinθ) | definición; Beranek & Mellow cap. 13 | promedio plano | `directivity_factor` | **Error en 2020**: −3 dB a baja frecuencia (§3.1) |
| E11 | Potencia | W = Re{p·U*} | definición | `p·U` sin conjugado | `Response.acoustic_power` | Corregido |
| E12 | Variabilidad | X·(1 + σ_rel·ε), ε ~ N(0,1) | Laurin y Reichard, AES Conv. 125, paper 7590 (2008); σ no verificados (§6) | `TSD.m`, sin semilla | `simulation.montecarlo` | σ_Bl no verificable (§3.6). Semilla añadida |
| E13 | Distancia | r = 1 m para un arreglo de 0,89 m | criterio de Rayleigh L²/λ | `Main.m` | (etapa 5) | Campo cercano del arreglo (§3.5) |

## 3. Comparación MATLAB ↔ matemática ↔ Python

- **Reproducción exacta.** `legacy_system()` reproduce `SrcModeling.m` (Octave 8.4) con error relativo máximo de **1,1·10⁻¹⁵** en Z_E y en la velocidad volumétrica de la boca, y de 3·10⁻¹⁴ dB en SPL, para l = 0 y l = 0,207 m. Ver `tests/test_legacy_golden.py`. El cálculo pasa por la cascada de matrices ABCD, no por la forma cerrada A11/A21 de 2020. Esto verifica por segunda vía esa forma cerrada.
- **Tubo de 1,03 m.** `experiments/validacion_tubo_103.py` (con `legacy_air()`, δ = 0,6 y evaluación en el plano de la boca, como en 2020) reproduce `Lossles_And_Lossly_Transmission_Line.m` (Octave 8.4) con una diferencia máxima de 4·10⁻¹² dB en la boca y a 0,5 m, en los modelos sin pérdidas y viscoso. Ver `tests/test_tubo_103.py`.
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

**Generalización (verificación V2, [`plan_datos_externos.md`](plan_datos_externos.md)).** Con las impedancias publicadas por Dayton Audio para el PC68-4, el PC83-4 y el PS95-8, el LR2 ajustado en 10 Hz–20 kHz da un error relativo RMS de |Z| de 3,00, 2,59 y 2,17 % (criterio: < 5 %), frente a 10,8–12,2 % con el inductor ideal. Fuera de muestra (2–20 kHz) da 8,03, 5,14 y 2,76 %. El ajuste con Re libre sobrestima Re en 2,5–5,4 % respecto de la resistencia en continua; con Re fijo el error sube poco (2,35–3,76 %). El Re = 4,88 Ω de esta sección tiene el mismo sesgo.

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

Contra la medición con tubo (aT = 32,5 mm; corte de onda plana en 3,12 kHz). Según el autor de la medición (dic. 2026), el tubo **quedó sellado**, acoplado **solo al diafragma**, con una longitud de **20,6–20,7 cm**; se usa 20,65 cm:

- **Concuerda**: la resonancia de cuarto de onda del tubo aparece en la medición en **405,8 Hz** y el modelo la predice en **407,1–408,8 Hz** para l = 20,7–20,6 cm (+0,3 a +0,7 %). Es una predicción independiente: el tubo no se ajustó.
- **No concuerda en amplitud**: el pico de |Z_tubo| − |Z_libre| es de 2,19 Ω medido frente a 4,64 Ω del modelo. Al modelo le falta amortiguamiento en la resonancia del tubo.
- **No concuerda en baja frecuencia**: el modelo baja fs a 107,4 Hz (prácticamente igual para 20,6 y 20,7 cm) por la masa del tubo, pero la medición queda en 116,2 Hz (aire libre: 116,4 Hz). Por eso, entre 20 Hz y 1 kHz, el modelo con tubo (0,63 Ω) es peor que ignorar el tubo (0,38 Ω).
- **Desplazamiento constante**: la medición con tubo está 0,48 Ω por debajo de la de aire libre entre 600 Hz y 20 kHz (mediana), donde el tubo no influye. Esto indica un cambio de Re entre mediciones (temperatura de la bobina, cableado), no un efecto acústico.

**Análisis de hipótesis para la baja frecuencia** (`docs/resultados/validacion_pc68.json`, claves `H1_*` y `H0_*`). Se reajustaron Re, Cms y Rms sobre la medición con tubo, con Mms, Bl y la bobina fijos:

| Hipótesis | Re [Ω] | Cambio de Cms | fs del modelo | Error 20 Hz–1 kHz |
|---|---|---|---|---|
| H1: el tubo carga al altavoz como predice el modelo y la suspensión estaba más rígida en esa sesión | 4,73 | **−12,4 %** | 114,6 Hz | 0,29 Ω |
| H0: el tubo no carga al altavoz (solo cambia Re) | 4,70 | −0,3 % | 115,4 Hz | 0,36 Ω |

Medición con tubo: fs = 116,2 Hz.

Ninguna hipótesis reproduce la medición por completo. H1 ajusta un poco mejor, pero exige un cambio de compliancia de 12 % entre sesiones, que no se puede comprobar con estos datos. H0 contradice la física del tubo, cuya resonancia sí aparece en la medición. Con un acople sellado, la hipótesis de fuga queda descartada.

**Elasticidad de la pared (descartada como causa).** El autor indica un tubo de PVC con pared de unos 3–4 mm (dato aproximado) y el radio interior es a = 32,5 mm. Para un tubo de pared delgada, el esfuerzo circunferencial da Δa/a = p·a/(E·h), así que el área cambia en ΔA/A = 2a·p/(E·h). Sumada a la compresibilidad del aire, 1/(ρc²), la compresibilidad efectiva del tubo lleno es 1/(ρc²)·(1 + ε), con ε = 2a·ρc²/(E·h). La velocidad del sonido en el tubo baja en un factor 1/√(1 + ε).

- ρc² = γ·p0 = 141 855 Pa no depende de la temperatura (gas ideal).
- Para que ε llegue al 1 %, es decir, para que c baje un 0,5 %, haría falta E < 307 MPa con h = 3 mm, o E < 231 MPa con h = 4 mm.
- El módulo de un PVC rígido es del orden de GPa. Es un valor de manual, no verificado aquí contra la hoja técnica del fabricante.

Así, la deformación radial de la pared cambia c y las pérdidas en menos de 0,5 % y no explica ni la falta de carga en fs ni la amplitud medida, que es la mitad de la predicha. Es coherente con que la resonancia del tubo concuerde dentro de +0,3 a +0,7 %. Quedan abiertas la transición de área, que la brida oculta, y la vibración del conjunto tubo–brida–varillas.

Ver bloqueo B1.

### 4.5 Tubo de 1,03 m (plan 4d)

**Montaje.** Según el enunciado del curso del que provienen los datos ("Proyecto Final - V2.pdf", Drive del proyecto, dic. 2026):

- **Fuente**: driver de compresión SAMMI NSU-50N con apertura de 25 mm. Ps y Zs se caracterizaron en tubo de impedancia por función de transferencia con múltiples micrófonos (Jang e Ih, 1998), de 1 a 3200 Hz cada 1 Hz. El rango de mayor confianza de la caracterización es 550–2880 Hz.
- **Tubo**: acrílico (el enunciado pide suponerlo no disipativo), de 1,03 m, con diámetro interior de 25 mm y exterior de 35 mm, acoplado directamente a la apertura del driver.
- **Micrófono interior** (`p_mouth`): de 1/4", **30 mm antes de la boca, dentro del tubo**. El enunciado pide predecir el SPL en −0,03 m.
- **Campo lejano** (`p_farfield`): micrófono de 1/2" en el eje, a 0,5 m de la boca, en **cámara anecoica**, con el tubo **sin pestaña**.
- **Condiciones**: 21 °C y ρ = 1,2041 kg/m³.

**Hallazgo sobre el código de 2020.** `Lossles_And_Lossly_Transmission_Line.m` compara la medición del micrófono interior con la presión calculada **en el plano de la boca**, no a 30 mm. Allí el extremo abierto impone una presión pequeña, así que esa comparación no corresponde al montaje.

Se cumple la onda plana: el corte está en 8,06 kHz. La aproximación de baja ka de la terminación sin pestaña se usa hasta ka = 0,73 (ka = 0,5 corresponde a 2,19 kHz). Resultados en `docs/resultados/validacion_tubo_103.json` y `tubo_103.png`.

**Micrófono interior, banda confiable 550–2880 Hz** (modelo − medición, en dB). La forma es la desviación estándar del error, es decir, el error sin el desfase constante:

| Modelo y punto de evaluación | Error RMS | Sesgo | Forma |
|---|---|---|---|
| 2020 sin pérdidas, plano de la boca (reproducido) | 4,38 | +2,07 | 3,86 |
| 2020 viscoso, plano de la boca (reproducido) | 3,95 | +1,46 | 3,67 |
| Sin pérdidas, a 30 mm | 13,84 | +13,65 | 2,26 |
| Zwikker–Kosten, a 30 mm | 12,98 | +12,80 | 2,19 |

- **Forma**: en la posición documentada, la forma del espectro coincide mejor que en el plano de la boca (2,19 frente a 3,69 dB con Zwikker–Kosten).
  - Como diagnóstico, se recorrió la posición del micrófono de 0 a 8 cm sin ajustarla. La forma mejora hasta un mínimo de 1,42 dB en 4 cm y empeora con rapidez a partir de 5 cm (3,27 dB; 6,19 dB en 6 cm).
  - Los datos sitúan así el micrófono entre 3 y 4,5 cm dentro del tubo, de forma independiente del enunciado y coherente con él.
- **Nivel absoluto**: a 30 mm, el modelo queda **12,80 dB por encima** de la medición, con un desfase casi constante en la banda confiable. En el plano de la boca el nivel coincidía (+1,35 dB), pero ese acuerdo no es evidencia: se compara en el punto equivocado.
- **Resonancias**: los 19 máximos medidos entre 150 y 3150 Hz se emparejan con los del modelo a 30 mm.
  - Zwikker–Kosten los predice en promedio 6,5 Hz por debajo (−0,58 %) y el modelo sin pérdidas 2,1 Hz por debajo (−0,33 %).
  - El mayor error es de 2,79 %, en el segundo máximo (358 Hz).
  - Con la longitud entre 1,02 y 1,04 m, la forma va de 1,97 a 3,39 dB.
- **Pérdidas**: Zwikker–Kosten mejora la forma solo marginalmente (2,19 frente a 2,26 dB) y desplaza las resonancias hacia abajo. Estos datos no discriminan entre los modelos de pérdidas.
- **Fuera de la banda confiable**: bajo 200 Hz la forma empeora (8,50 dB). El mínimo medido de 29,7 dB SPL en 38 Hz no lo reproduce ningún modelo. Esto concuerda con la advertencia del enunciado sobre la caracterización de la fuente.

**Campo lejano** (0,5 m, cámara anecoica, sin pestaña; fuente simple en campo libre, Ω = 4π, sin ajuste):

| Modelo | Sesgo 200–550 Hz | Sesgo 550–2880 Hz | Sesgo 2880–3200 Hz | Forma 550–2880 Hz |
|---|---|---|---|---|
| Sin pérdidas | −7,61 | −3,25 | +3,78 | 3,19 |
| Zwikker–Kosten | −8,06 | −4,13 | +2,59 | 3,04 |

El montaje anecoico sin pestaña **descarta el semiespacio (Ω = 2π)** del script de 2020. Que 2π ajuste mejor en nivel en parte de la banda no lo justifica, porque el nivel absoluto no es coherente entre canales (abajo). El modelo sube con la frecuencia más que la medición: de −8 dB bajo 550 Hz a +2,6 dB sobre 2880 Hz. Esta tendencia no se atribuye aquí.

**Coherencia entre los dos micrófonos.** El cociente (lejos / interior) del modelo no depende de Ps ni de Zs. En la banda confiable queda **16,92 dB por debajo** del cociente medido, con una forma de solo 1,25 dB. Ningún supuesto acústico razonable explica un desfase casi plano de ~17 dB entre canales: el semiespacio aportaría 6 dB, y 17 dB exigirían el micrófono lejano a unos 7 cm de la boca en lugar de 0,5 m. **Hipótesis no verificada**: la calibración absoluta o la normalización de los autoespectros difiere entre el micrófono de 1/4" y el de 1/2". Ver B8.

**Criterio de aceptación de 4d.** El criterio original comparaba el error en la boca con el de 2020 (4,4 dB). No es aplicable, porque 2020 evaluaba en el plano de la boca y no en la posición del micrófono. Se reemplaza por la **forma en la banda confiable, en la posición documentada**: 2,19 dB, frente a 3,86 dB del modelo de 2020 en su punto de evaluación. **Se cumple.** La validación del nivel absoluto queda bloqueada por B8.

## 5. Bloqueos y decisiones que requieren información

| ID | Bloqueo | Qué falta | Alternativas justificadas | Decisión provisional |
|---|---|---|---|---|
| B1 | La medición con tubo muestra la resonancia del tubo (+0,3 a +0,7 %), pero no la carga de masa en fs, y la amplitud medida es la mitad de la predicha. Acople sellado, solo sobre el diafragma, l = 20,6–20,7 cm (confirmado por el autor): se descarta la fuga. La foto del montaje (tesis, Fig. 27, aportada por el autor en dic. 2026) muestra el PC68-4 unido al tubo por una brida transparente sujeta con varillas roscadas, un tubo blanco y opaco y el extremo libre sin pestaña visible (coherente con B3). El pie de figura dice 20 cm, valor nominal; se mantiene la longitud medida por el autor. Tubo de PVC con pared de unos 3–4 mm (dato aproximado del autor, dic. 2026): la elasticidad de la pared no explica la discrepancia (§4.4) | Geometría interior de la transición entre el diafragma (21 cm²) y el tubo (33 cm²), que la brida oculta; si ambas mediciones se hicieron en la misma sesión; temperatura | (a) Remedir en la misma sesión aire libre → tubo → aire libre, con masa añadida en ambas condiciones, para separar el cambio de Cms (H1) de un efecto del tubo. (b) Modelar lo que falta (transición de área; vibración del conjunto tubo–brida–varillas) solo si se conoce el montaje. La deformación radial de la pared ya está acotada y es despreciable (§4.4). (c) Tratar la medición como validación de la frecuencia de resonancia del tubo | (c) mientras no haya nueva medición. **No** se ajustan factores de acople ni de amortiguamiento sin respaldo físico |
| B2 | σ_Bl = 30,6 % no verificable. Su origen inmediato es la Fig. 31 de la tesis (20 unidades de un altavoz de Sd = 146 cm², no del PC68-4), que es **internamente incoherente**: con σ_Bl = 30,6 %, σ_Qes debería ser ≈ 61 % y la tabla da 7,77 %; ese σ_Qes correspondería a σ_Bl ≈ 3 % (`plan_datos_externos.md`, V3). Contexto, sin cerrar B2: Chojnacki (2024) midió en microaltavoces dispersiones de Bl de 8 % como máximo y resume a Laurin y Reichard como "variación típica de 5–15 %" (cita indirecta); 30,6 % queda muy por encima (`referencias.md`). Impacto en el diseño acotado: con σ supuesto entre 10 y 30,6 % los filtros cambian poco (peor aumento del error ≈ 24 %, contraste < 1 dB; AcousticBeamforming `sigma_bl_desajuste.py`) | Texto completo de Laurin y Reichard (2008), ver §6 | (a) Obtener el paper. (b) Barrido de sensibilidad sobre σ_Bl (2–30 %). (c) Usar datos propios: las 4 mediciones REW con masa añadida (1, 2, 3 y 5 g) dan Bl de 2,377 a 2,579 T·m, pero eso mide la incertidumbre del método, no la variación entre unidades | (b) hecho: AcousticBeamforming tiene bancos con σ_Bl = 2, 5, 10 y 30,6 % y el estudio de desajuste en las 16 bandas (§7). **Decidido por el autor (2026-12-10):** diseñar con 30,6 % como valor conservador e informar el desempeño como intervalo sobre el barrido, no con un solo σ. Aplicado en AcousticBeamforming (`evaluation_banks`, `docs/auditoria.md` §2g): en los dos ejemplos de diseño, el banco de 30,6 % da la menor mediana del contraste y el mayor error en las 16 bandas, y con Xmax impuesto la excursión p95 queda por debajo de 2,0 mm en los cuatro bancos. Es una decisión de diseño, no un σ medido. B2 sigue abierto hasta tener (a) o σ medidos entre unidades. Los σ de la tesis se conservan solo en `LEGACY_SIGMA_REL` |
| B3 | Terminación del tubo en la medición (con o sin pestaña) | Montaje | Ambas implementadas. La resonancia del tubo discrimina entre ellas: con pestaña el modelo da 397,7 Hz (−2,0 %) y sin pestaña 408,8 Hz (+0,7 %), frente a 405,8 Hz medidos (ka = 0,24) | Sin pestaña (`UnflangedLowKa`, δ = 0,6133) para el tubo, porque es la que la medición favorece; pantalla para el altavoz solo |
| B4 | Peerless sin medición de impedancia | Medición REW del Peerless | (a) Medirlo. (b) Usar el PC68-4, que sí tiene mediciones, como altavoz de referencia de la integración | **Decidido por el autor (dic. 2026): (b).** El PC68-4 es el altavoz de referencia de la integración; el Peerless queda solo para reproducir la tesis |
| B5 | Temperatura de las mediciones | Registro | 24,6 °C tomado de `Matriz_Total.m` | Supuesto documentado. c cambia 0,17 %/°C |
| B6 | Excursión de 2,1 mm frente a Xmax = 1,0 mm (Peerless, 2,83 V) | — | Limitar la tensión, o declarar el rango de validez | `Response.excursion_peak` lo expone. **Verificado en la integración:** AcousticBeamforming compara la excursión de cada diseño con Xmax (`limits.xmax_m`) y puede imponerla (`enforce_limits`; su `docs/auditoria.md` §2c). Con el PC68-4 (Xmax = 2,0 mm de la ficha) la cota actúa a 125 Hz. El Peerless solo se usa para reproducir la tesis (B4): ese resultado se conserva como en 2020, con la excursión por encima de Xmax |
| B7 | Montaje del campo lejano del tubo de 1,03 m | — | — | **Resuelto (dic. 2026)** con el enunciado del curso: cámara anecoica, 0,5 m en el eje, tubo sin pestaña. Se usa Ω = 4π; el semiespacio (2π) del script de 2020 queda descartado. El micrófono interior estaba a 30 mm de la boca (§4.5) |
| B8 | Nivel absoluto incoherente entre los dos micrófonos del tubo de 1,03 m: el cociente lejos/interior medido está 16,92 dB sobre el del modelo, con una forma de 1,25 dB (§4.5) | Calibración (sensibilidad) de los micrófonos de 1/4" y 1/2" y normalización de los autoespectros (RMS o pico, una o dos caras); normalización de Ps | (a) Datos de calibración de la medición: **no existen** (el autor confirmó en dic. 2026 que no los tiene), así que se descarta. (b) Remedir con calibración registrada | Definitiva con los datos existentes: se valida solo la **forma** (y las resonancias); el nivel absoluto no se da por validado. **No** se corrige la medición con un factor ajustado. Procedencia aclarada por el enunciado: SAMMI NSU-50N; método de Jang e Ih (1998); 21 °C. Re(Zs) < 0 solo en 1, 2, 3, 5 y 8 Hz |

## 6. Lo que no se pudo verificar

- **Texto completo de la tesis**: el PDF no se incluye en el repositorio y supera el límite de descarga del conector. Referencia: DOI [10.13140/RG.2.2.25151.74407](https://doi.org/10.13140/RG.2.2.25151.74407).
- **Laurin y Reichard (2008)**: S. Laurin y K. Reichard (Penn State University), "Determining Manufacture Variation in Loudspeakers Through Measurement of Thiele/Small Parameters", 125.ª Convención de la AES, San Francisco, 2–5 de octubre de 2008, paper 7590 según el registro del AES E-Library (elib 14741; el programa de la convención lo lista como 7589). El resumen del registro AES indica que midieron los parámetros TS de veinte altavoces nominalmente idénticos. No se pudo leer el texto completo (es de pago y el dominio de la AES no es accesible desde este entorno), así que la tabla de σ no está verificada. La tabla que usa la tesis (Fig. 31, vista en una captura aportada por el autor el 2026-12-09) es la fuente directa de `LEGACY_SIGMA_REL`; su análisis de coherencia está en `plan_datos_externos.md` (V3). Enlace: https://www.aes.org/e-lib/browse.cfm?elib=14741
- **Leach (2002)** y **Stinson (1991)**: el texto completo no es accesible desde este entorno. El modelo LR2 y las pérdidas en tubo se basan solo en Beranek & Mellow (2012). Leach (2002) se cita como antecedente, pero sus ecuaciones no se usan.
- **Impedancia exacta del extremo sin pestaña** (Levine y Schwinger, 1948; aproximaciones de Silva et al., 2009): no se pudo consultar ninguna de las dos fuentes desde este entorno, así que no se implementó. Sobre ka = 0,5 (2,19 kHz en el tubo de 1,03 m) se usa la aproximación de baja ka; `UnflangedLowKa` avisa cuando ka > 0,5, y el experimento informa ese límite en su JSON (`ka_max`, `f_ka_0.5`). El enunciado del curso pide usar la ec. 10.2.14 de Kinsler et al.; no se pudo consultar esa ecuación, y el script de 2020 usa δ = 0,6.
- **Jang e Ih (1998)**, método de caracterización de la fuente del tubo de 1,03 m: citado en el enunciado del curso; no consultado.
- **Datasheet del Peerless**: no incluye Rms; se usa 0,4282 N·s/m del código de 2020.

## 7. Verificación con datos externos (V1–V4)

Plan, fuentes y criterios en [`plan_datos_externos.md`](plan_datos_externos.md); los resultados por verificación están allí, con sus figuras. Todas las fuentes son de clase A (fichas y paquetes de datos de los fabricantes, 13 altavoces de 2 a 4"); ninguna da variación entre unidades. Los archivos de terceros no se guardan: el catálogo registra enlace, fecha y SHA-256.

| Verificación | Pregunta | Resultado | Lo que no cierra |
|---|---|---|---|
| V1, coherencia de fichas (`coherencia_fichas.py`) | ¿Los parámetros publicados son coherentes entre sí? | 9 de 57 comprobaciones no cumplen la tolerancia de redondeo, en 7 de 13 fichas | Una incoherencia no dice cuál de los valores es el erróneo |
| V2, impedancias (`ajuste_impedancias.py`, §4.1) | ¿El modelo TS + LR2 generaliza a otros altavoces? | Error relativo RMS de \|Z\| de 3,00, 2,59 y 2,17 % (PC68-4, PC83-4, PS95-8; criterio < 5 %, fijado antes); inductor ideal 10,82–12,18 %; fuera de muestra (2–20 kHz) 8,03, 5,14 y 2,76 % | Bl no es identificable con la impedancia sola: se fija en el valor de DATS. Re libre sale 2,5–5,4 % sobre la resistencia en continua |
| V3, tabla de σ de la tesis (`tabla_sigma_tesis.py`) | ¿La tabla de origen de `LEGACY_SIGMA_REL` es coherente? | No: con σ_Bl = 30,6 %, σ_Qes sería 61,3 % (primer orden) y la tabla da 7,77 %; ese σ_Qes corresponde a σ_Bl ≈ 3,1 %. Los promedios cuadran salvo Qes | Sin el artículo de Laurin y Reichard no se sabe qué bloque es el correcto (B2) |
| V4, otros altavoces (`bancos_v4.py`; AcousticBeamforming §2f) | ¿Cuánto depende el arreglo del altavoz? | Con d = 100 mm, el contraste a 1 kHz es el mismo con los cuatro bancos (16,42–16,43 dB); el nivel máximo antes de Xmax a 160 Hz sube 4,42 dB (PC83-4) y 5,53 dB (PS95-8) | Es una comparación, no una validación: los cuatro bancos tienen los mismos σ supuestos |

**Lectura.** Los datos externos confirman la parte determinista del modelo (V2) y acotan, pero no resuelven, la parte estadística (V3): el σ_Bl compatible con alguna lectura de la tabla va de ≈ 3 a ≈ 31 %. El costo de esa incertidumbre en el diseño está acotado (AcousticBeamforming, `sigma_bl_desajuste.py`): diseñar con 10 o 30,6 % limita el peor aumento del error a ≈ 24 % y la pérdida de contraste a menos de 1 dB. Para cerrar B2 hace falta el artículo o medir varias unidades; para B1, una nueva medición con tubo. Los términos de uso de las fuentes siguen sin revisar (fase 2 del plan).
