# Validación del código legacy (diciembre de 2026)

Objetivo: verificar si el código MATLAB de `legacy/` se ejecuta, si implementa correctamente la física que cita la tesis y si sus resultados son consistentes con datasheets, con mediciones y con la literatura de referencia.

Entorno: GNU Octave 8.4.0, sin interfaz gráfica, con las funciones de compatibilidad de `octave_compat/`, que no alteran los cálculos.

Pruebas reproducibles (ejecutar desde la raíz del repositorio):

```
octave --no-gui legacy/validacion_2026/pruebas_fisicas.m        # T0-T5  -> resultados_pruebas_fisicas.txt
octave --no-gui legacy/validacion_2026/pruebas_beamforming.m    # T6     -> resultados_pruebas_beamforming.txt
octave --no-gui legacy/validacion_2026/ejecutar_main_octave.m > legacy/validacion_2026/resultados_main_octave.txt   # ~20 min, ~4 GB RAM
```

## 1. Ejecución

| Script | Resultado |
|---|---|
| `main_final_2020/Main.m` | **Corre de principio a fin** (28 casos + 4 funciones de comparación, ~1530 s), con las gráficas `PLT*` reemplazadas por funciones vacías (`ejecutar_main_octave.m`). |
| `repo_2023/` (3 scripts, en orden) | Los cálculos terminan. Fallan en gráficas de MATLAB: `ax.ThetaZeroLocation` y `subplot 121`. |
| `AcousticBeamforming.m` (repositorio AcousticBeamforming) | El cálculo termina. Falla en `c.Label.String`. |
| `validacion_ver10_2020/Matriz_Total.m` | OK, si antes se carga `ZE_LOAD_20CM`. |
| `validacion_ver10_2020/Predicted_Vs_Measured.m` | El cálculo termina. Falla en `yyaxis`. |
| `Transfer_Function.m`, `Mesh_with_Different_Longitudes_of_WaveGuides.m`, `Lossles_And_Lossly_Transmission_Line.m` | OK |

## 2. Lo que la literatura respalda y las pruebas confirman

| Elemento | Referencia | Prueba |
|---|---|---|
| Cadena de dos puertos: Ze → girador Bl → Zm → transformador Sd → tubo → Zam | Beranek & Mellow (2012); Kinsler et al. (2000) | **T0**: la forma cerrada de A11/A21 coincide con el producto explícito de las matrices (error relativo 4·10⁻¹⁶). |
| Campo lejano del pistón en baffle | Beranek & Mellow, ec. 13.101–13.102 | **T2**: SPL en eje dentro de ±0,3 dB de una referencia independiente entre 1 y 20 kHz (l = 0). |
| Resta de la masa de aire, Mmd = Mms − 16ρa³/3 | Beranek & Mellow, ec. 6.5 (M_MS = M_MD + 2M_M1) | Consistente |
| Distancia crítica `CDist` = a²/λ − λ/4 | Beranek & Mellow, máximo axial (ec. 13.111) | Consistente |
| Atenuación viscosa en el tubo, α = (1/a)·√(ωη/(2ρc²)) | Término viscoso de la absorción en pared (Kinsler) | Consistente (ver §3.4, pérdidas térmicas) |
| Peerless TA6FD00-04: fs | Datasheet: fs = 140 Hz ±15 % | **T1**: pico de \|ZE\| en 143 Hz (referencia exacta: 141 Hz) |
| Peerless TA6FD00-04: sensibilidad | Datasheet: 83,9 ±1 dB @ 2,83 V/1 m | **T2**: 84,8 dB en el código. Referencia con 2·Z_MR exacta: 84,5 dB. Fórmula de banda de masa: 84,3 dB. |

## 3. Errores de implementación encontrados (de mayor a menor impacto)

1. **Índice de directividad** (`DirectivityPattern.m`).
   - `Q = |p(0)|² / mean(|p(θ)|²)` promedia sobre un arco plano de −90° a 90°, en vez de integrar sobre la esfera, que en semiespacio lleva el peso sinθ.
   - **T5**: para un pistón pequeño el código da **0 dB**. La integral esférica y la teoría, Q = (ka)²/[1 − J1(2ka)/ka], dan **3,01 dB**. Con ka = 4 el código da 5,6 dB frente a 12,3 dB.
   - Afecta a todas las curvas de DI de la tesis.

2. **Impedancia eléctrica en alta frecuencia**.
   - La bobina se modela como un inductor ideal (Le).
   - **T3**: contra las mediciones REW, el error RMS de \|Z\| entre 1 y 20 kHz es de ≈13 Ω. A 10 kHz el modelo da 19,4 Ω y la medición 10,3 Ω.
   - La tesis atribuye esta divergencia a "zona no lineal". El patrón corresponde en cambio a las pérdidas de la inductancia de la bobina (Leach, 2002), un fenómeno lineal.

3. **Re inconsistente** (`Matriz_Total.m`).
   - Usa Re = 3,8 Ω (datasheet) junto con los demás parámetros medidos. La medición da Re ≈ 4,73 Ω.
   - Con 4,73 Ω, el error RMS de \|Z\| entre 20 Hz y 1 kHz baja de 1,02 a 0,22 Ω.

4. **Modelo del tubo y de la carga de radiación** (`SrcModeling.m`, `Matriz_Total.m`).
   - **Carga de radiación**: `Zam` usa la aproximación ka ≪ 1 de un extremo abierto **sin pestaña** (0,61ka), aunque la tesis describe un pistón en baffle. **T4**: se aparta de la impedancia exacta desde ka ≈ 0,5 (~1,2 kHz). Con ka = 5, R vale 6,25 frente a 0,99.
   - **Validez de la onda plana**: el modelo se evalúa hasta 22,6 kHz, pero el primer modo transversal del tubo (a = 22 mm) aparece en **4,58 kHz** (ka = 1,841).
   - **Carga del tubo de 20,6 cm**: el modelo baja la resonancia de 117,8 a 108,7 Hz, pero la medición casi no cambia (116,4 → 116,1 Hz).
   - **Pérdidas térmicas**: se omiten; solo se modela el término viscoso. En el tubo de 1,03 m el modelo con pérdidas no mejora al modelo sin pérdidas: el error RMS en la boca entre 20 y 1500 Hz es de 4,51 dB con pérdidas viscosas y de 4,42 dB sin pérdidas. El script calcula la presión en el plano de la boca, pero el micrófono estaba 30 mm dentro del tubo, así que esa comparación no corresponde al montaje (`docs/auditoria.md` §4.5).
   - **Viscosidad**: `n = 21·1.84e-5/Tc` hace que la viscosidad baje con la temperatura, pero la viscosidad del aire aumenta con la temperatura. Numéricamente queda cerca de 1,8·10⁻⁵ Pa·s.

5. **Distancia de evaluación**.
   - La respuesta en frecuencia y el DI del arreglo (L = 0,89 m) se evalúan a 1 m.
   - La distancia de Rayleigh L²/λ es 2,3 m a 1 kHz y 9,2 m a 4 kHz, así que la evaluación está en el campo cercano del arreglo.

6. **Variabilidad de los parámetros TS** (`TSD.m`).
   - Los σ relativos (Bl 30,6 %, Re 0,73 %, Mms 5,12 %, Cms 7,57 %, Rms 7,47 %) provienen, según la presentación de la tesis, de Laurin y Reichard (AES Convention 125, 2008), con 20 altavoces Alesis de 6,5".
   - Se aplican al Peerless TA6FD00-04 suponiendo que son universales.
   - **No se pudo verificar el 30,6 % de Bl contra el paper**: el texto completo es de pago y no está en Drive.
   - Bl domina los resultados (§4) en buena parte porque su σ es ~4 veces mayor que el siguiente.

7. **Excursión**: el modelo lineal da 2,1 mm de pico a 2,83 V por debajo de fs, por encima del Xmax del datasheet (1,0 mm). Con el tubo de 20,6 cm llega a 2,7 mm.

8. **Errores menores**:
   - La potencia acústica `WA = p·U` no usa conjugado; la potencia activa es Re{p·U*}.
   - Las fases se calculan con `atan` y quedan limitadas a ±90°.
   - `if fmin <= f <= fmax` siempre es verdadero.
   - En `DirectivityPattern.m` se sobrescribe `theta` dentro del bucle.
   - `Predicted_Vs_Measured.m` compara fase en grados con fase en radianes en `immse`.
   - `U0` se calcula después de `PM = abs(PM)`, lo que pierde la fase; no afecta a \|p\|.
   - `analisis_2020/Statistic_Metrics_I.m` usa `max(xcorr(...))` sin normalizar sobre niveles en dB como "índice de correlación": no está acotado a [−1, 1], así que no es comparable entre frecuencias. `Statistics_Metrics_II.m` y las funciones `*Comparison` calculan el error cuadrático sobre niveles en dB.
   - El repositorio rotulaba como "Dayton Audio PC68-4" los parámetros del Peerless TA6FD00-04: el PC68-4 se usó en las mediciones y el Peerless en las simulaciones.

### Beamforming (repositorio AcousticBeamforming, T6)

- **Condicionamiento**: con 16 monopolos a 2,15 cm y 1 kHz (kd = 0,39), `cond(H)` = 6,4·10¹⁴. La solución `pinv` sin regularizar exige un esfuerzo de las fuentes **+243 dB** mayor que un delay-and-sum. No es físicamente realizable y es extremadamente sensible justo a la variabilidad de parámetros que estudia este repositorio.
- **Con regularización**: Tikhonov (λ = 10⁻³·‖H‖²) da un esfuerzo de +2,7 dB y un contraste de 8,2 dB.
- **Escala de presión**: `H` usa la función de Green sin el factor jωρ, pero el campo `Pt` sí lo incluye (factor 7603, +77,6 dB a 1 kHz).
- **Referencia de nivel**: es `p_ref = p0 = 1,21` (la densidad del aire) y no 20 µPa, así que el mapa en "dB SPL" está corrido 95,6 dB.

## 4. Resultados de `Main.m` (4 iteraciones, aleatorias)

RMSE de la respuesta en frecuencia en eje a 1 m, entre 100 Hz y 20 kHz, frente al arreglo de fuentes iguales. Son cuatro corridas independientes, con 16 arreglos por parámetro:

| Parámetro variado | RMSE mín.–máx. [dB] |
|---|---|
| Todos | 0,7 – 4,2 |
| Bl | 1,2 – 3,9 |
| Mms | 0,20 – 0,81 |
| Re | 0,02 – 0,07 |
| Cms | < 0,015 |
| Rms | < 0,01 |

`randn` no tiene semilla fija, así que cada corrida da números distintos; el orden (Bl ≫ Mms ≫ resto) se mantiene. Ver §3.6 sobre el σ de Bl.

## 5. Lo que no se pudo verificar

- **Texto final de la tesis**: el PDF supera el límite de descarga de 10 MB. Se revisaron la presentación final (`PDG - 17-06-2020 (FINAL).pptx`) y el LaTeX inicial.
- **Laurin y Reichard (2008)**: el texto completo, y con él la tabla de σ.
- **Mapes-Riordan, JAES 41(6), 1993**: no se revisó.
- **Kinsler et al. (2000)**: la extracción de texto fue parcial.

## Referencias

- L. Beranek y T. Mellow, *Acoustics: Sound Fields and Transducers*, Academic Press, 2012.
- L. Kinsler et al., *Fundamentals of Acoustics*, 4.ª ed., Wiley, 2000.
- W. M. Leach Jr., "Loudspeaker Voice-Coil Inductance Losses: Circuit Models, Parameter Estimation, and Effect on Frequency Response", *J. Audio Eng. Soc.*, vol. 50, n.º 6, pp. 442–450, 2002. https://www.aes.org/e-lib/browse.cfm?elib=11074
- S. Laurin y K. Reichard, "Determining Manufacture Variation in Loudspeakers Through Measurement of Thiele/Small Parameters", 125.ª Convención de la AES, San Francisco, octubre de 2008, paper 7590 (el programa de la convención lo lista como 7589). https://www.aes.org/e-lib/browse.cfm?elib=14741
- Datasheet Peerless TA6FD00-04 (Tymphany).
- Datasheet Dayton Audio PC68-4.
