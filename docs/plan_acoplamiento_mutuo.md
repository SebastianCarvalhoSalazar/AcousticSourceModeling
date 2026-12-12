# Plan: acoplamiento mutuo de radiación entre los altavoces del arreglo

Estado: **plan propuesto, sin implementar en los bancos**. Están hechas:
- la fase 0, una estimación preliminar reproducible (`experiments/acoplamiento_preliminar.py`,
  resultados en `resultados/acoplamiento_preliminar.json`, protegida por
  `tests/test_acoplamiento_preliminar.py`);
- el escenario 1 de la §6 con variación entre unidades (`experiments/acoplamiento_variabilidad.py`,
  `resultados/acoplamiento_variabilidad.json`, `tests/test_acoplamiento_variabilidad.py`), resumido
  en la §4f;
- el mismo escenario en la matriz 8 × 8 de AcousticBeamforming (`experiments/acoplamiento_matriz.py`,
  `resultados/acoplamiento_matriz.json`, `tests/test_acoplamiento_matriz.py`), resumido en la §4g.

**Conclusión del escenario 1** (simulación), con el criterio fijado antes de calcular:
- **Arreglo lineal de 16 unidades:** el acoplamiento mutuo es despreciable para todos sus filtros.
- **Matriz 8 × 8:** es despreciable para todos sus filtros publicados (la trayectoria a 1 kHz y los
  casos del video a 250, 1000 y 3150 Hz). Con el diseño robusto recalculado en todas las bandas, es
  despreciable con una cara acoplada, pero **no con dos caras a 125 Hz** (§4g). Esa banda no tiene
  filtros publicados para la matriz.

Las fases 1–4 no hacen falta para los diseños publicados; quedan como trabajo opcional. Harían falta
si la matriz se usara por debajo de unos 200 Hz y el montaje acoplara las dos caras (decisión D1).
Con una caja cerrada por unidad la cara trasera no radia y el acoplamiento que queda, el de la
delantera, es despreciable también con el diseño recalculado y la caja modelada (≤ 0,25 dB;
[`caja_cerrada.md`](caja_cerrada.md) §5).
Los números de la fase 0 son **estimaciones de un modelo**, no resultados experimentales. Ningún
arreglo se ha construido ni medido.

## 1. Qué falta en el modelo actual

Cada banco de fuentes resuelve cada altavoz por separado (`simulation/source_bank.py`,
`LoudspeakerSystem.solve`). Cada diafragma solo ve su propia carga de radiación (pistón en pantalla
infinita, Beranek y Mellow ec. 13.117–13.118). Los metadatos del banco lo declaran como supuesto
("sin acoplamiento mutuo entre altavoces").

En un arreglo, la presión que radia el altavoz j también empuja el diafragma del altavoz i. La
impedancia de radiación deja de ser un número por altavoz y pasa a ser una matriz con términos
fuera de la diagonal (impedancias mutuas). Con ellas, la velocidad de cada diafragma depende de
las tensiones de todos.

La propagación al campo lejano ya superpone los 16 pistones en AcousticBeamforming
(`propagation.baffled_piston`), así que la interferencia entre las fuentes ya está modelada. **Lo
único que el acoplamiento cambia es la velocidad de cada diafragma**, es decir, la relación
tensión → velocidad volumétrica. Sin acoplamiento esa relación es diagonal; con acoplamiento es
una matriz llena G(f) de 16×16.

## 2. Literatura y estado de verificación

Mismos estados que `referencias.md`: texto revisado, metadatos, metadatos parciales.

| Referencia | Qué aporta | Estado |
|---|---|---|
| B. Gazengel y P. Herzog, "Part 4.2: Elementary acoustic loads of a loudspeaker", curso de electroacústica, Le Mans Université, CC BY-NC-SA 2.0 FR, https://electroacoustique.univ-lemans.fr/cours/pdf/grain_42en.pdf (SHA-256 `6dee4f79a9172b5e90ab802e5abca5147486db543cc7fcb0bd2346fb9bf62951`, consultado el 2026-12-11) | §6: cada superficie soporta su propia reacción más la presión de las vecinas; forma matricial p = Z·W; "the non-diagonal terms ('mutual' impedances) are essential in the case of several sources", con el arreglo en línea como ejemplo. Monopolo en semiespacio p = jωρw e^{−jkr}/(Ωr), Ω = 2π | Texto revisado |
| A. Ozgurluk, K. Oguz, A. Atalar y H. Koymen, "Mutual Radiation Impedance of Uncollapsed CMUT Cells with Different Radii", arXiv:1512.05543, 2015, https://arxiv.org/pdf/1512.05543 (SHA-256 `32879118d7da9b2c17d2132a4b94008077581cefc08e2083cf0a13f9027847ff`) | Ec. (2): para discos iguales, Z12/(ρcπa²) ≈ A(ka)·(sin kd + j cos kd)/kd para ka < 5,5: la misma dependencia en kd que la aproximación de campo lejano de la §3. Atribuye la solución en serie a Porter (discos flexibles iguales) y a Chan (radios distintos). La impedancia mutua es "oscillatory and slowly decaying" con la distancia, por lo que hay que acoplar todas las parejas, no solo las vecinas. **Sus discos son flexibles y empotrados, no pistones rígidos**: su polinomio A(ka) no se usa | Texto revisado |
| W. Pritchard, "Mutual acoustic impedance between radiators in an infinite rigid plane", *J. Acoust. Soc. Am.* 32(6), 730–737, 1960, doi:10.1121/1.1908199 | Solución en serie para pistones circulares iguales en pantalla infinita y su aproximación de campo lejano | Metadatos. El artículo no se leyó; su serie se revisó tal como la reproduce Beranek y Mellow §13.18 (ref. [40] del cap. 13) |
| D. T. Porter, "Self- and mutual-radiation impedance and beam patterns for flexural disks in a rigid plane", *J. Acoust. Soc. Am.* 36, 1154–1161, 1964, doi:10.1121/1.1919177 | Discos flexibles; para ka pequeño y separación grande se reduce al pistón | Metadatos |
| K. C. Chan, "Mutual acoustic impedance between flexible disks of different sizes in an infinite rigid plane", *J. Acoust. Soc. Am.* 42, 1060–1063, 1967 | Radios distintos | Metadatos parciales (título según la lista de referencias de Ozgurluk et al.) |
| T. Arase, *J. Acoust. Soc. Am.* 36, 1521–1525, 1964 | Pistones cuadrados y rectangulares | Metadatos parciales |
| O. Jacobsen, *J. Audio Eng. Soc.* 24(2), 1976 (título no confirmado) | Impedancia de radiación propia y mutua en altavoces; según el resumen del buscador, la mutua es decisiva en una caja ventilada por debajo de la resonancia del puerto | Metadatos parciales |
| L. Beranek y T. Mellow, *Acoustics: Sound Fields and Transducers*, 2012, §13.18 "Mutual radiation impedance between rigid circular pistons in an infinite baffle", pp. 621–626 (PDF del cap. 13 en el Drive del autor, SHA-256 `f5dd554eb669e24235daa9d3c081de378f2469f0216b6727efcd74d44bcc1dfd`) | Ec. 13.335: Z12 = 2ρc[∫_0^{π/2} J1²(ka sinθ)/sinθ·J0(kd sinθ) dθ + …] (impedancia específica): su parte real es la del balance de potencia de la §3 (Z12 mecánica = S·Z12 específica). Ec. 13.339: serie exacta (de Pritchard) en a/d, J_{m+1}(ka) y h⁽²⁾_{m+n}(kd); su primer término (m = n = 0) es la aproximación de campo lejano de la §3. Ec. 13.340: límite ka ≪ 1, d ≫ a | Texto revisado. La integral de Rayleigh de la fase 0 coincide con la ec. 13.339, partes real e imaginaria, con error relativo < 1e-9 (`tests/test_acoplamiento_preliminar.py`) |

Beranek y Mellow §13.18 (aportado por el autor) cierra la revisión de la §3: la integral de Rayleigh
coincide con la serie exacta de la ec. 13.339 y la aproximación de campo lejano es su primer término.
El artículo original de Pritchard (1960) sigue sin leerse; su serie se conoce por esa reproducción.

## 3. Formulación

Convención e^{jωt}, fasores RMS, pistones rígidos coplanares en pantalla infinita (los mismos
supuestos del banco actual).

**Impedancia mutua mecánica** (fuerza sobre el pistón 2 por unidad de velocidad del pistón 1):

Z12 = jωρ/(2π) ∫_{S1}∫_{S2} e^{−jkR}/R dS1 dS2.

Se evalúa numéricamente (Gauss–Legendre en el radio, trapecio en el ángulo). No tiene singularidad
mientras los pistones no se toquen (d > 2a; aquí d = 0,089 m y 2a = 0,052 m).

**Aproximación de campo lejano** (R ≈ d en la amplitud, directividad del pistón en el plano):

Z12 ≈ jωρS² e^{−jkd}/(2πd)·[2J1(ka)/ka]²,

o, normalizada, Z12/(ρcS) ≈ ((ka)²/2)·[2J1(ka)/ka]²·(sin kd + j cos kd)/kd.

**Comprobación independiente de la parte real.** Por balance de potencia en campo lejano:

Re Z12 = ω²ρS²/(2πc)·∫_0^{π/2} [2J1(ka sinθ)/(ka sinθ)]²·J0(kd sinθ)·sinθ dθ.

Con d = 0 da la resistencia del pistón, ρcS(ka)²/2 a baja frecuencia.

**Sistema acoplado.** Para el altavoz i, con Ze_i la impedancia eléctrica bloqueada (LR2) y Zm_i la
mecánica (incluida la autoimpedancia de radiación de las caras modeladas):

V_i = Ze_i·I_i + Bl_i·u_i,  Bl_i·I_i = Zm_i·u_i + Σ_{j≠i} c·Z_ij·u_j,

con c = 1 o 2 según cuántas caras estén acopladas (decisión D1). Eliminando I:

[diag(Zm_i + Bl_i²/Ze_i) + c·Z_mut]·u = diag(Bl_i/Ze_i)·V,  U = Sd·u = G(f)·V.

Sin acoplamiento (Z_mut = 0), G es diagonal y cada término es exactamente el de
`LoudspeakerSystem.solve` (comprobado en la prueba `test_uncoupled_system_reproduces_loudspeaker_system`).

## 4. Fase 0 (hecha): estimación preliminar

Supuestos: 16 PC68-4 nominales (TS y LR2 del banco `pc68_sigma_bl_306.npz`, fs = 115,3 Hz),
separación 0,089 m, sin variación entre unidades. Todos los números salen de
`resultados/acoplamiento_preliminar.json`.

**a) La integral de Rayleigh es correcta.** Su parte real coincide con el balance de potencia
(fórmula independiente de la §3) con error relativo < 10⁻⁷ en 125–8000 Hz y en dos distancias. La
cuadratura está convergida (< 10⁻¹⁰). A baja frecuencia, |Z12|/|Z11| tiende a
3πa/(16d)·(1 + a²/(4d²)), el límite analítico con la corrección por tamaño finito del disco.

**b) La aproximación de campo lejano no basta entre vecinos.** Error relativo frente a la integral:

| d | 125 Hz | 1 kHz | 2 kHz | 4 kHz |
|---|---|---|---|---|
| 0,089 m (vecinos) | 2,3 % | 4,3 % | 7,9 % | 17,6 % |
| 0,178 m | 0,6 % | 1,9 % | 3,7 % | 8,4 % |
| 0,356 m | 0,2 % | 0,9 % | 1,8 % | 4,2 % |

Sin el factor de directividad [2J1(ka)/ka]², el error en 4 kHz pasa del 160 %. La integral numérica
cuesta poco (120 parejas, y en un arreglo lineal uniforme solo 15 distancias distintas), así que el plan usa la
integral como modelo y la aproximación solo como prueba de límite (decisión D2).

**c) Tamaño del efecto.** Entre vecinos, |Z12| es el 17,6 % de |Z11| a 125 Hz y el 9,1 % a 4 kHz.
Pero la velocidad la domina la impedancia del motor (Bl²/Ze más la mecánica), no la de radiación.
Con las 16 unidades alimentadas en fase o en fase alterna, la velocidad de cada diafragma cambia
como máximo entre el 0,3 y el 1,9 % (una cara acoplada) y entre el 0,6 y el 3,8 % (dos caras).

**d) Efecto sobre el contraste del arreglo nominal.** Se toman los filtros de la configuración
`AcousticBeamforming/examples/diseno_pc68.json` (que se diseñan sin acoplamiento) y se aplican las
mismas tensiones al arreglo acoplado. Contraste acústico en dB:

| f | robusto sin → 1 cara → 2 caras | Tikhonov | pseudoinversa |
|---|---|---|---|
| 125 Hz | 5,69 → 5,71 → 5,73 | 6,46 → 6,48 → 6,50 | 19,43 → 2,58 → 2,58 |
| 250 Hz | 7,89 → 7,89 → 7,90 | 8,22 → 8,22 → 8,23 | 19,72 → 1,45 → 1,46 |
| 500 Hz | 11,05 → 11,06 → 11,06 | 12,11 → 12,11 → 12,11 | 20,15 → −0,63 → −0,98 |
| 1 kHz | 16,93 → 16,93 → 16,93 | 17,58 → 17,58 → 17,58 | 21,80 → 21,81 → 21,77 |
| 2 kHz | 26,94 → 26,94 → 26,95 | 26,96 → 26,97 → 26,97 | 26,96 → 26,97 → 26,97 |
| 4 kHz | 11,13 → 11,13 → 11,13 | 11,19 → 11,19 → 11,19 | 11,19 → 11,19 → 11,19 |

Son valores del **arreglo nominal**, no las medianas sobre 80 arreglos de `etapas.json`. Lectura
preliminar: los diseños regularizados (robusto, Tikhonov) cambian menos de 0,05 dB. La
pseudoinversa, que en graves necesita tensiones enormes y opuestas entre vecinos, pierde casi todo
el contraste por debajo de 1 kHz. Es el mismo mecanismo por el que ya pierde el contraste con la
variación entre unidades: cualquier error de modelo pequeño la rompe. El caso con variación entre unidades
**y** acoplamiento a la vez está en la §4f.

**e) ¿Se puede medir?** Cambio de |Ze| de una unidad por el acoplamiento (una cara / dos caras):

| Caso | 100 Hz | 130 Hz | 200 Hz | 1 kHz |
|---|---|---|---|---|
| Pareja a 0,089 m, vecina en fase | +0,42 / +0,83 % | −0,72 / −1,43 % | −0,22 / −0,44 % | +0,04 / +0,08 % |
| Pareja, vecina en contrafase | −0,42 / −0,84 % | +0,73 / +1,46 % | +0,22 / +0,45 % | −0,04 / −0,08 % |
| Unidad central de 16 en fase | +1,32 / +2,50 % | −3,79 / −7,24 % | −0,27 / −0,54 % | +0,06 / +0,12 % |

El efecto se concentra cerca de la resonancia, donde la impedancia mecánica es mínima. Invertir la
polaridad de la vecina cambia el signo. Por eso una medición diferencial (misma pareja, mismo
montaje, solo se invierte la polaridad de la vecina) separaría el acoplamiento de las diferencias
entre unidades y del montaje. Esa diferencia (~1,5 % con una cara y ~2,9 % con dos a 130 Hz) también
serviría para decidir D1. No se sabe si la repetibilidad de REW con este montaje alcanza para
distinguir 1,5 %: hay que medirla antes (fase 5).

**f) Escenario 1: filtros actuales en arreglos con variación entre unidades y acoplamiento.**
Es la prueba que decide si hace falta implementar el resto.

Procedimiento:
- Se reconstruyen los TS de cada unidad de los bancos publicados (misma semilla). Sin acoplamiento
  reproducen la U del banco: error relativo 0 en tercios de octava y < 10⁻⁷ en el banco FFT, que se
  guarda en complex64.
- Sin acoplamiento, la evaluación reproduce el desempeño publicado del diseño robusto en las 16 bandas
  (contraste p50 y excursión p95). Por ejemplo, 15,50 dB a 1 kHz (p5–p95 14,7–16,2).
- Se aplican las tensiones de los filtros actuales, diseñados sin acoplamiento con los arreglos 0–39,
  a los 80 arreglos de evaluación con 0, 1 y 2 caras acopladas.
- Criterio fijado antes de calcular (§6): despreciable si la mediana del contraste cambia menos de
  0,5 dB y el p95 de la excursión menos del 5 %, en todas las bandas.

| Filtro | Máx. \|Δ mediana del contraste\| (1 cara / 2 caras) | Máx. \|Δ excursión p95\| (2 caras) | ¿Despreciable? |
|---|---|---|---|
| Robusto | 0,05 / 0,12 dB (2 kHz) | 0,4 % | Sí |
| Robusto con Xmax = 2,0 mm | 0,05 / 0,12 dB (2 kHz) | 0,4 % | Sí |
| Tikhonov β = 10⁻³ | 0,05 / 0,12 dB (2 kHz) | 0,5 % | Sí |
| Pseudoinversa | 0,05 / 0,12 dB (2 kHz) | 1,1 % | Sí, porque la variación entre unidades ya la había destruido (contraste p50 entre −0,8 y 0,1 dB por debajo de 1,6 kHz) |
| FIR de `fir_pc68.json` (bins de 125 Hz a 4 kHz) | 0,07 / 0,14 dB (1,9 kHz) | 0,9 % | Sí |

Detalle del diseño robusto con dos caras acopladas:
- Por arreglo, el cambio del contraste está entre −0,07 y +0,07 dB (p5–p95) a 125 Hz; el peor
  arreglo cambia 0,33 dB.
- El nivel en la zona brillante baja como máximo un 2,4 % (−0,2 dB) a 125 Hz. Esa diferencia la
  absorbe la ecualización común.
- Con Xmax, la excursión p95 a 125 Hz pasa de 1,917 a 1,918 mm, por debajo de 2,0 mm.

Lectura: el acoplamiento pesa en la pseudoinversa del arreglo nominal (§4d), pero los diseños que
se usan ya son robustos a errores de modelo mayores. Además, el acoplamiento cambia la velocidad de
los diafragmas mucho menos que la variación entre unidades (≤ 3,8 % frente a σ_Bl = 30,6 %).

**g) Escenario 1 en la matriz 8 × 8 de AcousticBeamforming.** Mismo procedimiento, criterio y
supuestos que la §4f, con las 64 unidades del banco `pc68_sigma_bl_306_n64.npz` a 89 mm. En la matriz
cada unidad interior tiene cuatro vecinas a 89 mm y otras cuatro a 126 mm. La matriz de impedancias
mutuas acopla las 2016 parejas (33 distancias distintas) con la integral de Rayleigh. Métricas de
`AcousticBeamforming/experiments/matriz_direccion.py`: contraste en 6000 direcciones a 3 m (brillante
≤ 5° de la dirección pedida, oscura ≥ 10°) y excursión máxima por unidad.

Comprobaciones:
- Sin acoplamiento, la evaluación reproduce el contraste publicado de los 1080 instantes de la
  trayectoria (diferencia < 10⁻¹⁴ dB) y el de los casos del video. Las unidades reconstruidas
  reproducen la U del banco con error relativo 0.
- La matriz de impedancias de las 64 unidades es recíproca y pasiva (Re Z semidefinida positiva). La
  potencia que radia coincide con la integral de |p|² sobre el hemisferio calculada con
  `baffled_piston` de AcousticBeamforming, que es un cálculo independiente (relación 1,0000 a 125 Hz y
  1 kHz). La cuadratura está convergida (< 10⁻¹³).

| Filtros | Máx. \|Δ mediana del contraste\| (1 cara / 2 caras) | Máx. \|Δ excursión p95\| (2 caras) | ¿Despreciable? |
|---|---|---|---|
| Trayectoria publicada: 1080 diseños robustos a 1 kHz | 0,016 / 0,024 dB | 1,4 % | Sí |
| Casos publicados del video: en fase, retardo y suma, robusto a 250, 1000 y 3150 Hz | 0,011 / 0,021 dB (robusto a 250 Hz) | 0,8 % | Sí |
| PM sin robustez a 1 kHz (caso del video) | 0,07 / 0,15 dB | 0,5 % | Sí, porque la variación entre unidades ya lo había destruido (contraste p50 −0,4 dB) |
| PM robusto recalculado en las 16 bandas, al frente y hacia 40° | 0,19 / 0,90 dB (al frente, 125 Hz) | 1,4 % | Con una cara, sí. Con dos caras, no |

Detalle del diseño robusto recalculado, al frente:
- A 125 Hz, con dos caras acopladas, la mediana del contraste baja −0,90 dB (de 6,6 dB) y no es
  despreciable con el criterio fijado. Por arreglo, el cambio llega a 3,4 dB. La excursión casi no
  cambia (+0,2 %).
- A 160 Hz baja −0,42 dB, cerca del umbral. Desde 200 Hz, el cambio es de 0,16 dB o menos.
- Hacia 40° el cambio es menor: 0,08 dB como máximo.
- Con una cara acoplada, la peor banda es también 125 Hz al frente: −0,19 dB.

Lectura:
- En la matriz el acoplamiento colectivo pesa más que en el arreglo lineal. En la unidad central, la
  suma de los módulos de las impedancias mutuas es unas 4 veces su autoimpedancia de radiación
  (entre 125 Hz y 1 kHz).
- Su efecto se concentra cerca de la resonancia (fs ≈ 115 Hz), donde la impedancia mecánica es mínima,
  igual que en la §4e.
- Para los filtros publicados de la matriz, todos a 250 Hz o más, sigue siendo despreciable.
- Usar la matriz por debajo de unos 200 Hz exigiría decidir D1 y, si el montaje acopla las dos caras,
  modelar el acoplamiento (fases 1–4).

## 5. Plan de implementación

Cada fase termina con pruebas que demuestran lo que afirma. Nada se integra en los bancos
publicados hasta que el autor decida D1–D4.

**Fase 1, física (ASM, `physics/mutual.py`).**
- `mutual_impedance(d, a, f, air)`: integral de Rayleigh (la de la fase 0, con su prueba de
  convergencia).
- `mutual_impedance_far_field(...)`: solo como referencia de límite.
- `radiation_matrix(positions, a, f, air)`: diagonal exacta (Struve) y fuera de la diagonal la
  integral. Aprovecha que en un arreglo lineal uniforme solo hay N − 1 distancias distintas.
- Pruebas:
  - parte real frente al balance de potencia (ya escrita);
  - reciprocidad Z_ij = Z_ji;
  - pasividad: Re Z simétrica semidefinida positiva en todas las frecuencias (es la potencia radiada);
  - límite de baja frecuencia con corrección de tamaño finito;
  - límite de separación grande frente a campo lejano;
  - potencia total ½·uᴴ(Re Z)u frente a la integral de |p|² sobre el hemisferio con `baffled_piston`.

**Fase 2, arreglo acoplado (ASM, `simulation/coupled_array.py`).**
- `CoupledArray(units, coil, air, positions, faces)`: unidades con sus propios TS.
- `.gain_matrix(f) → G [n_f, N, N]`, `.solve(f, V) → u, I, Ze`.
- Pruebas:
  - con `faces = 0`, la diagonal de G·vg coincide con `LoudspeakerSystem.solve(...).u_mouth` con 10⁻¹²;
  - G simétrica si las unidades son iguales;
  - balance de energía: Re(Σ V·I*) = pérdidas eléctricas + pérdidas mecánicas + potencia radiada;
  - el efecto desaparece cuando la separación crece.

**Fase 3, contrato del banco v2 (ASM y ABF, `integracion.md`).**
- El banco guarda, además de U, la geometría (posiciones, caras acopladas) y G por arreglo.
- U = G·(vg·1) sigue disponible, así que los consumidores de v1 no cambian.
- AcousticBeamforming comprueba que la geometría del banco coincide con la del diseño y se niega a
  diseñar si no.
- Tamaño (decisión D3):
  - tercios de octava, 120 arreglos × 16 × 16 × 16 bandas × 16 bytes ≈ 7,9 MB;
  - rejilla FFT del banco para FIR (481 bins, 23–5648 Hz): ≈ 236 MB en complex128, ≈ 118 MB en complex64.

**Fase 4, diseño acoplado (ABF).**
- La variable de diseño pasa a ser la tensión V.
- El diseño robusto minimiza E‖H·G·V − p‖², con E sobre los arreglos de estimación:
  A = E[GᴴHᴴHG] + βI y b = E[G]ᴴHᴴp (promedio muestral).
- Prueba de consistencia: con G diagonal se recupera exactamente la fórmula actual
  (|μ|²HᴴH + diag(s²·‖h_j‖²)).
- Excursión desde u = G·V/Sd.
- FIR: mismo muestreo en frecuencia, bin a bin.

**Fase 5, validación experimental (opcional, la decide el autor).**
1. Medir la repetibilidad de |Ze| del PC68-4 con REW (montar y desmontar varias veces).
2. Si la repetibilidad es claramente menor que ~1,5 %: medir la pareja a 0,089 m en una pantalla,
   con la vecina en fase y en contrafase, y comparar la diferencia con la §4e para cada valor de D1.
3. Si no es menor: el acoplamiento queda como corrección de modelo **no validada**, y se dice así.

## 6. Protocolo de comparación con y sin acoplamiento

Los umbrales se fijan **antes** de calcular (D4). Propuesta, para que el autor la confirme o la cambie:
- el acoplamiento es despreciable para un método si la mediana del contraste cambia menos de 0,5 dB
  y el p95 de la excursión menos del 5 %, en las 16 bandas.

El escenario 1 ya está hecho (§4f) con este criterio; los escenarios 2 y 3 solo hacen falta si se
implementan las fases 1–4.

Escenarios, todos sobre los 80 arreglos de evaluación, con variación entre unidades y en todas las
etapas de `etapas.json` (normal, pseudoinversa nominal y real, Tikhonov, robusto, Xmax, FIR, FIR con
ecualización):
1. **Costo del error de modelo**: diseñar sin acoplamiento y evaluar en arreglos acoplados (lo que
   pasaría en la realidad si el acoplamiento es como lo modela la §3).
2. **Beneficio de modelarlo**: diseñar y evaluar con acoplamiento.
3. **Referencia**: el caso actual, sin acoplamiento en los dos lados.

Métricas: contraste (p5, p50, p95), error de reproducción, nivel en la zona brillante, esfuerzo,
excursión máxima por unidad y respuesta al impulso del FIR. El simulador (ElectroacousticSimulator)
añadiría un selector con o sin acoplamiento solo después de la fase 4.

## 7. Decisiones del autor

- **D1. ¿Qué caras se acoplan?**
  - En el modelo actual las dos caras radian a una pantalla infinita, así que la coherente es
    acoplar las dos (c = 2).
  - En un montaje real la cara trasera radia a una caja (común o una por altavoz), y entonces el
    acoplamiento trasero pasa por la caja, no por el aire libre.
  - El montaje real no está definido (el arreglo no se ha construido).
  - Alternativas: (a) c = 2, coherente con el banco actual; (b) c = 1 y la trasera sin acoplar;
    (c) presentar las dos como intervalo, igual que se hizo con σ_Bl. **Recomendación: (c)** hasta
    que exista un montaje; la medición de la fase 5 podría decidirlo.
  - **Evaluado con una caja cerrada por unidad** ([`caja_cerrada.md`](caja_cerrada.md)): la caja
    hace físico el caso c = 1. Con cajas de 5, 10 y 20 cm de fondo (89 × 89 mm, con forro) y el
    diseño robusto recalculado con el banco con caja, el acoplamiento delantero cambia la mediana del
    contraste ≤ 0,25 dB y la excursión p95 ≤ 0,67 %: despreciable con el criterio de la §6. La caja
    común no se modeló. Sigue siendo decisión del autor qué montaje tendrá la matriz.
- **D2. ¿Modelo exacto o aproximado?**
  - Recomendación: la integral de Rayleigh como modelo, por la §4b.
  - La aproximación de campo lejano queda solo como prueba de límite.
- **D3. Contrato v2.**
  - Guardar G por arreglo (≈ 7,9 MB en tercios de octava; 118–236 MB en la rejilla FFT).
  - O guardar los TS de cada unidad, y que AcousticBeamforming calcule G llamando a ASM. Esto rompe
    la independencia entre los dos paquetes, que hoy solo comparten el `.npz`.
  - Recomendación: guardar G, complex64 en la rejilla FFT.
- **D4. Umbrales de "despreciable"**: el escenario 1 usó los de la §6 (propuestos y aceptados al
  pedir la prueba). Con todos los filtros, el cambio queda por debajo de un tercio del umbral.

## 8. Qué no se puede afirmar con lo que hay

- El acoplamiento real del arreglo no se ha medido. Los números de la §4 salen de un modelo de
  pistones rígidos en pantalla infinita.
- No se modelan:
  - modos del cono por encima de la zona de pistón;
  - pantalla finita;
  - caja trasera común (la caja individual sí: [`caja_cerrada.md`](caja_cerrada.md)).
- La aproximación de la §3 se contrastó con Beranek y Mellow §13.18, no con el artículo original de Pritchard.
- La matriz 8 × 8 se evaluó con el mismo modelo (§4g), que tampoco se ha contrastado con mediciones.
