# Caja cerrada detrás de cada unidad de la matriz

**Estado:** modelo implementado y validado contra Beranek y Mellow (2012), cap. 7. Evaluado en simulación para la
matriz 8 × 8 de AcousticBeamforming. **La caja no está definida:** el arreglo no se ha construido, así que el
volumen, las paredes y el forro se barren y no se eligen. Nada de esto es una medición.

Código: `physics/enclosure.py`; experimento: `experiments/caja_cerrada.py`; resultados:
[`resultados/caja_cerrada.json`](resultados/caja_cerrada.json) y la figura
[`resultados/caja_cerrada.png`](resultados/caja_cerrada.png) (`experiments/figura_caja_cerrada.py`), más cuatro
figuras de comparación con y sin caja (`experiments/figuras_caja_cerrada_comparacion.py`, leídas del mismo JSON);
pruebas:
`tests/test_caja_cerrada.py` (contra el libro) y `tests/test_caja_cerrada_matriz.py` (experimento y cifras de este
documento).

## 1. Pregunta

El banco publicado supone que cada altavoz radia por sus dos caras a una pantalla infinita. Con eso, el acoplamiento
mutuo deja de ser despreciable a 125 Hz al frente si se acoplan las dos caras (−0,90 dB en la mediana del contraste;
[`plan_acoplamiento_mutuo.md`](plan_acoplamiento_mutuo.md) §4g, decisión D1). Si cada unidad va en su propia caja
cerrada, la cara trasera no radia: solo queda el acoplamiento de la delantera (c = 1). La caja también cambia la
respuesta en baja frecuencia y la excursión. ¿Cuánto?

## 2. Modelo y validación contra el libro

La caja entra en `LoudspeakerSystem` como carga de la cara trasera (`rear=ClosedBox(...)`). La masa de aire se lleva
como en la ec. 7.43: M_A = M_AD + M_A1 + M_AB. El código resta a Mms la masa de las dos caras en pantalla
(2·8ρ0a³/3) y suma la radiación delantera exacta y la impedancia de la caja, que ya contiene su masa M_AB.

| Libro (cap. 7) | Página | Código | Prueba y resultado |
|---|---|---|---|
| Ec. 7.12–7.13: impedancia de la caja por expansión modal; 7.14: capa absorbente; 7.15: pared rígida | 307–309 | `ClosedBox.acoustic_impedance` | A baja frecuencia coincide con el circuito concentrado (abajo) |
| Ec. 7.2–7.6 y Fig. 7.9: C_AA = V_A/(γP0), C_AM = V_M/P0, R_AM = Rf·d/(3S_M), M_AB = Bρ0/(πa) | 302–303 | `ClosedBox.lumped`, `LumpedBox` | Ec. 7.12 frente a Fig. 7.9: < 10⁻⁴ en reactancia a 5–20 Hz; masa M_AB < 0,5 % |
| Ec. 7.7: R_AB | 304 | `LumpedBox.impedance` | Igual a la forma cerrada (10⁻¹²) |
| Ec. 7.19: factor B; límites √π/6 (S_D = L²) y 8/(3π) (S_D/L² → 0) | 309 | `end_correction_factor` | √π/6 exacto; se acerca a 8/(3π) de forma monótona |
| Fig. 7.12: caja L × L × L/2, L²/S_D = 16, con y sin forro | 308 | `ClosedBox` | Primer modo en √S_D/λ = 0,25; X_SB cruza cero en 0,03–0,05; con forro, R_SB ≈ ρ0c (±0,05) y X_SB → 0 a alta frecuencia |
| Ec. 7.24–7.28: f_C | 310–311 | `closed_box_alignment`, `equivalent_alignment` | f_C del modelo completo frente a la ec. 7.28: < 1,5 % (el libro estima ~1 % por la carga de masa, ec. 7.26) |
| Ec. 7.40–7.50: velocidad del diafragma, Q_EC, Q_MC, Q_TC, B_C(f) | 314–316 | `closed_box_alignment`, `velocity_response` | `LoudspeakerSystem` con la caja frente a U_c = S_D·e_g/(Bl·Q_EC)·B_C(f): < 0,2 % entre 20 y 400 Hz |
| Ec. 7.54 y Tabla 7.2: alineaciones, f_3dB/f_C y Q_TC | 317–318 | `acceleration_response`, `f3db_ratio`, `ripple_db` | Las 11 filas, con error < 2·10⁻⁴ |
| Ec. 7.64: excursión a muy baja frecuencia | 320 | `LoudspeakerSystem` | < 2 % a 2 Hz |

**Una precisión sobre la Tabla 7.2.** En las alineaciones Chebyshev, la tabla mide f_3dB a −3 dB **desde el pico de
rizado**, no desde la banda de paso. Con ese criterio salen las once filas. Medido desde la banda de paso, las
Chebyshev no coinciden (p. ej. 0,676 en vez de 0,855 para 6 dB de rizado).

**Dos añadidos que no están en el libro, y por qué:**

- **`equivalent_alignment`.** Calcula f_C y Q_TC con las impedancias completas, sin elementos concentrados, igualando
  el circuito a uno serie alrededor de f_C. Hace falta porque la masa M_AB de la ec. 7.19 está deducida para una caja
  L × L × L/2. En una caja más honda, el término (0,0) de la ec. 7.12 añade ρ0·lz/(3·lx·ly). En la caja L/2 coincide
  con las ec. 7.45–7.48 a 10⁻³; a 40 cm de profundidad difieren un 2 %.
- **Límite del modelo concentrado.** Se toma como λ > 8 × la **mayor** dimensión. El libro da la menor (§7.6), pensando
  en cajas de proporciones normales. Una celda de 89 mm de lado y 20 cm de fondo es un tubo: su compliancia solo es
  concentrada si k·lz ≪ 1. Por eso, para la respuesta, el experimento usa siempre la ec. 7.12.

## 3. Lo que no se sabe y se barre

- **Profundidad interior:** de 2 a 40 cm.
- **Lado interior:** 89 mm, la separación de la matriz. Es una cota superior, con paredes de espesor nulo. Con
  paredes de 12 mm (77 mm interiores) f_C sube entre un 2 y un 12 %, según la profundidad (`unidad`, `lado_m` =
  0,077 en el JSON).
- **Forro:** sin forro, o 12,5 mm en la pared trasera con Rf·d = 3ρ0c. El libro sugiere 12,5 mm para cajas cuya mayor
  dimensión es menor de 0,5 m, y usa Rf·d = 3ρ0c en la Fig. 7.12. No es un material medido.
- **Cajas:** una por unidad, sin acoplamiento trasero entre ellas. Una caja común acoplaría todas las caras traseras a
  través de la compliancia compartida. Además, con 0,71 m de lado tendría modos laterales desde unos 240 Hz. **No se
  evaluó:** haría falta generalizar a 64 pistones la ec. 7.131 (dos pistones en una caja, §7.18).

## 4. Resultados: unidad nominal

PC68-4 con los TS nominales del banco: f_S = 115,3 Hz, Q_TS = 0,85, V_AS = 0,55 L (ajuste LR2 a la medición en aire
libre; la ficha da Q_TS = 0,65). Caja de 89 × 89 mm con forro, 2,83 V, nivel en el eje a 1 m:

| Profundidad | V aire | f_C | Q_TC | Rizado | Nivel a 125 Hz vs pantalla | Tensión a 125 Hz para llegar a Xmax |
|---|---|---|---|---|---|---|
| Pantalla (banco publicado) | — | 115 Hz (f_S) | 0,85 (Q_TS) | — | — | 4,05 V |
| 3 cm | 0,14 L | 200 Hz | 1,40 | 3,5 dB | −4,9 dB | 7,08 V |
| 5 cm | 0,30 L | 174 Hz | 1,25 | 2,7 dB | −2,4 dB | 5,36 V |
| 10 cm | 0,69 L | 149 Hz | 1,08 | 1,7 dB | −0,6 dB | 4,34 V |
| 20 cm | 1,49 L | 133 Hz | 0,98 | 1,1 dB | −0,0 dB | 4,06 V |
| 40 cm | 3,07 L | 123 Hz | 0,93 | 0,8 dB | +0,1 dB | 4,02 V |

- **Ninguna caja da una alineación Butterworth ni Bessel.** En caja cerrada Q_TC > Q_TS (§7.6, ec. 7.59), y aquí
  Q_TS = 0,85 ya supera 0,707. Las cajas de la matriz son Chebyshev con 0,8–3,5 dB de rizado.
- **Por debajo de f_C la caja frena el diafragma:** a 125 Hz y 2,83 V, la excursión baja de 1,40 mm (pantalla) a
  1,06 mm (5 cm). **Por encima de f_C, el pico de Q** sube el nivel hasta 2,3 dB (5 cm, a 200 Hz).
- **Modos axiales.** El primer modo axial (c/2·lz) cae dentro de las bandas (≤ 4 kHz) cuando el aire tiene más
  de 4,3 cm de fondo. El forro de
  12,5 mm lo amortigua solo en parte: la figura muestra una muesca cerca de 900 Hz en la caja de 20 cm. Por encima de
  500 Hz, el nivel se aparta de la pantalla como mucho 0,89 dB en la caja de 20 cm.

![Nivel y excursión con y sin caja](resultados/caja_cerrada.png)

La misma comparación como diferencia con la pantalla. A la derecha, la tensión que lleva la unidad a Xmax, escalando
linealmente la excursión simulada a 2,83 V: con más tensión hay más margen.

![Diferencia de nivel con la pantalla y tensión para llegar a Xmax](resultados/caja_cerrada_unidad_comparacion.png)

## 5. Resultados: matriz 8 × 8

Se usa el mismo método publicado: PM robusto recalculado en las 16 bandas, al frente y hacia φ = 40°. El banco con
caja tiene las mismas 7680 unidades sorteadas (misma semilla y σ). La referencia con pantalla reproduce
`acoplamiento_matriz.json` sin diferencia (0,0 dB). Comparación con la pantalla, sin acoplamiento:

| Caja (con forro) | Cambio de la mediana del contraste | Cambio del nivel máximo antes de Xmax (p5), ≤ 200 Hz | Ídem, ≥ 250 Hz | Acoplamiento delantero (c = 1): máx. \|Δ mediana del contraste\| | Ídem: máx. cambio de la excursión p95 |
|---|---|---|---|---|---|
| 5 cm | −0,75 a +0,51 dB | −2,94 a +3,09 dB | ≤ 0,44 dB | 0,14 dB | 0,67 % |
| 10 cm | −0,11 a +0,44 dB | −2,64 a +1,30 dB | ≤ 0,28 dB | 0,25 dB | 0,65 % |
| 20 cm | −0,01 a +0,24 dB | −1,13 a +0,15 dB | ≤ 0,15 dB | 0,22 dB | 0,66 % |
| Pantalla, 2 caras (referencia) | — | — | — | 0,90 dB | — |

![Contraste de la matriz con y sin caja](resultados/caja_cerrada_matriz_contraste.png)

![Nivel máximo antes de Xmax en la matriz con y sin caja](resultados/caja_cerrada_matriz_nivel_xmax.png)

El nivel máximo antes de Xmax es el nivel en la zona brillante cuando el filtro se escala hasta que la unidad con más
excursión llega a Xmax. Se calcula por arreglo y se toma el p5.

- **Contraste y nivel.** La caja solo cambia algo por debajo de 250 Hz, cerca de f_C. Cuanto más pequeña es la caja,
  mayor es el cambio, y en las dos direcciones. A 160 Hz hacia φ = 40° pierde nivel antes de Xmax con las tres cajas
  (hasta −2,94 dB). A 125 Hz hacia φ = 40° gana con la de 5 cm (+3,09 dB).
- **D1.** Con una caja por unidad, el acoplamiento que queda es el de la cara delantera. Su efecto máximo es 0,25 dB
  y 0,67 %: **despreciable** con el criterio fijado antes de calcular (< 0,5 dB y < 5 %). El caso no despreciable de
  §4g (−0,90 dB) corresponde a radiar por las dos caras sin caja.

## 6. Limitaciones

- **Cara delantera en pantalla infinita**, como en el banco publicado. La matriz mide 0,71 m: por debajo de unos
  480 Hz (λ > 0,71 m) un panel finito difracta, y su respuesta pasa a la de una fuente en una caja. El libro describe
  la transición de 6 dB en las ec. 7.33–7.38. No se modela, así que en graves los resultados son optimistas por igual
  con y sin caja.
- **Masa de aire en el ajuste.** Mms se ajusta en aire libre, donde la carga de masa de cada cara es la mitad que en
  pantalla (§7.6, antes de la ec. 7.27). El modelo resta la de pantalla en las dos caras (2·8ρ0a³/3 ≈ 0,11 g de
  2,23 g). Es previo a este trabajo y común a la pantalla y a la caja; mueve f_S y f_C del orden del 1 %. No se
  corrige aquí.
- **No se resta el volumen del altavoz.** El libro lo estima en 0,4 × el diámetro nominal⁴ (§7.6). Para el PC68-4
  (2-1/2″ según la ficha del fabricante) son unos 6,5 cm³: del 0,2 % (40 cm) al 11 % (2 cm) del volumen de aire
  barrido.
- **También se suponen:** paredes rígidas, pistón rígido, sin fugas, pistón cuadrado equivalente y un forro de
  propiedades tomadas del libro.

## 7. Criterio de diseño propuesto (sin mediciones)

En la literatura que se pudo leer no hay un criterio publicado para dimensionar la caja **dentro de un arreglo**. El
criterio de abajo combina tres cosas, y cada punto dice de cuál sale: la teoría del libro, un ejemplo de diseño
publicado y los resultados simulados de este documento. Es una hipótesis de trabajo: no hay mediciones que lo
confirmen.

**Fuentes consultadas:**

| Fuente | Acceso | Qué aporta aquí |
|---|---|---|
| Beranek y Mellow (2012), cap. 7 | Leída | Ec. 7.28, 7.48–7.50, 7.56, 7.59; Tabla 7.2; Q_TC > Q_TS (p. 296); forro de 12,5 mm (p. 302) |
| Zhang, Xiang y Zhu (2024), *Sensors* 24(19), 6277, doi:10.3390/s24196277 | Leída (acceso abierto) | Matriz lineal de 31 altavoces de 1″ con 3,8 cm de separación: "Each driver has an independent cavity with the internal dimensions of 3.6 × 5.8 × 6 cm³". No justifica la caja ni dice si es sellada o si lleva forro |
| Chojnacki (2024), *Sensors* 24(15), 4958, doi:10.3390/s24154958 | Leída (acceso abierto) | Mide una dispersión de parámetros TS de hasta un 20 % entre unidades del mismo modelo. Plantea, sin probarlo, que con cajas individuales esa dispersión podría pesar más |
| Small (1972), "Closed-Box Loudspeaker Systems, Part I: Analysis", *J. Audio Eng. Soc.* 20(10), 798–808 | **No consultada** (de pago) | Origen de la síntesis por Q_TC. Aquí se usan las ecuaciones tal como las da el libro |
| Trabajos de Southampton sobre acoplamiento por la caja en matrices para audio personal | **No accesibles** (el servidor rechaza la descarga) | No se usan |

**Criterio:**

1. **Una caja cerrada por unidad.**
   - Con ella, el altavoz radia por una sola cara y el acoplamiento es despreciable (§5: ≤ 0,25 dB, frente a
     0,90 dB en pantalla con dos caras).
   - Es la única configuración modelada y validada (§2), y la misma topología que usan Zhang et al.
   - Una caja común queda descartada mientras no se modele (§3).
2. **El lado interior lo fija la separación de la matriz.** Es la separación menos las paredes, y la profundidad
   queda como la única variable libre. Zhang et al. muestran el mismo patrón (cavidad de 3,6 cm con 3,8 cm de
   separación). Esto es una restricción geométrica, no un criterio citado.
3. **La profundidad se fija con un tope de Q_TC.**
   - Según el libro, en caja cerrada Q_TC es siempre mayor que Q_TS (p. 296 y ec. 7.59).
   - Con Q_TS = 0,85 no hay alineación Butterworth (0,707) ni Bessel (0,577) posible, así que la respuesta es
     Chebyshev (Tabla 7.2) y el criterio es un tope de rizado.
   - **Se propone un rizado de 2 dB como máximo (Q_TC ≲ 1,1). Este umbral es una decisión del autor, no del libro.**
     Como referencia, el ejemplo del libro para la ec. 7.56 (f_C = 40 Hz) admite hasta Q_TC = 1,37, unos 2,7 dB.
4. **Comprobación transitoria (ec. 7.56, p. 319): Q_TC < ω_C/184.**
   - El libro la da como criterio sugerido.
   - Con estas f_C (≥ 123 Hz), el límite es 4,2 o más y lo cumplen todas las cajas barridas.
   - Aquí no restringe nada: la restricción la pone el tope de rizado.
5. **Forro:** 12,5 mm con Rf·d = 3ρ0c, como sugiere el libro para cajas pequeñas (p. 302). Mientras no se conozca
   el material real, sigue siendo el ejemplo del libro.
6. **Robustez frente a la caja.**
   - Desde 250 Hz, ninguna caja de 5 cm o más cambia el contraste más de 0,12 dB, ni el nivel antes de Xmax más de
     0,44 dB (§5). En esa banda, los resultados no dependen de la caja.
   - Por debajo de 250 Hz sí dependen, así que esas bandas se informan como intervalo entre las cajas evaluadas.

**Profundidad que sale del criterio** (con forro; JSON `unidad`):

| Profundidad | Q_TC, 89 mm | Rizado, 89 mm | ω_C/184, 89 mm | Q_TC, 77 mm | Rizado, 77 mm | ω_C/184, 77 mm |
|---|---|---|---|---|---|---|
| 5 cm | 1,25 | 2,7 dB | 5,9 | 1,35 | 3,2 dB | 6,5 |
| 7,5 cm | 1,14 | 2,1 dB | 5,4 | 1,22 | 2,5 dB | 5,8 |
| 10 cm | 1,08 | 1,7 dB | 5,1 | 1,15 | 2,1 dB | 5,4 |
| 15 cm | 1,01 | 1,3 dB | 4,7 | 1,07 | 1,6 dB | 5,0 |
| 20 cm | 0,98 | 1,1 dB | 4,5 | 1,02 | 1,4 dB | 4,7 |

![Acoplamiento con y sin caja, y rizado frente a profundidad](resultados/caja_cerrada_acoplamiento_criterio.png)

- **Con paredes de espesor nulo (89 mm)** el criterio se cumple desde 10 cm.
- **Con paredes de 12 mm (77 mm interiores)**, 10 cm ya no basta (2,1 dB) y hacen falta unos 15 cm. El espesor de
  pared cambia la recomendación, así que hay que fijarlo junto con la profundidad.

**Qué puede cambiar la recomendación:**

- **Q_TS.** El ajuste da 0,85 y la ficha del fabricante 0,65. Con 0,65, una alineación Butterworth sí sería posible
  (Q_TC > Q_TS no lo impide) y la profundidad cambiaría. La forma del criterio se mantiene; el número depende de
  Q_TS y V_AS, y solo una medición los fija.
- **Dispersión entre unidades.** Con cajas individuales, cada unidad tiene su propio Q_TC. El banco con caja sortea
  Re, Bl, Mms, Cms y Rms en cada unidad, así que los resultados de la matriz (§5) ya incluyen esa dispersión. La
  tabla de esta sección usa la unidad nominal.

## 8. Decisiones del autor

1. **¿Cajas individuales o común?** Solo las individuales están modeladas. Con ellas, D1 se resuelve físicamente
   (c = 1) y el acoplamiento es despreciable.
2. **¿Qué volumen?** Es un compromiso:
   - las cajas pequeñas (≤ 5 cm) suben f_C a 174–224 Hz, dan 2,7–4,2 dB de rizado y cambian el contraste y el nivel
     antes de Xmax hasta ±3 dB por debajo de 250 Hz;
   - desde 20 cm (1,5 L con 89 mm de lado) la unidad se comporta casi como en pantalla (−0,0 dB a 125 Hz, 1,1 dB de
     rizado), pero la matriz sería profunda.

   Alternativas:
   - (a) 10 cm, si la matriz se usará desde 125 Hz: −0,6 dB a 125 Hz y 1,7 dB de rizado;
   - (b) 20 cm o más, si importa reproducir lo publicado: con 20 cm el contraste cambia ≤ 0,24 dB;
   - (c) restringir la matriz a ≥ 250 Hz, donde ninguna caja de las evaluadas cambia el contraste más de 0,12 dB.

   La elección depende del uso y del montaje, que no están definidos. El criterio del §7 acota la elección: con un
   rizado de 2 dB como máximo, 10 cm (paredes finas) o unos 15 cm (paredes de 12 mm).
3. **¿Qué forro?** Hace falta el material real (Rf y espesor) para pasar del ejemplo del libro a un dato.

No se cambió el banco publicado: sigue siendo el de pantalla, porque la caja no está decidida.
