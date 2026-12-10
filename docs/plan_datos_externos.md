# Plan: datos externos de altavoces para verificaciones adicionales

Estado: **en curso** (iniciado el 2026-12-09). Alcance decidido por el autor: altavoces de rango
completo de 2 a 4", el tamaño útil para arreglos como el del proyecto (PC68-4, 2,5").

## Objetivo

Hoy el modelo se valida con un solo altavoz medido (PC68-4) y la variación entre unidades usa σ no
verificados (bloqueo B2, [`auditoria.md`](auditoria.md)). Este plan reúne datos publicados de otros
altavoces para cuatro verificaciones. Cada dato que se busque tiene un uso concreto en una de ellas.

| # | Verificación | Datos | Qué valida | Criterio de aceptación (fijado antes de ver los resultados) |
|---|---|---|---|---|
| V1 | Coherencia interna de cada ficha técnica: fs = 1/(2π√(Mms·Cms)), Qes = 2π·fs·Mms·Re/Bl², Qms = 2π·fs·Mms/Rms, Vas = ρc²·Sd²·Cms, Qts = Qes·Qms/(Qes + Qms) | Parámetros TS publicados | El módulo TS del paquete; detecta fichas inconsistentes o con erratas | Diferencia entre el valor publicado y el recalculado menor que la que explica el redondeo de los valores publicados (se calcula por propagación del redondeo, ficha por ficha). Una ficha que no cumple se informa; no se corrige |
| V2 | Ajuste de curvas de impedancia publicadas con el modelo TS + bobina LR2 | Archivos de impedancia con módulo y fase (ZMA o equivalentes) | Que el ajuste y el modelo de bobina sirvan más allá del PC68-4 | Error relativo RMS de \|Z\|, (\|Z_modelo\| − \|Z_medida\|)/\|Z_medida\|, menor que 5 % en la banda del ajuste (10 Hz–20 kHz) con la bobina LR2. Se informa también el máximo y el error fuera de muestra (ajuste en 10 Hz–2 kHz, evaluación en 2–20 kHz), como en `auditoria.md` §4.1. Los TS ajustados se comparan con los de DATS, sin exigir coincidencia |
| V3 | Variación entre unidades (σ de Bl, Mms, Cms, Rms, Re) | Artículos que midan varias unidades del mismo modelo | El bloqueo B2 | Solo se usan σ medidos y documentados en la fuente; si no hay, B2 sigue abierto |
| V4 | Sensibilidad del diseño de arreglo al altavoz elegido | Altavoces de V1/V2 que pasen los criterios | Bancos de fuentes y FIR de AcousticBeamforming con otros altavoces: contraste, nivel y entrada máxima por Xmax | Informe comparativo; no hay umbral porque no es una validación |

Nota sobre el criterio de V2 (2026-12-09, antes de ejecutar V2): la primera versión decía "el
mismo criterio que con el PC68-4", pero el PC68-4 se evaluó con el error RMS en Ω, sin umbral
(`auditoria.md` §4.1). Se precisa la métrica (relativa y RMS, para comparar altavoces de 4 y 8 Ω) y
se mantiene el umbral de 5 %.

## Fuentes, por orden de confianza

- **A. Oficiales:** fichas técnicas y archivos de medición del fabricante o de su distribuidor
  oficial. Por ejemplo, Parts Express publica las fichas de Dayton Audio (`/pedocs/specs/`), y en las
  páginas de producto enlaza "Graphs/FRD/ZMA Data File" (comprobado en la del RS225-8; hay que
  comprobarlo modelo por modelo).
- **B. Literatura revisada por pares:**
  - Laurin y Reichard (2008), AES Conv. 125, paper 7590 (elib 14741): 20 unidades nominalmente
    idénticas. Es la fuente de los σ de la tesis; texto de pago (33 USD para no miembros según el
    buscador). Pendiente: el autor decide si lo consigue.
  - Chojnacki (2024), *Sensors* 24(15), 4958, DOI 10.3390/s24154958: 10 unidades de cada tipo de
    microaltavoz, con la dispersión expresada como coeficiente de variación y su efecto en arreglos.
- **C. Comunidad** (archivos de foros, curvas trazadas desde gráficas): solo como referencia
  secundaria, marcada como tal y nunca como dato oficial.

- **Fuente de método (no de datos de nuestros altavoces): notas de aplicación de Klippel GmbH**
  (fabricante de sistemas de medida), consultadas el 2026-12-09. Son documentos técnicos del
  fabricante, no revisados por pares; se apoyan en normas IEC (62458, 62459, 60268-21). Se usan
  para definiciones y procedimientos, nunca como medición de los altavoces del catálogo:
  - AN 4 (rev. 1.1): Xmax según IEC 62458, el desplazamiento de pico al que la THD o la distorsión
    de modulación d2/d3 llega al 10 %, con dos tonos (f1 = fs, f2 = 8,5·fs, amplitudes 4:1) al
    aire libre. Es la referencia para leer la columna `xmax_definicion`: un Xmax sin criterio
    declarado (PC68-4), un "excursion limit" (Visaton) o un recorrido lineal geométrico (SB
    Acoustics) no son equivalentes a esta definición.
  - AN 5 (rev. 1.2, 22-05-2026): límites de desplazamiento xBl (Bl al 82 %), xC (Cms al 75 %),
    xL (10 % de la impedancia a 8,5·fs) y xD (Doppler, d2 = 10 %).
  - AN 25 (19-12-2022): Re, Bl y Mms casi no dependen de las condiciones de medida; Cms y fs
    varían 10–20 % con el nivel de excitación y hasta 50 % al subir la temperatura a 40 °C.
  - AN 42 (rev. 1.2, 22-10-2025): variación entre unidades de fs, Mms y Cms en cuatro modelos sin
    identificar, expresada como intervalo ±2σ (ICI). En σ: fs 1,8 % y 0,7 % en dos modelos de 4"
    (10 y 17 unidades); fs 3,3 %, Mms 2,6 % y Cms 6,9 % en uno de 6,5" (12 unidades). La repetición
    de la medida en una misma unidad varía unas 10 veces menos. **No informa la variación de Bl**,
    así que no cierra B2; solo da el orden de magnitud de fs, Mms y Cms en otros altavoces.
  - AN 32 (24-09-2024): medición de Sd con un volumen cerrado (principio del pistófono). Hoy Sd sale
    de la ficha.

## Almacenamiento

Mientras no se confirmen los términos de uso de cada fuente, el repositorio guarda solo **enlaces,
fecha de consulta, hash SHA-256 del archivo y parámetros transcritos o derivados**, no los archivos
de terceros. Los archivos se descargan a una carpeta local ignorada por git cuando una verificación
los necesita.

## Fases

| Fase | Contenido | Estado |
|---|---|---|
| 0 | Acceso de red a las fuentes | Hecho (2026-12-09): se permitieron `www.aes.org`, `pmc.ncbi.nlm.nih.gov`, `www.mdpi.com`, `sbacoustics.com`, `www.tb-speaker.com` y `www.visaton.de`. `www.parts-express.com` ya estaba. `www.daytonaudio.com` está permitido, pero el sitio rechaza los accesos automáticos (HTTP 403) |
| 1 | Catálogo `data/external/catalogo_2a4.csv`: fabricante, modelo, tamaño, URL, fecha, tipo de fuente (A/B/C), qué datos hay (TS, impedancia con o sin fase, Xmax y su definición, montaje, método) | Primera versión (2026-12-09): 13 altavoces de 4 fabricantes (Dayton Audio, SB Acoustics, Tang Band, Visaton), todos de clase A |
| 2 | Descarga con procedencia (hash, términos de uso) | Hashes registrados en el catálogo; términos de uso sin revisar (no se guardan los archivos) |
| 3 | Ingesta: lector de archivos de impedancia con pruebas; esquema común de parámetros con unidades | Lector ZMA hecho (`data/loaders.py::parse_zma`, con pruebas). El esquema común queda para cuando haya otro formato |
| 4 | Verificaciones V1–V4 | V1, V2 y V4 hechas (resultados abajo); V3: análisis de la tabla de la tesis hecho (abajo), sin fuentes que den σ de Bl verificable |
| 5 | Reporte: sección nueva en `auditoria.md`; actualizar B2 si hay σ medidos | Hecho (2026-12-10): `auditoria.md` §7 y filas B2 y B6. No hay σ medidos, así que B2 sigue abierto |

## Límites asumidos

- Los valores de una ficha son nominales o típicos, normalmente de una unidad, con condiciones de
  medición distintas entre fabricantes (nivel de excitación, montaje, masa o volumen añadido). V2
  compara el modelo con un dato publicado; no reemplaza mediciones propias.
- Una ficha no da variación entre unidades: solo la literatura (V3) o mediciones propias.
- Una curva trazada desde una gráfica agrega error de digitalización y no tiene fase fiable: no
  sirve para V2.

## Hallazgos de la fase 1

- **Procedencia de `PC68-4_dats.txt`.** El archivo de impedancia del PC68-4 que estaba en
  `legacy/validacion_ver10_2020/` desde 2020, descrito como "digitalizado" desde la ficha, es
  idéntico byte a byte al `ZMA/PC68-4.zma` del paquete oficial de Dayton Audio (revisión del
  14/8/2017): es la impedancia medida por el fabricante con DATS, al aire libre y a 0,280 Vrms, con
  fase. Corregido en [`datos.md`](datos.md). Permite V2 con el PC68-4 sin descargar nada más, y
  comparar la unidad medida por Dayton con la medida por el proyecto en REW (Re 3,80 frente a
  4,73 Ω; Bl 2,35 frente a 2,58 T·m; Mms 1,72 frente a 2,16 g). La diferencia no se atribuye todavía
  a una causa: puede ser variación entre unidades, el montaje o el método (masa añadida).
- **Paquetes de datos de Dayton Audio.** Los de PC68-4, PC83-4 y PS95-8 se descargaron: traen ZMA
  con fase (DATS, aire libre, 0,280 Vrms, tras 4 h de rodaje según su readme), respuesta en frecuencia
  a 0°, 15°, 30° y 45° (FRD) y los TS de DATS con más cifras que la ficha. Para los demás modelos de
  Dayton no se pudo ver la página del producto: Parts Express responde con una comprobación de
  JavaScript a los accesos automáticos, y no se intenta eludirla.
- **Chojnacki (2024)** (CC BY 4.0): midió 10 unidades de cada uno de cinco microaltavoces (más
  pequeños que 2"; fuera del alcance de este catálogo) con el método de masa añadida. El texto
  informa coeficientes de variación de casi 20 % en Mms y 10 % en Cms (CDMG), 17 % en Cms y 8 % en Bl
  (RECT), y desplazamientos de fs de alrededor de 5 %. Los valores por parámetro están solo en la
  Fig. 6; en la copia del PDF de `pdfs.semanticscholar.org` (leída el 2026-12-10) las barras de Bl
  de los cinco modelos quedan por debajo del 10 %. Los datos crudos están disponibles "a pedido al
  autor". Su referencia [5] es Laurin y Reichard (2008), que resume como "the typical variation in
  parameters may reach 5–15%". No cierra B2: son otros altavoces y la cita es indirecta, pero
  σ_Bl = 30,6 % queda muy por encima de ambas fuentes.
- **Laurin y Reichard (2008)**: `www.aes.org` responde 403 a los accesos automáticos. Sigue
  pendiente que el autor consiga el texto.

## V4: el diseño de arreglo con otros altavoces

`experiments/bancos_v4.py` genera, con la misma ruta que los bancos del proyecto, un banco para
cada altavoz que pasó V2 (PC68-4, PC83-4 y PS95-8, ajustados a las impedancias de Dayton), con
los mismos σ que `pc68_sigma_bl_306` y la misma semilla; Sd es el de la ficha. AcousticBeamforming
(`experiments/altavoces_v4.py`, `docs/auditoria.md` §2f) diseña con cada uno el arreglo de
`diseno_pc68_xmax.json` con el Xmax de su ficha. Los dibujos de las fichas fijan qué separaciones
son posibles: el PC68-4 mide 68 mm de ancho exterior, el PC83-4 83 mm y el PS95-8 Ø 98,2 mm, que no
cabe con los 89 mm del proyecto; por eso se comparan 89 y 100 mm.

Resultados (d = 100 mm): el contraste a 1 kHz es el mismo con los cuatro bancos (16,42–16,43 dB);
lo fija la geometría (con 89 mm, 15,51 dB, y aliasing desde 1928 Hz en vez de 1716 Hz). El nivel
máximo que permite Xmax a 160 Hz es 4,42 dB mayor con el PC83-4 y 5,53 dB mayor con el PS95-8 que
con el PC68-4, y a 125 Hz ninguno se acerca a 1 Pa. La unidad del PC68-4 medida por el proyecto
necesita 2,47 dB más tensión que la de Dayton para el mismo nivel, por sus Re y Mms mayores.
Lectura: con σ iguales, elegir otro altavoz de este tamaño cambia el nivel en graves y la
separación posible, no el contraste. No es una validación: no hay umbral.

## V3: la tabla de σ de la tesis (`experiments/tabla_sigma_tesis.py` → `resultados/tabla_sigma_tesis.json`)

Figura: `resultados/v3_tabla_sigma.png` (`experiments/figuras_v2_v3.py`, que solo dibuja el JSON).

La Fig. 31 de la tesis ("Valores promedio y su variación estadística de los 20 altavoces medidos"),
vista en una captura aportada por el autor el 2026-12-09, es la fuente directa de
`LEGACY_SIGMA_REL`: Bl 30,6 %, Re 0,73 %, Mms 5,12 %, Cms 7,57 % y Rms 7,47 % coinciden con sus
filas. Para Rms la tesis tomó la fila "Rms = ω·m/Qes" (7,47 %), cuya fórmula usa Qes donde
físicamente va Qms; la fila Rm (7,95 %) es la que cumple Rm = 2π·fs·Mms/Qms. La tesis atribuye los
datos a Laurin y Reichard (2008), cuyo texto no se ha podido leer: no se sabe si la tabla coincide
con el artículo. Se transcribió en el script; la captura no se guarda.

El altavoz de la tabla tiene Sd = 146,38 cm², fs = 48,08 Hz y Xmax = 5 mm: no es el PC68-4
(Sd = 21,2 cm²) ni el Peerless de la tesis. Usar sus σ para el PC68-4 ya era un supuesto de
transferencia.

**Promedios.** fs = 1/(2π√(Mms·Cms)), k = 1/Cms, Vas = ρc²·Sd²·Cms, Rm = 2π·fs·Mms/Qms y
Qts = Qms·Qes/(Qms + Qes) se cumplen dentro de 0,51 %. |Zmax| = Re + Bl²/Rm (−6,98 %) y
Bl = √((|Zmax| − Re)·Rm) (+4,17 %) se desvían algo más, lo esperable al promediar cantidades no
lineales con tanta dispersión. Pero **Qes no es coherente con Bl**: 2π·fs·Mms·Re/Bl² da 0,866 y
Qms·Re/(|Zmax| − Re) da 0,802, frente a los 6,825 publicados (−87 %). En consecuencia Qts = 3,318
tampoco lo es.

**Dispersiones** (normales independientes; la tabla no da correlaciones):

| Relación | Implicado por la tabla | Publicado |
|---|---|---|
| σ de Qes que implica σ_Bl = 30,6 % | 61,3 % (primer orden); 74,1 % (dispersión robusta, Monte Carlo) | 7,77 % |
| σ de \|Zmax\| que implica σ_Bl = 30,6 % | 54,1 % (Monte Carlo) | 42,9 % |
| σ de Bl que implica σ de \|Zmax\| = 42,9 % | 24,4 % (primer orden); 25,0 % (Monte Carlo) | 30,6 % |
| σ de Bl que haría falta para σ de Qes = 7,77 % | 3,1 % (primer orden) | 30,6 % |

Lectura: la tabla contiene dos bloques incompatibles entre sí. Bl y |Zmax| son coherentes entre
ellos (Bl parece derivado de |Zmax|) y dan σ_Bl ≈ 25–31 %; Qes y Qts tienen dispersiones de
7–8 %, que solo son posibles con σ_Bl ≈ 3 %. Una variación de |Zmax| de 42,9 % con Re al 0,73 % y
Qms al 8,36 % exige que Bl² varíe en torno al 49 %; si los Qes publicados fueran correctos,
|Zmax| − Re = Re·Qms/Qes variaría alrededor de 11 %. Sin el artículo no se puede saber qué bloque
es el correcto (puede haber un error en el artículo, en la transcripción de la tesis o en la
medición de |Zmax|). **B2 sigue abierto**, y el intervalo de σ_Bl que es compatible con alguna
lectura de la tabla, ≈ 3–31 %, coincide con el barrido de sensibilidad propuesto en
`auditoria.md` (2–30 %).

**Impacto en el diseño.** AcousticBeamforming ya tenía bancos con σ_Bl = 2, 5, 10 y 30,6 %. Su
experimento `sigma_bl_desajuste.py` diseña el PM robusto con cada σ y lo evalúa con cada otro, en
las 16 bandas: suponer 10 o 30,6 % acota el peor aumento del error en ≈ 24 % y la pérdida de
contraste en menos de 1 dB, mientras que suponer 2 o 5 % puede costar hasta +108 % y 3,2 dB si el σ
real es 30,6 %. Por eso se mantiene 30,6 % como valor de diseño conservador. Lo que no se puede
fijar sin un σ verificado es el desempeño que se promete: se informa como intervalo sobre el
barrido. El autor confirmó esta decisión el 2026-12-10, y AcousticBeamforming la aplica en su
herramienta de diseño (`evaluation_banks`; su `docs/auditoria.md` §2g). Es una decisión de diseño:
B2 sigue abierto.

## Resultados de V2 (`experiments/ajuste_impedancias.py` → `resultados/ajuste_impedancias.json`)

Figura: `resultados/v2_impedancias.png` (`experiments/figuras_v2_v3.py`: repite el ajuste para dibujar las curvas y no escribe la figura si el error RMS no coincide con el del JSON).

Datos: ZMA de los paquetes oficiales de Dayton Audio (DATS, aire libre, 0,280 Vrms, 1 Hz–20,6 kHz,
344 puntos). El del PC68-4 es el del repositorio; los del PC83-4 y el PS95-8 se leen del paquete
descargado, con su SHA-256 comprobado. Bl se fija al valor de DATS del mismo paquete (2,351, 2,872 y
3,858 T·m), porque la impedancia sola no lo identifica; el paquete no dice cómo midió DATS Bl. Banda
del ajuste: 10 Hz–20 kHz (263 puntos). Error relativo de |Z| en %:

| Altavoz | Parámetros DATS, inductor ideal (sin ajuste) | Inductor ideal ajustado | LR2 ajustado: RMS (máximo) | LR2 fuera de muestra, 2–20 kHz | LR2 con Re fijo (DATS) | Criterio (RMS < 5 %) |
|---|---|---|---|---|---|---|
| PC68-4 | 53,05 | 10,82 | **3,00** (10,00 a 19,5 kHz) | 8,03 | 3,76 | Cumple |
| PC83-4 | 126,28 | 12,18 | **2,59** (8,10 a 13,8 kHz) | 5,14 | 3,05 | Cumple |
| PS95-8 | 133,58 | 11,78 | **2,17** (7,00 a 128 Hz) | 2,76 | 2,35 | Cumple |

Lectura:

- **El modelo LR2 generaliza a otros dos altavoces de la misma familia de fichas**: cumple el
  criterio en los tres y divide entre 3,6 y 5,4 el error del inductor ideal ajustado.
  Con el Le de la ficha y un inductor ideal el error es de 53–134 %: el Le publicado no sirve para
  modelar la impedancia a alta frecuencia, como ya se vio con el PC68-4 (`auditoria.md` §4.1).
- **Fuera de muestra el LR2 empeora**: ajustado en 10 Hz–2 kHz y evaluado en 2–20 kHz, el error es
  de 2,8–8,0 %; en el PC68-4 supera el 5 % (el criterio se fijó sobre la banda del ajuste, así que
  se cumple, pero la extrapolación de la bobina a alta frecuencia no está garantizada).
- **Sesgo en Re.** Con Re libre, el ajuste da Re 2,5–5,4 % mayor que el valor en continua (DATS,
  cercano a la mediana de |Z| entre 3 y 10 Hz: 3,825, 3,951 y 7,089 Ω) y sobrestima |Z| en 10–30 Hz
  entre 1,3 y 3,1 % en promedio. El ajuste sube Re para compensar el error de la bobina por encima
  de 300 Hz (con Re fijo, el error en 300 Hz–20 kHz sube en los tres): es una limitación del
  modelo LR2 con Re constante, no un dato del altavoz. Con Re fijo en el valor de DATS el error sube poco (2,35–3,76 %) y los TS ajustados quedan cerca de DATS
  (Qts 0,652, 0,536 y 0,731 frente a 0,646, 0,538 y 0,721). El ajuste del PC68-4 medido por el
  proyecto tenía el mismo sesgo (Re 4,88 frente a 4,73 Ω de REW, +3,2 %).
- **Dos unidades del PC68-4.** El |Z| a 3–10 Hz de la unidad medida por Dayton es 3,825 Ω y el de
  la unidad medida por el proyecto en REW es 4,77 Ω (mediana de `ZE_Aire_Libre_5gr.txt`): una
  diferencia de 0,94 Ω (+25 %) en la medida directa, no en un ajuste. Por temperatura del cobre
  (α ≈ 0,393 %/K) exigiría unos 63 K de calentamiento, inverosímil en pequeña señal; según AN 25,
  Re no depende de las condiciones de medida. Quedan dos explicaciones sin poder distinguirlas:
  variación entre unidades o una resistencia en serie no compensada en la cadena de medida del
  proyecto (cables, pinzas, resistencia de referencia). Medir con un óhmetro la resistencia en
  continua de la unidad del proyecto, en sus terminales, las separaría.

## Resultados de V1 (`experiments/coherencia_fichas.py` → `resultados/coherencia_fichas.json`)

57 comprobaciones en 13 fichas; 9 no cumplen la tolerancia de redondeo:

| Altavoz | Magnitud | Publicado | Recalculado | Diferencia | Tolerancia | Lectura |
|---|---|---|---|---|---|---|
| Dayton PC68-8 | Vas (de Sd y Cms) | 1,3 L | 0,67 L | −48,5 % | 7,8 % | Incoherente. fs sí es coherente con Mms y Cms, así que el valor aislado es Vas |
| Dayton ND91-4 | Vd = Sd·Xmax | 12,2 cm³ | 14,0 cm³ | +14,6 % | 1,7 % | Vd corresponde a Xmax = 4,0 mm, no a los 4,6 mm publicados; no se puede saber cuál es el correcto |
| Dayton ND91-4 | Vas (de Sd y Cms) | 1,4 L | 1,26 L | −10,1 % | 7,4 % | Incoherente |
| Visaton B 80 | Qes (de fs, Mms, Re, Bl) | 0,69 | 0,742 | +7,5 % | 4,0 % | Incoherente; puede deberse a otra definición de Mms o de Re |
| Visaton B 80 | Vas (Cms derivada) | 1,8 L | 1,57 L | −12,7 % | 8,7 % | Incoherente |
| Visaton FRS 8 M | Qes | 0,58 | 0,636 | +9,7 % | 7,2 % | Incoherente |
| Tang Band W3-1878 | fs (de Mms y Cms) | 75 Hz | 77,4 Hz | +3,1 % | 1,9 % | Incoherente, leve. La misma ficha da Xmax = 4 mm en el texto y 4,2 mm en la tabla |
| Dayton PS95-8 | Vas | 0,94 L | 0,898 L | −4,52 % | 4,52 % | En el borde de la tolerancia |
| Tang Band W3-1364SA | fs | 105 Hz | 105,7 Hz | +0,65 % | 0,64 % | En el borde de la tolerancia |

Lectura: las fichas sirven como datos nominales, pero no como verdad sin revisar. Antes de usar
una ficha en V2 o V4 hay que mirar su resultado de V1. Qts es coherente con Qes y Qms en las 13.
