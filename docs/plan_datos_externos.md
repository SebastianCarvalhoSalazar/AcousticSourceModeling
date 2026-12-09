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
| V2 | Ajuste de curvas de impedancia publicadas con el modelo TS + bobina LR2 | Archivos de impedancia con módulo y fase (ZMA o equivalentes) | Que el ajuste y el modelo de bobina sirvan más allá del PC68-4 | Error relativo de \|Z\| < 5 % en la banda del ajuste, el mismo criterio que con el PC68-4. Los TS ajustados se comparan con la ficha, sin exigir coincidencia: la ficha es nominal |
| V3 | Variación entre unidades (σ de Bl, Mms, Cms, Rms, Re) | Artículos que midan varias unidades del mismo modelo | El bloqueo B2 | Solo se usan σ medidos y documentados en la fuente; si no hay, B2 sigue abierto |
| V4 | Sensibilidad del diseño de arreglo al altavoz elegido | Altavoces de V1/V2 que pasen los criterios | Bancos de fuentes y FIR de AcousticBeamforming con otros altavoces: contraste, nivel y entrada máxima por Xmax | Informe comparativo; no hay umbral porque no es una validación |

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
| 3 | Ingesta: lector de archivos de impedancia con pruebas; esquema común de parámetros con unidades | Pendiente |
| 4 | Verificaciones V1–V4 | V1 hecha (resultados abajo); V2–V4 pendientes |
| 5 | Reporte: sección nueva en `auditoria.md`; actualizar B2 si hay σ medidos | Pendiente |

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
  (RECT), y desplazamientos de fs de alrededor de 5 %. Los valores por parámetro están solo en una
  figura alojada en `mdpi-res.com`, que no está permitido en este entorno. Los datos crudos están
  disponibles "a pedido al autor". No cierra B2: son otros altavoces.
- **Laurin y Reichard (2008)**: `www.aes.org` responde 403 a los accesos automáticos. Sigue
  pendiente que el autor consiga el texto.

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
