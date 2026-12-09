# Datos externos

Catálogo de altavoces publicados para las verificaciones de
[`docs/plan_datos_externos.md`](../../docs/plan_datos_externos.md).

## `catalogo_2a4.csv`

Una fila por altavoz de rango completo de 2 a 4". Los parámetros están **transcritos tal como los
publica la ficha**, con sus cifras y su redondeo (la verificación V1 usa el número de decimales como
incertidumbre de redondeo). Un campo vacío significa que la ficha no lo publica.

| Columna | Contenido |
|---|---|
| `clase_fuente` | A: ficha o archivo del fabricante o de su distribuidor oficial; B: literatura revisada por pares; C: comunidad |
| `url_ficha`, `sha256_ficha` | Ficha técnica en PDF y hash SHA-256 del archivo descargado el día `consultado` |
| `url_datos`, `sha256_datos`, `datos_impedancia` | Paquete de datos de medición (si existe) y qué contiene. "no comprobado": no se pudo ver la página del producto |
| `re_ohm` … `vd_cm3` | Parámetros TS en las unidades de la columna; `vas_unidad` es L o ft3, como en la ficha |
| `xmax_mm`, `xmax_definicion` | Xmax en un sentido y cómo lo define la ficha. Un "excursion limit" no se trata como Xmax lineal |
| `spl_dB`, `spl_referencia` | Sensibilidad publicada y su referencia (2,83 V o 1 W a 1 m) |

## Qué no se guarda

Los PDF y los paquetes de datos son de los fabricantes. Mientras no se confirmen sus términos de
uso, el repositorio guarda solo el enlace, la fecha, el hash y los valores transcritos. Para
reproducir una verificación que necesite un archivo, se descarga a `data/external/descargas/`
(ignorada por git) y se comprueba su hash.

La excepción es `legacy/validacion_ver10_2020/PC68-4_dats.txt`, que ya estaba en el repositorio
desde 2020: es idéntico al `ZMA/PC68-4.zma` del paquete oficial de Dayton Audio
(ver [`docs/datos.md`](../../docs/datos.md)).
