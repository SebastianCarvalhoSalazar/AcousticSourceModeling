# Procedencia de los datos

| Archivo | Qué es | Origen | Uso (lectores del paquete vía `experiments/datos_tesis.py`; los datos no van en el paquete) |
|---|---|---|---|
| `legacy/validacion_ver10_2020/ZE_Aire_Libre_5gr.txt` | Impedancia del Dayton PC68-4 al aire libre: f [Hz], \|Z\| [Ω], fase [°]; 65 534 puntos, 0,336 Hz – 22,05 kHz | Medición REW del proyecto (2020), carpeta Ver.10 de Drive | `pc68_free_air()` (lector REW); ajuste del LR2 |
| `legacy/validacion_ver10_2020/ZE_Tubo_20.6CM.txt` | Ídem, con tubo en la cara delantera: sellado, acoplado solo al diafragma, longitud 20,6–20,7 cm (según el autor de la medición), radio 32,5 mm (según `Matriz_Total.m`). Foto del montaje en la tesis (Fig. 27): brida transparente con varillas roscadas, tubo blanco, extremo libre sin pestaña; tubo de PVC con pared de unos 3–4 mm (dato aproximado del autor, dic. 2026; B1) | Ídem | `pc68_tube_206()` (lector REW); retención (holdout) |
| `legacy/validacion_ver10_2020/PC68-4_dats.txt` | Impedancia del PC68-4 medida por el fabricante: f [Hz], \|Z\| [Ω], fase [°]; aire libre, 0,280 Vrms, sistema DATS de Dayton Audio | Carpeta Ver.10 de Drive. Es idéntico byte a byte (SHA-256 `06952757…2103e53`) al `ZMA/PC68-4.zma` del paquete de datos oficial de Dayton Audio, revisión del 14/8/2017 ([Parts Express](https://www.parts-express.com/pedocs/tech-docs/295-150--dayton-audio-pc68-4-data-file.zip), consultado el 2026-12-09). Hasta esa fecha se describía como "digitalizada" desde la ficha: no lo es | `pc68_dayton_zma()` (lector ZMA); impedancia del PC68-4 en V2 (`experiments/ajuste_impedancias.py`) |
| `legacy/validacion_ver10_2020/source_data.mat`, `measured_data.mat` | Tubo de acrílico de 1,03 m, diámetro interior de 25 mm, excitado por un driver de compresión SAMMI NSU-50N: fuente de Thévenin (Ps, Zs, complejos) y autoespectros \|p\|² del micrófono de 1/4" **a 30 mm dentro del tubo** (`p_mouth`, pese al nombre) y del de 1/2" a 0,5 m en el eje, en cámara anecoica (`p_farfield`). Vectores 1×3200, de 1 a 3200 Hz | Datos del curso (MAT-file de MATLAB 5.0, 17 de octubre de 2019), carpeta Ver.10 de Drive. Montaje según el enunciado "Proyecto Final - V2.pdf" (Drive del proyecto): caracterización en tubo de impedancia (Jang e Ih, 1998), confiable entre 550 y 2880 Hz, a 21 °C. Calibración absoluta de los micrófonos inexistente (B8) | `tube_103()` (`load_tube_measurement`, f = 1..3200 Hz); `experiments/validacion_tubo_103.py` |
| `tests/golden/legacy_tubo_103.csv` | Salidas de `Lossles_And_Lossly_Transmission_Line.m` (Octave 8.4, sin modificar): SPL en la boca y a 0,5 m, sin pérdidas y viscoso, una de cada 7 frecuencias | Generadas en 2026 con `tests/golden/generar_golden.m` | `tests/test_tubo_103.py` |
| `tests/golden/legacy_srcmodeling_peerless_l000.csv`, `..._l207.csv` | Salidas de `SrcModeling.m` (Octave 8.4) con los valores del Peerless de `Main.m`, Vg = 2,83 V, una de cada 7 frecuencias entre 22 Hz y 22 627 Hz | Generadas en 2026 a partir del código legacy (comando en el encabezado de cada CSV) | `tests/test_legacy_golden.py` |

Para las mediciones REW no hay registro de:

- **Temperatura**: se supone 24,6 °C, el valor de `Matriz_Total.m`.
- **Nivel de excitación.**
- **Material del tubo y transición entre el diafragma y el tubo.**

Para el tubo de 1,03 m, el enunciado del curso documenta el montaje y las condiciones (21 °C, ρ = 1,2041 kg/m³). No hay calibración absoluta de los dos micrófonos ni normalización documentada de los autoespectros (el autor confirmó en dic. 2026 que esos datos no existen), y sus niveles no son coherentes entre sí: el nivel absoluto solo podría validarse con una nueva medición (B8).

Ver los bloqueos B1, B5, B7 y B8 en [`auditoria.md`](auditoria.md).

El **PC68-4 es el altavoz de referencia** del proyecto desde diciembre de 2026, por decisión del autor, porque es el único con mediciones.

Parámetros TS usados:

- **PC68-4 (REW, masa añadida de 5 g)**, de `Matriz_Total.m`: Re = 4,73 Ω medido (el script usa 3,8), Le = 0,304 mH, Mms = 2,16 g, Cms = 0,873 mm/N, Rms = 0,550 N·s/m, Bl = 2,579 T·m, Sd = 21,2 cm². Las variantes con masas de 1, 2 y 3 g están comentadas en el mismo archivo.
- **PC68-4 (ficha técnica del fabricante)**, [Dayton Audio, distribuida por Parts Express](https://www.parts-express.com/pedocs/specs/295-150--dayton-audio-pc68-4-specifications.pdf), consultada el 2026-12-09: Re = 3,8 Ω, Le = 0,29 mH, fs = 117,1 Hz, Qms = 2,49, Qes = 0,87, Qts = 0,65, Mms = 1,7 g, Cms = 1,07 mm/N, Sd = 21,2 cm², Vd = 4,2 cm³, Bl = 2,4 T·m, Vas = 0,7 L, **Xmax = 2,0 mm**, 86,1 dB a 2,83 V/1 m. Son valores nominales: el modelo usa los medidos (línea anterior) y de la ficha solo toma Xmax, que no se midió. Vd = Sd·Xmax confirma que Xmax es la excursión de pico en un sentido. La ficha no dice con qué criterio de distorsión define Xmax. El valor Re = 3,8 Ω que usa `Matriz_Total.m` coincide con el de esta ficha.
- **Peerless TA6FD00-04 (datasheet de Tymphany)**: Re = 3,4 Ω, Le = 0,02 mH, Bl = 1,93 T·m, Mms = 1,43 g (`Main.m` usa 1,4 g), Cms = 907,7 µm/N, Sd = 15,2 cm², fs = 140 Hz ±15 %, 83,9 ±1 dB, Xmax = 1,0 mm. El datasheet no da Rms con ese nombre; se usa 0,4282 N·s/m del código de 2020.
