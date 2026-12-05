# Código legacy (2019–2020): MATLAB original

Esta carpeta guarda el código MATLAB del proyecto de grado *"Evaluación del efecto de la variabilidad de los parámetros Thiele Small en un arreglo lineal de altavoces a través de un modelo analítico de fuente acústica"*, de Sebastian Carvalho Salazar y Felipe Carvajal Sánchez. El código es de Sebastian Carvalho Salazar, Felipe Carvajal y Sebastián López Mejía, como figura en sus encabezados.

Los archivos se copiaron **sin modificar** desde la carpeta de Drive del proyecto. Una excepción: los tres scripts de `repo_2023/` estaban en la raíz de este repositorio y se movieron aquí. Este código se conserva como referencia histórica y **no se mantiene**. El desarrollo nuevo irá en `src/` (Python).

Referencia de la tesis: S. Carvalho Salazar y F. Carvajal Sánchez (2020), DOI [10.13140/RG.2.2.25151.74407](https://doi.org/10.13140/RG.2.2.25151.74407). El PDF de la tesis no se incluye en el repositorio.

## Contenido

| Carpeta | Origen (Drive) | Contenido |
|---|---|---|
| `repo_2023/` | Raíz de este repositorio (2023) | `Source_Modeling_with_Thiele_Small_Parameters.m`, `Directivity_Pattern.m`, `Piston_Synthesis.m`. Se ejecutan en ese orden, en la misma sesión. |
| `main_final_2020/` | `MAIN FINAL.zip` | Código final modular de la tesis: `Main.m` llama a `TSD`, `SrcModeling`, `SrcSynthesis` y `DirectivityPattern`. `PLT*` y `*Comparison` generan gráficas y métricas. |
| `validacion_ver10_2020/` | `Ver.10` y datos del tubo | Validación del modelo contra mediciones (ver detalle abajo). |
| `analisis_2020/` | `Main Codes` y animación | `TSVariation.m`: convergencia de media y σ de la variación aleatoria. `Statistic_Metrics_I.m` y `Statistics_Metrics_II.m`: métricas de comparación. `Animation.m`: animación del campo sonoro. |
| `cad_2019/` | `CAD.zip` | Planos `.dwg` de la caja de medición (agosto–septiembre de 2019). No se incluyeron los `.bak`. |
| `validacion_2026/` | Nuevo | Validación independiente del código legacy: pruebas, resultados y compatibilidad con Octave. Ver [`validacion_2026/VALIDACION.md`](validacion_2026/VALIDACION.md). |

Contenido de `validacion_ver10_2020/`:

- **Scripts**: `Matriz_Total`, `Predicted_Vs_Measured`, `Transfer_Function`, `Lossles_And_Lossly_Transmission_Line` y `Mesh_with_Different_Longitudes_of_WaveGuides`.
- **Mediciones REW de impedancia del Dayton PC68-4**: `ZE_Aire_Libre_5gr.txt` (al aire libre) y `ZE_Tubo_20.6CM.txt` (con tubo de 20,6 cm). Columnas: frecuencia [Hz], \|Z\| [Ω], fase [°].
- **Curva del datasheet**: `PC68-4_dats.txt` es la curva de impedancia del datasheet del PC68-4, digitalizada.
- **Tubo de 1,03 m**: `source_data.mat` (Ps, Zs de la fuente) y `measured_data.mat` (`p_mouth`, `p_farfield`, autoespectros), usados por `Lossles_And_Lossly_Transmission_Line.m`.

## Cómo ejecutarlo

Requiere MATLAB (el código usa `polarplot`, `yyaxis`, `string`, `writematrix`, `round(x,n)`, `legend(...,'NumColumns',...)`).

Para ejecutarlo en GNU Octave (probado con 8.4) hay funciones de compatibilidad en `validacion_2026/octave_compat/`. Las gráficas que usan APIs exclusivas de MATLAB fallan, pero los cálculos terminan.

Dependencias manuales que conviene conocer:

- `Matriz_Total.m` usa la variable `ZE_LOAD_20CM` (su vector de frecuencias). Esa variable se carga en `Predicted_Vs_Measured.m`, así que hay que cargarla antes: `ZE_LOAD_20CM = load('ZE_Tubo_20.6CM.txt');`.
- `Matriz_Total.m` tiene `l = 0` (aire libre) activo y `l = 0.207` comentado. Hay que cambiarlo según la medición que se quiera comparar.
- `Statistic_Metrics_I.m` y `Statistics_Metrics_II.m` leen archivos `.mat` de corridas anteriores (`Pruebas\...`) que **no** están incluidos.
- `Animation.m` lee `X.mat`, `Y.mat`, `P.mat`, `src.mat`, `X_s.mat` y `Y_s.mat`, que **no** están incluidos.

## Advertencias

La validación de 2026 encontró errores de implementación que afectan resultados de la tesis. El más importante es el **índice de directividad, que está subestimado 3 dB a baja frecuencia**. Ver [`validacion_2026/VALIDACION.md`](validacion_2026/VALIDACION.md) antes de reutilizar resultados o fórmulas de este código.
