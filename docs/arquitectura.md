# Arquitectura y plan de trabajo (etapa 3)

## 1. ¿Arquitectura hexagonal?

**No se adopta.** La arquitectura hexagonal (puertos y adaptadores) aísla el dominio de infraestructura intercambiable: bases de datos, APIs, colas o interfaces de usuario. Este proyecto es una biblioteca de cálculo científico:

- No tiene persistencia, ni servicios externos, ni más de una interfaz de entrada.
- La única infraestructura es la lectura de archivos de medición.
- Lo que sí varía son los **modelos físicos**: bobina, tubo y terminación.

Un núcleo con puertos y adaptadores agregaría capas de indirección sin aislar nada que vaya a cambiar. Se elige una **arquitectura en capas** con dependencias en un solo sentido, y **protocolos** (`typing.Protocol`) en los puntos donde hay modelos físicos alternativos:

```
physics      aire, radiación, directividad          (no depende de nada del paquete)
   ↑
models       dos puertos ABCD, transductor, tubo, fuente de Thévenin, sistema completo
   ↑
simulation   Monte Carlo, banco de fuentes y su generador desde configuración (bank_builder, CLI)
validation   métricas, ajuste de parámetros
data         cargadores de mediciones (solo E/S)
visualization  gráficas (matplotlib opcional)
experiments/ scripts reproducibles que generan docs/resultados/ (fuera del paquete)
```

## 2. Principios aplicados

- **Responsabilidad única.** Cada elemento físico es una clase o función con una sola ecuación de referencia, y su docstring cita la fuente.
- **Abierto/cerrado e inversión de dependencias.** `LoudspeakerSystem` recibe objetos que cumplen `VoiceCoilModel`, `RadiationModel` o `Waveguide`. Agregar un modelo, por ejemplo de bobina, no modifica el sistema.
- **Inmutabilidad.** Las dataclasses son `frozen`. Monte Carlo produce copias con `TSParameters.scaled`.
- **Tipado.** `numpy.typing` en las firmas y validación de dominio en `__post_init__` (valores positivos).
- **Modo legacy explícito.** `legacy_system()`, `legacy_srcmodeling()` y `UnflangedLowKa.legacy()` reproducen 2020 sin contaminar los modelos físicos.

## 3. Reproducibilidad y calidad

- `pyproject.toml`: dependencias mínimas `numpy` y `scipy`; `matplotlib` y `pytest` como extras.
- `pytest`: 81 pruebas, en 9 grupos:
  - unitarias por elemento;
  - límites físicos;
  - reproducción del legacy contra salidas de Octave (`SrcModeling.m` y el script del tubo de 1,03 m);
  - balance de potencia de integración;
  - recuperación de parámetros sintéticos;
  - banco de fuentes y su generador desde configuración (contrato de integración; procedencia obligatoria; U = Sd·u_diafragma);
  - consistencia entre documentación y resultados (regeneración de los JSON con tolerancia numérica y cifras citadas en `auditoria.md`);
  - datos externos: catálogo de fichas técnicas, verificaciones V1–V3 y sus figuras (las que necesitan paquetes de Dayton no descargados se limitan a lo que está en el repositorio);
  - mediciones, con la marca `measurement`.
- CI: GitHub Actions (`.github/workflows/tests.yml`) con Python 3.10, 3.12 y 3.13. Se verificó localmente una instalación limpia con Python 3.11.
- Aleatoriedad: siempre con un `numpy.random.Generator` explícito.
- Resultados: `experiments/validacion_pc68.py` y `experiments/validacion_tubo_103.py` regeneran `docs/resultados/validacion_pc68.json`, `validacion_tubo_103.json` y las figuras. Los números citados en `docs/auditoria.md` salen de esos archivos.

## 4. Plan de trabajo

| # | Tarea | Estado | Depende de | Criterio de aceptación | Riesgos y bloqueos |
|---|---|---|---|---|---|
| 1 | Archivar el legacy y abrir el PR | ✅ Hecho (PR #1) | — | Legacy intacto, sin el PDF, con cita y DOI | — |
| 2 | Auditoría científica | ✅ Hecho | 1 | Cada ecuación con su referencia, el código de 2020, el código Python y su estado (`auditoria.md` §2) | B1–B8 abiertos |
| 3 | Paquete en capas y CI | ✅ Hecho | 2 | `pip install -e .[dev]` y `pytest` en verde | — |
| 4a | Núcleo físico y modo legacy | ✅ Hecho | 3 | Golden de Octave reproducido con error < 1e-12; límites físicos verificados | — |
| 4b | Bobina LR2 | ✅ Hecho (PC68-4) | 4a | Mejora fuera de muestra: 2–20 kHz, de 4,83 a 1,12 Ω; tubo > 1 kHz, de 13,3 a 0,43 Ω | Peerless sin medición: se usa el PC68-4 como referencia (decisión del autor) |
| 4c | Tubo con pérdidas (Zwikker–Kosten) | ✅ Implementado; ⚠️ validación parcial | 4a | Límites de Poiseuille y Kirchhoff; resonancia del tubo a +0,3–0,7 % | B1: la carga en fs y la amplitud no concuerdan |
| 4d | Tubo de 1,03 m (`source_data.mat`, `measured_data.mat`) | ✅ Hecho (forma y resonancias); ⚠️ nivel absoluto bloqueado | 4c | Criterio revisado (`auditoria.md` §4.5): forma del espectro en 550–2880 Hz, en la posición documentada del micrófono (30 mm dentro del tubo), mejor que la de 2020. Resultado: 2,19 frente a 3,86 dB. Resonancias −0,58 % en promedio | B8: el cociente entre micrófonos está 16,92 dB fuera del modelo, probablemente por calibración; no hay datos de calibración, solo una nueva medición lo resolvería. B7 resuelto |
| 5a | Banco de fuentes PC68-4 con variabilidad TS (`simulation/source_bank.py`) y propagación en AcousticBeamforming | ✅ Hecho | 4a, 4b | Contrato `.npz` v1 validado en ambos repositorios; pistón en pantalla → 2× monopolo para ka → 0 | Sin acoplamiento mutuo (supuesto) |
| 5b | Monte Carlo de contraste y error de reproducción | ✅ Hecho (simulación) | 5a | Semilla fija; conjuntos de estimación y evaluación separados; barrido σ_Bl de 2 a 30,6 % | B2: los σ siguen sin verificar |
| 5c | Diseño robusto en AcousticBeamforming | ✅ Hecho | 5b | Iguala al mejor Tikhonov elegido a posteriori sin ajustar β (AcousticBeamforming, `docs/auditoria.md`) | Validación experimental del arreglo pendiente |
| 5b | Cadena de diseño de arreglos: `simulation/bank_builder.py` (medición → banco) y `acoustic_beamforming.design` (banco → filtros) | ✅ Hecho (simulación) | 5a | El generador reproduce los bancos publicados (bit a bit con las mismas versiones; 1e-10 relativo entre versiones de SciPy); la herramienta de AcousticBeamforming reproduce su experimento de variabilidad | σ sin verificar (B2); Xmax del PC68-4 no documentado |
| 6 | Documentación sincronizada de ambos repositorios | ✅ Hecho | todas | Índice y matriz de trazabilidad en ambos; `integracion.md` y `referencias.md` idénticos; cifras de la documentación verificadas por pruebas | La identidad entre repositorios se verifica a mano (`diff`), no en CI |
| 7 | Acoplamiento mutuo de radiación entre los altavoces del arreglo | ✅ Evaluado en simulación: despreciable para los filtros del arreglo lineal de 16 (≤ 0,14 dB) y para los filtros publicados de la matriz 8 × 8 (≤ 0,024 dB). En la matriz, con el diseño robusto recalculado y las dos caras acopladas, no es despreciable a 125 Hz (−0,90 dB; §4g). Fases 1–4 opcionales | 5a, 5c | `plan_acoplamiento_mutuo.md` §5–6: integral de Rayleigh validada; sin acoplamiento se recupera `LoudspeakerSystem`; umbrales de comparación fijados antes de calcular | Decisiones D1–D4 del autor; sin medición del acoplamiento real |
| 8 | Caja cerrada detrás de cada unidad (`physics/enclosure.py`) | ✅ Evaluado en simulación (`caja_cerrada.md`): con una caja por unidad el acoplamiento que queda es despreciable (≤ 0,25 dB); la caja cambia contraste y nivel antes de Xmax solo por debajo de 250 Hz | 5a, 7 | Reproduce el cap. 7 de Beranek y Mellow (Tabla 7.2, Fig. 7.12, ec. 7.7, 7.19, 7.28, 7.49–7.50, 7.64); la referencia con pantalla reproduce `acoplamiento_matriz.json` | Volumen, paredes y forro sin decidir; caja común sin modelar; pantalla delantera infinita |

## 5. Contrato con AcousticBeamforming (etapa 5)

Implementado: ver [`integracion.md`](integracion.md), idéntico en los dos repositorios. Los resultados del beamforming con fuentes PC68-4 están en AcousticBeamforming, `docs/auditoria.md` §2.
