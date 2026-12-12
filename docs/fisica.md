# Física del modelo

Convención temporal e^{jωt}, fasores RMS y unidades SI. Cada ecuación indica su referencia, su rango de validez y la prueba que la verifica. La trazabilidad frente al código de 2020 está en [`auditoria.md`](auditoria.md) §2, y la bibliografía en [`referencias.md`](referencias.md).

## 1. Aire (`physics/air.py`)

| Magnitud | Expresión | Prueba |
|---|---|---|
| Densidad | ρ0 = P0/(R_s T), R_s = 287,05 J/(kg·K) | `test_air_reference_values` (1,204 kg/m³ a 20 °C) |
| Velocidad del sonido | c = sqrt(γ R_s T), γ = 1,4 | 343,2 m/s a 20 °C |
| Viscosidad | Sutherland: μ = μ_ref (T/T_ref)^{3/2} (T_ref + S)/(T + S) | 1,716·10⁻⁵ Pa·s a 273,15 K; 184,6·10⁻⁷ a 300 K (±1 %) |
| Número de Prandtl | Pr = 0,71 | — |

Alcance: aire seco ideal; no se modela la humedad. El modo legacy conserva las constantes de 2020, incluida su viscosidad con tendencia térmica invertida.

## 2. Transductor (`models/transducer.py`, `models/twoport.py`)

Cadena ABCD: Z_e → girador Bl → Z_m → transformador Sd → (tubo) → carga de radiación.

- **Bobina ideal**: Z_e = Re + jωLe.
- **Bobina LR2**: Z_e = Re + jωL1 + R2·jωL2/(R2 + jωL2). Beranek & Mellow, cap. 6. Es empírico y sus parámetros se ajustan a una medición.
- **Mecánica**: Z_m = Rms + jωM + 1/(jωCms) + Sd²·Z_A,trasera. M = Mms − n·8ρ0a³/3, con n el número de caras cuya radiación se modela explícitamente (ec. 6.5).
- **Validez**:
  - régimen lineal (excursión ≪ Xmax);
  - pistón rígido: sin modos del diafragma;
  - Bl, Cms y Le constantes con la excursión.
- **Pruebas**: determinantes de los elementos, impedancias reflejadas, balance de potencia (eléctrica = bobina + mecánica + radiada, con error < 10⁻⁹), y fs y SPL del Peerless dentro de las tolerancias del datasheet.

## 3. Radiación (`physics/radiation.py`)

- **Pistón en pantalla, exacto**: Z_A = (ρ0c/S)[1 − J1(2ka)/ka + jH1(2ka)/ka] (ec. 13.117–13.118).
  - Límites: R ≈ (ka)²/2 y X ≈ 8ka/(3π) para ka ≪ 1; R → 1 y X → 0 para ka ≫ 1.
  - Prueba independiente de la función de Struve por su representación integral.
- **Extremo sin pestaña, baja frecuencia**: Z_A = (ρ0c/S)[(ka)²/4 + jδka], con δ = 0,6133.
  - Solo es válido para ka ≪ 1; avisa por encima de ka = 0,5.
  - La medición con tubo lo favorece frente al pistón en pantalla (`auditoria.md` §5, B3).
- **Fuente simple**: p = jωρ0 Q e^{−jkr}/(Ω r), con Ω = 4π en campo libre y 2π en semiespacio (`simple_source_pressure`). Es exacta para una fuente puntual a cualquier r. Para una boca o un pistón solo vale con ka ≪ 1.
  - Prueba: Ω = 2π coincide con la fórmula de pistón en pantalla del script del tubo de 2020.

## 3b. Caja cerrada (`physics/enclosure.py`)

Beranek & Mellow, cap. 7, §7.6. Detalle, validación y resultados en [`caja_cerrada.md`](caja_cerrada.md).

- **Impedancia de la caja**: expansión modal de la ec. 7.12–7.13 para una caja rectangular rígida con un pistón cuadrado equivalente (lado √S_D). Pared trasera rígida (ec. 7.15) o con capa absorbente, Zs = Rf·d/3 + P0/(jωd) (ec. 7.14). Entra en `LoudspeakerSystem` como `rear`.
- **Baja frecuencia**: C_AA = V_A/(γP0), C_AM = V_M/P0, R_AM = Rf·d/(3S_M), M_AB = Bρ0/(πa) con B de la ec. 7.19 (ec. 7.4–7.7). Se usa solo si λ > 8 × la mayor dimensión.
- **Alineación**: f_C, Q_EC, Q_MC y Q_TC (ec. 7.41–7.48); `equivalent_alignment` las obtiene de las impedancias completas.
- **Validez**: paredes rígidas, pistón rígido, sin fugas. La capa es muy porosa y ocupa ≤ 20 % del volumen.
- **Pruebas**: Tabla 7.2 completa, Fig. 7.12, Fig. 7.9 y ec. 7.7, 7.19, 7.28, 7.49–7.50 y 7.64.

## 4. Directividad (`physics/directivity.py`)

- **Patrón**: D(θ) = 2J1(ka sinθ)/(ka sinθ).
- **Factor de directividad**: Q = 4π|D(0)|² / ∫|D|² dΩ, con el peso sinθ sobre la esfera, o la semiesfera en pantalla.
- **Forma cerrada**: Q = (ka)²/[1 − J1(2ka)/ka].
- **Pruebas**:
  - la integración numérica coincide con la forma cerrada (< 10⁻⁶);
  - pistón pequeño: 3,01 dB;
  - monopolo: Q = 1; dipolo: Q = 3.

## 5. Tubo (`models/waveguide.py`)

- **Onda plana**: válida solo para ka < 1,8412, el primer cero de J1′ (4,58 kHz para a = 22 mm; 3,12 kHz para a = 32,5 mm).
- **Pérdidas (Zwikker–Kosten)**, según Beranek & Mellow §4.22–4.23:
  - Q(x) = 2J1(x)/(xJ0(x))
  - k_V = sqrt(−jωρ0/μ), k_T = sqrt(Pr)·k_V
  - ρ_eff = ρ0/(1 − Q(k_V a))
  - C_eff = [1 + (γ − 1)Q(k_T a)]/(γP0)
  - k = ω sqrt(ρ_eff C_eff), Z_c = sqrt(ρ_eff/C_eff)/S
- **Implementación**: usa funciones de Bessel escaladas, de modo que es estable para |k_V a| ~ 10³.
- **Pruebas**: límite de Poiseuille y masa 4/3 (< 0,1 %); atenuación de Kirchhoff en tubo ancho (< 3 %); convenio de signo Im(k) < 0.
- **Validación experimental**:
  - Tubo de 20,6–20,7 cm: la resonancia coincide dentro de +0,3 a +0,7 %. La amplitud y la carga en fs no concuerdan (bloqueo B1).
  - Tubo de 1,03 m (micrófono a 30 mm de la boca): 19 resonancias, predichas en promedio un 0,58 % por debajo (máximo 2,79 %). La forma del espectro tiene un error de 2,19 dB en la banda confiable de la fuente (550–2880 Hz). El nivel absoluto no se valida, porque los dos micrófonos no son coherentes entre sí (`auditoria.md` §4.5; B8).

## 5b. Fuente de Thévenin (`models/thevenin.py`)

- Una fuente (Ps, Zs) excita una red ABCD terminada en Z_L: Z_in = (T11 Z_L + T12)/(T21 Z_L + T22), p1 = Ps Z_in/(Z_in + Zs), p2 = p1 Z_L/(T11 Z_L + T12).
- Es el cálculo de `Lossles_And_Lossly_Transmission_Line.m`, que usa pinv(T); para una red recíproca (det T = 1) es lo mismo.
- **Pruebas**: el divisor de presión con red identidad, p1 = Ps con Zs = 0 y la conservación de Re{pU*} en un tubo sin pérdidas.

## 6. Campo lejano y potencia (`models/source.py`)

- **Campo lejano**: p(r, 0) = jωρ0 U e^{−jkr}/(2πr). Supone una boca en pantalla y r en campo lejano.
- **Potencia radiada**: W = Re{p U*}.
- **Excursión de pico**: √2|u|/ω, para comparar con Xmax.

## 7. Variabilidad (`simulation/montecarlo.py`, `simulation/source_bank.py`)

- **Modelo**: X = X_nom(1 + σ_rel ε), con ε ~ N(0, 1) independiente por parámetro y por unidad.
- **Muestreo**: generador con semilla y rechazo de muestras no positivas.
- **Supuestos**:
  - distribución normal;
  - parámetros independientes, aunque en la práctica Bl, Mms y Cms identificados por masa añadida pueden estar correlacionados;
  - σ no verificados (B2).
