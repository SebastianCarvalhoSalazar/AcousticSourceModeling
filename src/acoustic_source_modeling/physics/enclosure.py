"""Caja cerrada detrás del diafragma (Beranek & Mellow 2012, cap. 7, §7.6).

Convención e^{jωt}. Impedancia acústica Z_A = p/U [Pa s/m³] vista por la cara trasera del diafragma.

Modelos:

* :class:`ClosedBox`: caja rectangular rígida de lados interiores ``lx`` × ``ly`` y profundidad de aire ``lz``,
  con un pistón cuadrado equivalente de lado √S_D (convención del libro, a1 = b1 = √S_D) centrado en x y a una
  altura ``y1`` en la pared frontal. Expansión en modos propios, ec. 7.12–7.13, válida a todas las frecuencias
  mientras el diafragma sea un pistón rígido. La pared trasera es rígida (Zs → ∞, ec. 7.15) o lleva una capa
  de material absorbente de espesor ``d`` y resistencia al flujo ``Rf·d`` (ec. 7.14):
  Zs = Rf·d/3 + P0/(jωd), con compresiones isotermas en la capa.
* :meth:`ClosedBox.lumped`: elementos concentrados de baja frecuencia (ec. 7.4–7.7, Fig. 7.9), válidos
  cuando la longitud de onda supera 8 veces la menor dimensión de la caja:
  C_AA = V_A/(γP0), C_AM = V_M/P0, R_AM = Rf·d/(3 S_M), M_AB = Bρ0/(πa), con B de la ec. 7.19.

Funciones de respuesta del sistema en caja (filtro pasa altos de 2.º orden, ec. 7.50, 7.54 y 7.63) y
alineación (ec. 7.24, 7.41–7.48): :func:`closed_box_alignment`.

Supuestos del libro que se heredan: paredes rígidas, pistón rígido de velocidad uniforme, pistón cuadrado
equivalente, capa absorbente muy porosa (es sobre todo aire) y que ocupa a lo sumo el 20 % del volumen.
El volumen del altavoz dentro de la caja no se resta aquí: ``lz`` es la profundidad de aire efectiva.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .air import AirProperties


def end_correction_factor(sd_over_l2: float, n_terms: int = 400) -> float:
    """Factor B de la masa trasera M_AB = Bρ0/(πa) para el pistón centrado en la cara L × L de una caja
    L × L × L/2 (ec. 7.19). Límites: B = √π/6 si S_D = L²; B → 8/(3π) si S_D/L² → 0."""
    s = float(sd_over_l2)
    if not 0 < s <= 1:
        raise ValueError("S_D/L² debe estar en (0, 1]")
    r = np.sqrt(s)  # √S_D / L
    m = np.arange(1, n_terms + 1, dtype=float)
    term1 = np.sqrt(np.pi) * r / 6
    term2 = 2 / (np.pi**2.5 * r) * np.sum(np.sin(m * np.pi * r) ** 2 / m**3)
    mm, nn = np.meshgrid(m, m, indexing="ij")
    term3 = 2 / np.pi**4.5 / r**3 * np.sum(np.sin(mm * np.pi * r) ** 2 * np.sin(nn * np.pi * r) ** 2
                                           / (mm**2 * nn**2 * np.sqrt(mm**2 + nn**2)))
    return float(term1 + term2 + term3)


@dataclass(frozen=True)
class Lining:
    """Capa absorbente en la pared trasera (ec. 7.14): espesor ``thickness`` [m] y resistencia específica al
    flujo de la capa completa ``rf_d`` = Rf·d [Pa s/m = rayl]."""

    thickness: float
    rf_d: float

    def __post_init__(self) -> None:
        if not (self.thickness > 0 and self.rf_d >= 0):
            raise ValueError("espesor positivo y Rf·d no negativa")

    def specific_impedance(self, omega: NDArray[np.float64], air: AirProperties) -> NDArray[np.complex128]:
        return self.rf_d / 3 + air.p0 / (1j * np.asarray(omega) * self.thickness)


@dataclass(frozen=True)
class LumpedBox:
    """Elementos de la Fig. 7.9 en unidades acústicas."""

    c_aa: float  # m⁵/N
    c_am: float  # m⁵/N
    r_am: float  # N s/m⁵
    m_ab: float  # kg/m⁴

    @property
    def c_ab(self) -> float:
        """Compliancia neta, ec. 7.20."""
        return self.c_aa + self.c_am

    def impedance(self, omega: ArrayLike) -> NDArray[np.complex128]:
        """Z_AB de la Fig. 7.9: jωM_AB + [jωC_AA + (R_AM + 1/(jωC_AM))⁻¹]⁻¹."""
        jw = 1j * np.asarray(omega, dtype=float)
        y = jw * self.c_aa
        if self.c_am > 0:
            y = y + 1 / (self.r_am + 1 / (jw * self.c_am))
        return jw * self.m_ab + 1 / y


@dataclass(frozen=True)
class ClosedBox:
    """Caja rectangular cerrada en la cara trasera; ``acoustic_impedance`` cumple el protocolo de
    :class:`~acoustic_source_modeling.physics.radiation.RadiationModel`, así que se usa como ``rear`` de
    :class:`~acoustic_source_modeling.models.source.LoudspeakerSystem`."""

    lx: float
    ly: float
    lz: float
    lining: Lining | None = None
    y1: float | None = None  # altura del centro del pistón; None = centrado (ly/2)
    n_modes: int = 60

    def __post_init__(self) -> None:
        if not (self.lx > 0 and self.ly > 0 and self.lz > 0):
            raise ValueError("dimensiones positivas")

    @property
    def air_volume(self) -> float:
        """V_A: volumen de aire libre (sin la capa) [m³]."""
        return self.lx * self.ly * self.lz

    @property
    def lining_volume(self) -> float:
        """V_M [m³]."""
        return 0.0 if self.lining is None else self.lx * self.ly * self.lining.thickness

    def apparent_volume(self, air: AirProperties) -> float:
        """V_AB = V_A + γV_M (ec. 7.21)."""
        return self.air_volume + air.gamma * self.lining_volume

    def smallest_dimension(self) -> float:
        return min(self.lx, self.ly, self.lz + (0.0 if self.lining is None else self.lining.thickness))

    def largest_dimension(self) -> float:
        return max(self.lx, self.ly, self.lz + (0.0 if self.lining is None else self.lining.thickness))

    def lumped_max_frequency(self, air: AirProperties) -> float:
        """Límite que se usa aquí para el modelo concentrado: λ > 8 × la mayor dimensión.

        El libro da λ > 8 × la menor dimensión (§7.6, Fig. 7.9), para cajas de proporciones normales. Es más
        estricto exigirlo a la mayor: el término (0,0) de la ec. 7.12, −j·cot(k·lz)/(lx·ly) ≈ −j[1/(k·lz) −
        k·lz/3]/(lx·ly), muestra que la compliancia concentrada solo vale si k·lz ≪ 1, aunque lx y ly sean
        pequeños (caja larga y estrecha)."""
        return air.c / (8 * self.largest_dimension())

    def _piston_side(self, radius: float) -> float:
        side = np.sqrt(np.pi) * radius
        if side > min(self.lx, self.ly) + 1e-12:
            raise ValueError("el pistón equivalente no cabe en la pared frontal")
        return float(side)

    def lumped(self, air: AirProperties, radius: float) -> LumpedBox:
        """Elementos concentrados (ec. 7.4–7.7). B de la ec. 7.19 con S_D/L², L = √(lx·ly). La ec. 7.19 está
        deducida para el pistón centrado en una caja L × L × L/2: con otra profundidad, M_AB es aproximada
        (el término (0,0) de la ec. 7.12 añade ρ0·lz/(3·lx·ly)); para eso está :func:`equivalent_alignment`."""
        sd = np.pi * radius**2
        b = end_correction_factor(sd / (self.lx * self.ly))
        c_am, r_am = 0.0, 0.0
        if self.lining is not None:
            c_am = self.lining_volume / air.p0
            r_am = self.lining.rf_d / (3 * self.lx * self.ly)
        return LumpedBox(c_aa=self.air_volume / (air.gamma * air.p0), c_am=c_am, r_am=r_am,
                         m_ab=b * air.rho / (np.pi * radius))

    def acoustic_impedance(self, omega, air, radius):
        """Z_AB por la ec. 7.12 (con capa) o 7.12 + 7.15 (pared rígida)."""
        w = np.atleast_1d(np.asarray(omega, dtype=float))
        a1 = b1 = self._piston_side(radius)
        lx, ly, lz = self.lx, self.ly, self.lz
        y1 = ly / 2 if self.y1 is None else self.y1
        k = (w / air.c)[:, None, None]
        n = np.arange(self.n_modes + 1, dtype=float)
        mm, nn = np.meshgrid(n, n, indexing="ij")
        kmn = np.sqrt((k**2 - (2 * mm * np.pi / lx) ** 2 - (nn * np.pi / ly) ** 2).astype(complex))
        kmn = np.where(np.abs(kmn) < 1e-9 * k, 1e-9 * k, kmn)  # corte exacto de un modo: límite finito
        if self.lining is None:
            t = -1j / np.tan(kmn * lz)  # ec. 7.15
        else:
            zs = self.lining.specific_impedance(w, air)[:, None, None] / air.z0
            g = kmn * zs / k
            tn = np.tan(kmn * lz)
            t = (g + 1j * tn) / (1 + 1j * g * tn)
        safe_m, safe_n = np.maximum(mm, 1), np.maximum(nn, 1)
        sx = np.sin(mm * np.pi * a1 / lx) ** 2 / safe_m**2
        sy = np.cos(nn * np.pi * y1 / ly) ** 2 * np.sin(nn * np.pi * b1 / (2 * ly)) ** 2 / safe_n**2
        # pesos de la ec. 7.12: (0,0) 1/(lx ly); (m,0) 2lx/(π² a1² ly); (0,n) 8ly/(π² b1² lx); (m,n) 16lx ly/(π⁴ a1² b1²)
        weight = np.select([(mm == 0) & (nn == 0), nn == 0, mm == 0],
                           [np.full_like(sx, 1 / (lx * ly)), 2 * lx / (np.pi**2 * a1**2 * ly) * sx,
                            8 * ly / (np.pi**2 * b1**2 * lx) * sy],
                           16 * lx * ly / (np.pi**4 * a1**2 * b1**2) * sx * sy)
        ratio = np.where((mm == 0) & (nn == 0), 1.0, k / kmn)
        z = air.z0 * np.sum(weight * ratio * t, axis=(1, 2))
        return z.reshape(np.shape(omega)) if np.ndim(omega) else z[0]


# --- Respuesta y alineación del sistema en caja (ec. 7.24, 7.41–7.50, 7.54, 7.63) -----------------------------


def velocity_response(f: ArrayLike, fc: float, qtc: float) -> NDArray[np.complex128]:
    """B_C(f) de la ec. 7.50 (velocidad volumétrica normalizada)."""
    x = np.asarray(f, dtype=float) / fc
    return 1j * x / (1 - x**2 + 1j * x / qtc)


def acceleration_response(f: ArrayLike, fc: float, qtc: float) -> NDArray[np.complex128]:
    """a_C(f) de la ec. 7.54 (presión en campo lejano, ka < 1): pasa altos de 2.º orden."""
    x = np.asarray(f, dtype=float) / fc
    return -x**2 / (1 - x**2 + 1j * x / qtc)


def displacement_response(f: ArrayLike, fc: float, qtc: float) -> NDArray[np.complex128]:
    """g_C(f) de la ec. 7.63 (desplazamiento normalizado)."""
    x = np.asarray(f, dtype=float) / fc
    return 1 / (1 - x**2 + 1j * x / qtc)


def f3db_ratio(qtc: float) -> float:
    """f_3dB/f_C de |a_C| (ec. 7.54), con la convención de la Tabla 7.2: media potencia (1/√2) respecto al
    máximo de la respuesta, que es la banda de paso si Q_TC ≤ 1/√2 y el pico de rizado si Q_TC > 1/√2
    (pico = Q²/√(Q² − 1/4)). Así se reproducen las once filas de la tabla."""
    from scipy.optimize import brentq

    if qtc > 1 / np.sqrt(2):
        peak, upper = qtc**2 / np.sqrt(qtc**2 - 0.25), 1 / np.sqrt(1 - 1 / (2 * qtc**2))  # pico y su f/f_C
    else:
        peak, upper = 1.0, 20.0
    return float(brentq(lambda x: abs(acceleration_response(x, 1.0, qtc)) - peak / np.sqrt(2), 0.05, upper))


def ripple_db(qtc: float) -> float:
    """Rizado (pico sobre la banda de paso) de |a_C| en dB; 0 si Q_TC ≤ 1/√2."""
    return float(20 * np.log10(qtc**2 / np.sqrt(qtc**2 - 0.25))) if qtc > 1 / np.sqrt(2) else 0.0


@dataclass(frozen=True)
class Alignment:
    fc: float  # Hz, ec. 7.24 / 7.45
    qec: float  # ec. 7.46
    qmc: float  # ec. 7.47
    qtc: float  # ec. 7.48
    m_a: float  # kg/m⁴, ec. 7.43
    c_a: float  # m⁵/N, ec. 7.44
    r_a: float  # N s/m⁵ en f_C, ec. 7.41


def closed_box_alignment(re: float, bl: float, mmd: float, cms: float, rms: float, sd: float,
                         box: LumpedBox, air: AirProperties, rg: float = 0.0,
                         front: str = "baffle") -> Alignment:
    """f_C y Q del sistema en caja con los elementos concentrados de la Fig. 7.6 (ec. 7.41–7.48).

    ``mmd``: masa del diafragma y la bobina sin aire [kg]. ``front``: carga delantera de baja frecuencia,
    ``"baffle"`` (pistón en pantalla infinita, ec. 7.29–7.30) o ``"free"`` (pistón de un lado en espacio
    libre, caja pequeña o mediana, ec. 7.31–7.32). R_AR se evalúa en f_C (el libro advierte que crece con f²).
    """
    a = np.sqrt(sd / np.pi)
    if front == "baffle":
        m_a1, r_coef = 0.270 * air.rho / a, 0.159 * air.rho / air.c  # ec. 7.30b, 7.29 (R = coef·ω²)
    elif front == "free":
        m_a1, r_coef = 0.2026 * air.rho / a, air.rho / (4 * np.pi * air.c)  # ec. 7.32b, 7.31 (πf²ρ0/c)
    else:
        raise ValueError("front debe ser 'baffle' o 'free'")
    m_ad, c_as, r_as = mmd / sd**2, cms * sd**2, rms / sd**2
    m_a = m_ad + m_a1 + box.m_ab
    c_a = c_as * box.c_ab / (c_as + box.c_ab)
    wc = 1 / np.sqrt(m_a * c_a)
    r_ab = float(np.real(box.impedance(wc)))  # R_AB de la ec. 7.7 en ω_C
    r_a = r_as + r_ab + r_coef * wc**2
    qec = (rg + re) * sd**2 / bl**2 * np.sqrt(m_a / c_a)
    qmc = np.sqrt(m_a / c_a) / r_a
    return Alignment(fc=float(wc / (2 * np.pi)), qec=float(qec), qmc=float(qmc), qtc=float(qec * qmc / (qec + qmc)),
                     m_a=float(m_a), c_a=float(c_a), r_a=float(r_a))


def equivalent_alignment(re: float, bl: float, mmd: float, cms: float, rms: float, sd: float,
                         rear, front, air: AirProperties, f_range: tuple[float, float] = (10.0, 2000.0),
                         rg: float = 0.0) -> Alignment:
    """f_C y Q del sistema con las impedancias completas de las dos caras (p. ej. la ec. 7.12 detrás y la
    radiación exacta del pistón delante), sin elementos concentrados.

    Z_M(ω) = R_MS + jωM_MD + 1/(jωC_MS) + S_D²·[Z_front(ω) + Z_rear(ω)]. f_C es el primer cero de Im Z_M en
    ``f_range``. Alrededor de f_C se iguala a un circuito serie equivalente: M = ½·dX/dω, C = 1/(ω_C²M),
    R = Re Z_M(ω_C), y entonces Q_MC = ω_C·M/R y Q_EC = ω_C·M·(R_g + R_E)/(Bl)², que son las ec. 7.45–7.47 en
    el dominio mecánico. Con la caja pequeña frente a λ coincide con :func:`closed_box_alignment`.
    """
    from scipy.optimize import brentq

    a = np.sqrt(sd / np.pi)

    def zm(w):
        w = np.atleast_1d(np.asarray(w, dtype=float))
        z = rms + 1j * w * mmd + 1 / (1j * w * cms)
        return z + sd**2 * (front.acoustic_impedance(w, air, a) + rear.acoustic_impedance(w, air, a))

    w = 2 * np.pi * np.geomspace(*f_range, 4000)
    x = zm(w).imag
    idx = np.flatnonzero((x[:-1] < 0) & (x[1:] >= 0))
    if idx.size == 0:
        raise ValueError("sin resonancia en el rango pedido")
    i = int(idx[0])
    wc = brentq(lambda t: float(zm(t).imag[0]), w[i], w[i + 1], xtol=1e-10)
    h = 1e-5 * wc
    m = float((zm(wc + h).imag[0] - zm(wc - h).imag[0]) / (2 * h)) / 2
    r = float(zm(wc).real[0])
    qmc, qec = wc * m / r, wc * m * (rg + re) / bl**2
    return Alignment(fc=float(wc / (2 * np.pi)), qec=float(qec), qmc=float(qmc), qtc=float(qec * qmc / (qec + qmc)),
                     m_a=m / sd**2, c_a=float(sd**2 / (wc**2 * m)), r_a=r / sd**2)
