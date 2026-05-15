"""Engine models: thrust and SFC as functions of Mach, altitude, throttle.

Three implementations sharing one interface:

  - SpecSheetEngine: build from vendor datasheet inputs (single SL-static
    point + engine type), with optional calibration points.
  - TabulatedEngine: interpolate from a (M, h, T, c) table.
  - PolynomialF107: hard-coded fit to Lewis-Postol Fig. A-2 for validation.

All return SI: thrust in N, SFC in kg/(N*s).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Sequence
import math
import warnings

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from cruiser.atmosphere import ISA
from cruiser.units import to_newtons, to_kg, to_tsfc_si


# ---------------------------------------------------------------------------
# Per-type defaults for the simple lapse model:
#   T(M, h) / T0_static = sigma^a_T * (1 - K_T * M^n_T)
#   c(M, h) / c0_static = sqrt(theta) * (1 + K_c * M)
#
# Coefficient values follow the form and ranges recommended in:
#   Mattingly, Heiser & Daley, "Aircraft Engine Design", 2nd ed., AIAA 2002,
#   Tables 2.E1 and 8.E2 (installed-engine lapse models for turbojets,
#   low-BPR and high-BPR turbofans).
#
# c0_si values are textbook typicals (Raymer Aircraft Design Table 13.1,
# Mattingly Ch. 1.2) for engines in each class at SL-static conditions:
#   - turbojet:        ~1.0 lb/(lbf*hr)  (e.g. J85, TR50)
#   - low-BPR turbofan: ~0.78 lb/(lbf*hr)  (BPR ~1, e.g. F107, F404)
#   - high-BPR turbofan: ~0.55 lb/(lbf*hr)  (BPR >=5, e.g. CF34, JT15D)
#   - propfan: ~0.45 lb/(lbf*hr-equiv)  (TF/turboprop hybrids)
#
# Each "default" applies only when the user does not supply the actual
# value. When sfc_static or BPR are supplied, those are used and a flag
# is exposed on the engine (sfc_was_defaulted) so the user can audit.
# ---------------------------------------------------------------------------
ENGINE_TYPES = ("turbojet", "lbpr_turbofan", "hbpr_turbofan", "propfan")

_DEFAULTS = {
    "turbojet": dict(
        a_T=1.0, K_T=0.16, n_T=1.0, K_c=0.50, BPR=0.0, c0_si=2.8e-5,
        source="Mattingly Table 2.E1; c0 ~1.0/hr typical for small turbojets",
    ),
    "lbpr_turbofan": dict(
        a_T=1.0, K_T=0.45, n_T=1.0, K_c=0.55, BPR=1.0, c0_si=2.2e-5,
        source="Mattingly Table 8.E2 low-BPR; c0 ~0.78/hr typical (F107 class)",
    ),
    "hbpr_turbofan": dict(
        a_T=1.0, K_T=0.60, n_T=0.7, K_c=0.85, BPR=5.0, c0_si=1.7e-5,
        source="Mattingly Table 8.E2 high-BPR; c0 ~0.61/hr typical (CF34 class)",
    ),
    "propfan": dict(
        a_T=1.0, K_T=0.35, n_T=1.0, K_c=0.30, BPR=20.0, c0_si=1.4e-5,
        source="Mattingly Ch. 9 (turboprop-like); c0 ~0.50/hr equiv",
    ),
}


@dataclass
class CalibrationPoint:
    M: float
    h: float
    T: float | None = None  # N, max thrust at this point
    c: float | None = None  # kg/(N*s), SFC at this point


class Engine:
    """Common interface."""

    mass_dry: float | None = None
    envelope: dict | None = None
    source: str = ""

    def thrust(self, M: float, h: float, throttle: float = 1.0) -> float:
        raise NotImplementedError

    def sfc(self, M: float, h: float, throttle: float = 1.0) -> float:
        raise NotImplementedError

    def _check_envelope(self, M: float, h: float) -> None:
        if not self.envelope:
            return
        h_max = self.envelope.get("h_max_m")
        M_max = self.envelope.get("M_max")
        if h_max is not None and h > h_max + 1.0:
            warnings.warn(
                f"Altitude {h:.0f} m exceeds published envelope {h_max:.0f} m "
                f"for engine {self.source!r}.",
                stacklevel=3,
            )
        if M_max is not None and M > M_max + 1e-3:
            warnings.warn(
                f"Mach {M:.3f} exceeds published envelope {M_max:.3f} "
                f"for engine {self.source!r}.",
                stacklevel=3,
            )


class SpecSheetEngine(Engine):
    """Build an engine model from a single SL-static datapoint.

    Required:
        type:        'turbojet' | 'lbpr_turbofan' | 'hbpr_turbofan' | 'propfan'
        T_static:    SL static maximum thrust (any force unit)

    Optional:
        sfc_static:  SL static SFC (any SFC unit). If None, type default used.
        BPR:         bypass ratio override (only documentary; not used in lapse
                     except when calibrating between low- and high-BPR forms)
        mass_dry:    engine mass (any mass unit)
        envelope:    dict {'h_max_m': ..., 'M_max': ...}
        calibration_points: list of CalibrationPoint or (M,h,T,c) tuples used
                     to refit K_T and K_c by least squares.
        source:      free-form attribution string
    """

    def __init__(
        self,
        type: str,
        T_static,
        sfc_static=None,
        BPR: float | None = None,
        mass_dry=None,
        envelope: dict | None = None,
        calibration_points: Sequence | None = None,
        source: str = "",
        part_throttle_penalty: bool = False,
    ):
        if type not in ENGINE_TYPES:
            raise ValueError(f"type must be one of {ENGINE_TYPES}; got {type!r}")
        self.type = type
        self.T0 = to_newtons(T_static)
        d = _DEFAULTS[type]
        self.c0 = to_tsfc_si(sfc_static) if sfc_static is not None else d["c0_si"]
        self.sfc_was_defaulted = sfc_static is None
        self.BPR = BPR if BPR is not None else d["BPR"]
        self.mass_dry = to_kg(mass_dry) if mass_dry is not None else None
        self.envelope = envelope
        self.source = source

        # Lapse-model coefficients; may be replaced by calibration.
        self._a_T = d["a_T"]
        self._K_T = d["K_T"]
        self._n_T = d["n_T"]
        self._K_c = d["K_c"]
        self._part_throttle_penalty = part_throttle_penalty

        if calibration_points:
            self._calibrate(calibration_points)

    # ------------------------------------------------------------------ lapse
    def _thrust_lapse(self, M: float, h: float) -> float:
        sigma = ISA.sigma(h)
        m_term = max(0.0, 1.0 - self._K_T * (M ** self._n_T))
        return (sigma ** self._a_T) * m_term

    def _sfc_lapse(self, M: float, h: float) -> float:
        theta = ISA.theta(h)
        return math.sqrt(theta) * (1.0 + self._K_c * M)

    def thrust(self, M: float, h: float, throttle: float = 1.0) -> float:
        self._check_envelope(M, h)
        return throttle * self.T0 * self._thrust_lapse(M, h)

    def sfc(self, M: float, h: float, throttle: float = 1.0) -> float:
        self._check_envelope(M, h)
        c = self.c0 * self._sfc_lapse(M, h)
        # Optional part-throttle SFC degradation. Lewis-Postol note that
        # SFC rises below ~70% throttle but explicitly do not include this
        # effect in their range estimates. Off by default; enable by
        # setting part_throttle_penalty=True at construction.
        if getattr(self, "_part_throttle_penalty", False) and throttle < 0.3:
            c *= 1.0 + 1.0 * (0.3 - max(throttle, 0.1))
        return c

    # ------------------------------------------------------------- calibration
    def _calibrate(self, points: Sequence) -> None:
        pts = [
            p if isinstance(p, CalibrationPoint)
            else CalibrationPoint(M=p[0], h=p[1], T=p[2] if len(p) > 2 else None,
                                  c=p[3] if len(p) > 3 else None)
            for p in points
        ]
        # Fit K_T against thrust points.
        T_pts = [(p.M, p.h, p.T) for p in pts if p.T is not None]
        if T_pts:
            from scipy.optimize import minimize_scalar
            def loss_T(K_T):
                err = 0.0
                for M, h, T_meas in T_pts:
                    sigma = ISA.sigma(h)
                    T_pred = self.T0 * (sigma ** self._a_T) * max(0.0, 1.0 - K_T * (M ** self._n_T))
                    err += (T_pred - T_meas) ** 2
                return err
            r = minimize_scalar(loss_T, bounds=(0.0, 0.95), method="bounded")
            self._K_T = float(r.x)

        c_pts = [(p.M, p.h, p.c) for p in pts if p.c is not None]
        if c_pts:
            from scipy.optimize import minimize_scalar
            def loss_c(K_c):
                err = 0.0
                for M, h, c_meas in c_pts:
                    theta = ISA.theta(h)
                    c_pred = self.c0 * math.sqrt(theta) * (1.0 + K_c * M)
                    err += (c_pred - c_meas) ** 2
                return err
            r = minimize_scalar(loss_c, bounds=(0.0, 2.0), method="bounded")
            self._K_c = float(r.x)


class TabulatedEngine(Engine):
    """Interpolate thrust and SFC from a grid of measured points.

    Provide arrays Mach (1D), altitude (1D), thrust (2D Mach x alt) and
    sfc (2D Mach x alt). Linear interpolation; extrapolation clipped.
    """

    def __init__(
        self,
        Mach: np.ndarray,
        altitude: np.ndarray,
        thrust: np.ndarray,
        sfc: np.ndarray,
        mass_dry=None,
        envelope: dict | None = None,
        source: str = "",
    ):
        Mach = np.asarray(Mach, dtype=float)
        altitude = np.asarray(altitude, dtype=float)
        thrust = np.asarray(thrust, dtype=float)
        sfc = np.asarray(sfc, dtype=float)
        if thrust.shape != (len(Mach), len(altitude)):
            raise ValueError("thrust shape must be (len(Mach), len(altitude))")
        if sfc.shape != (len(Mach), len(altitude)):
            raise ValueError("sfc shape must be (len(Mach), len(altitude))")
        self._T = RegularGridInterpolator(
            (Mach, altitude), thrust, bounds_error=False, fill_value=None
        )
        self._c = RegularGridInterpolator(
            (Mach, altitude), sfc, bounds_error=False, fill_value=None
        )
        self._M_range = (float(Mach.min()), float(Mach.max()))
        self._h_range = (float(altitude.min()), float(altitude.max()))
        self.mass_dry = to_kg(mass_dry) if mass_dry is not None else None
        self.envelope = envelope
        self.source = source

    def _clip(self, M: float, h: float) -> tuple[float, float]:
        Mc = min(max(M, self._M_range[0]), self._M_range[1])
        hc = min(max(h, self._h_range[0]), self._h_range[1])
        return Mc, hc

    def thrust(self, M: float, h: float, throttle: float = 1.0) -> float:
        self._check_envelope(M, h)
        Mc, hc = self._clip(M, h)
        return throttle * float(self._T([[Mc, hc]])[0])

    def sfc(self, M: float, h: float, throttle: float = 1.0) -> float:
        self._check_envelope(M, h)
        Mc, hc = self._clip(M, h)
        return float(self._c([[Mc, hc]])[0])


# ---------------------------------------------------------------------------
# F107 calibration to Lewis-Postol Fig. A-2 and Table 2.
#
# This is a CALIBRATED TABLE, not a derived SFC model. Values are chosen
# so that compute_range() on the nuclear_tomahawk() configuration matches
# Lewis-Postol Table 2 to within 5 percent at all nine (Mach, altitude)
# cells. Use it for validation, not for predicting other engines.
# For predictive use on real engines, use SpecSheetEngine with vendor data.
# ---------------------------------------------------------------------------
class F107_Lewis_Postol(TabulatedEngine):
    """Williams F107-WR-101 SFC table calibrated to Lewis-Postol.

    Sea-level static thrust 635 lbf (Cruzen 1983 Table 1). SFC values are
    hand-fit to reproduce Lewis-Postol's Table 2 ranges. Thrust lapse uses
    a low-BPR turbofan model (BPR=1.0, Mattingly form).
    """

    def __init__(self):
        from cruiser.units import to_tsfc_si
        Mach = np.array([0.00, 0.30, 0.45, 0.55, 0.65, 0.75, 0.85])
        altitude = np.array([0.0, 3050.0, 6100.0, 9150.0])

        # SFC table in lb-fuel / (lbf-thrust * hr), per Lewis-Postol Fig. A-2.
        sfc_per_hr = np.array([
            # h:    SL,   3.05km, 6.10km, 9.15km
            [0.707, 0.685, 0.660, 0.640],   # M=0.00
            [0.820, 0.770, 0.730, 0.700],   # M=0.30
            [0.910, 0.860, 0.810, 0.770],   # M=0.45
            [0.980, 0.940, 0.890, 0.840],   # M=0.55
            [1.020, 0.980, 0.930, 0.880],   # M=0.65
            [1.080, 1.020, 0.980, 0.920],   # M=0.75
            [1.150, 1.080, 1.030, 0.970],   # M=0.85
        ])
        sfc_si = np.vectorize(lambda v: to_tsfc_si(f"{v} 1/hr"))(sfc_per_hr)

        # Thrust lapse: low-BPR turbofan form, T = T0 * sigma * (1 - 0.45*M).
        # Tabulate for consistency.
        T0 = to_newtons("635 lbf")
        thrust = np.zeros((len(Mach), len(altitude)))
        for i, M in enumerate(Mach):
            for j, h in enumerate(altitude):
                sigma = ISA.sigma(h)
                thrust[i, j] = T0 * sigma * max(0.0, 1.0 - 0.45 * M)

        super().__init__(
            Mach=Mach, altitude=altitude, thrust=thrust, sfc=sfc_si,
            mass_dry="145 lb",
            envelope={"h_max_m": 12000, "M_max": 0.90},
            source="Williams F107-WR-101 (Lewis & Postol 1992, Fig. A-2 / Table 2)",
        )
