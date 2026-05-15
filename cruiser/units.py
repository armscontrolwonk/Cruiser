"""Unit parsing for vendor datasheet inputs.

Accepts numeric or string values. Strings are parsed as "<number> <unit>".
Everything normalises to SI: thrust in N, mass in kg, SFC in 1/s (TSFC),
length in m, area in m^2, density in kg/m^3.
"""
from __future__ import annotations

import re
from typing import Union

Numeric = Union[float, int, str]

_G = 9.80665  # m/s^2
_LBF = 4.4482216152605  # N per lbf
_LB = 0.45359237  # kg per lb
_KGF = _G  # N per kgf
_DAN = 10.0  # N per daN
_FT = 0.3048  # m per ft
_IN = 0.0254  # m per inch
_HOUR_S = 3600.0  # s per hr

_FORCE = {
    "N": 1.0,
    "kN": 1e3,
    "daN": _DAN,
    "lbf": _LBF,
    "lb": _LBF,  # ambiguous; in force context treat as lbf
    "kgf": _KGF,
}

_MASS = {
    "kg": 1.0,
    "g": 1e-3,
    "lb": _LB,
    "lbm": _LB,
    "slug": 14.5939,
}

_LENGTH = {
    "m": 1.0,
    "km": 1e3,
    "cm": 1e-2,
    "mm": 1e-3,
    "ft": _FT,
    "in": _IN,
    "nmi": 1852.0,
}


def _parse(value: Numeric) -> tuple[float, str | None]:
    if isinstance(value, (int, float)):
        return float(value), None
    s = value.strip()
    m = re.match(r"^([-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\s*(.*)$", s)
    if not m:
        raise ValueError(f"Cannot parse value: {value!r}")
    return float(m.group(1)), m.group(2).strip() or None


def to_newtons(value: Numeric) -> float:
    """Force to N. Bare number is assumed N."""
    v, u = _parse(value)
    if u is None:
        return v
    if u not in _FORCE:
        raise ValueError(f"Unknown force unit {u!r}; expected one of {list(_FORCE)}")
    return v * _FORCE[u]


def to_kg(value: Numeric) -> float:
    """Mass to kg. Bare number is assumed kg."""
    v, u = _parse(value)
    if u is None:
        return v
    if u not in _MASS:
        raise ValueError(f"Unknown mass unit {u!r}; expected one of {list(_MASS)}")
    return v * _MASS[u]


def to_meters(value: Numeric) -> float:
    """Length to m. Bare number is assumed m."""
    v, u = _parse(value)
    if u is None:
        return v
    if u not in _LENGTH:
        raise ValueError(f"Unknown length unit {u!r}; expected one of {list(_LENGTH)}")
    return v * _LENGTH[u]


def to_tsfc_si(value: Numeric) -> float:
    """Thrust-specific fuel consumption to kg/(N*s) (mass-flow per thrust).

    Note on the "1/hr" convention used by Lewis-Postol and most engine
    datasheets: a value quoted as "0.686 1/hr" actually means
    0.686 lb-fuel / (lbf-thrust * hr). The lb / lbf ratio cancels
    *numerically* (because 1 lb of mass weighs 1 lbf at standard gravity),
    but to convert to SI kg/(N*s) we must divide by both 3600 (s/hr) AND
    g_0 (because 1 lb mass / 1 lbf force = 1/g_0 kg/N).

    Accepts:
      - "0.686 1/hr"             (== lb/(lbf*hr); the conventional form)
      - "0.686 lb/(lbf*hr)"      (explicit)
      - "2.64 lb/(daN*hr)"
      - "17.4 g/(kN*s)"
      - "1.95e-5 kg/(N*s)"       (already SI)
    Bare number is assumed kg/(N*s) (SI).
    """
    v, u = _parse(value)
    if u is None:
        return v
    u_norm = u.replace(" ", "").lower()
    if u_norm in ("1/hr", "/hr", "hr^-1", "hr-1"):
        # Treat as lb/(lbf*hr); see docstring.
        return v / (_HOUR_S * _G)
    if u_norm in ("lb/(dan*hr)", "lb/dan/hr"):
        # lb_m / (daN_force * hr) -> kg/(N*s)
        return v * _LB / (_DAN * _HOUR_S)
    if u_norm in ("lb/(lbf*hr)", "lb/lbf/hr"):
        return v * _LB / (_LBF * _HOUR_S)
    if u_norm in ("g/(kn*s)", "g/kn/s"):
        return v * 1e-3 / 1e3
    if u_norm in ("kg/(n*s)", "kg/n/s"):
        return v
    if u_norm in ("kg/(kn*s)", "kg/kn/s"):
        return v / 1e3
    raise ValueError(
        f"Unknown TSFC unit {u!r}. Accepts: '1/hr', 'lb/(daN*hr)', "
        f"'lb/(lbf*hr)', 'g/(kN*s)', 'kg/(N*s)'."
    )


def tsfc_per_hour(c_si: float) -> float:
    """Convert SI TSFC [kg/(N*s)] to lb-fuel/(lbf-thrust*hr) = '1/hr' form."""
    return c_si * _HOUR_S * _G
