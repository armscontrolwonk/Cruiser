"""International Standard Atmosphere (ISA) up to 25 km.

Two layers are enough for subsonic cruise missiles:
  - Troposphere   (0 -> 11 km):  T linear, dT/dh = -6.5 K/km
  - Lower strato. (11 -> 25 km): T constant 216.65 K
"""
from __future__ import annotations

from dataclasses import dataclass
import math

_G = 9.80665
_R = 287.05287
_GAMMA = 1.4

_T0 = 288.15
_P0 = 101325.0
_RHO0 = _P0 / (_R * _T0)
_LAPSE = -0.0065
_H_TROPO = 11000.0
_T_STRAT = _T0 + _LAPSE * _H_TROPO  # 216.65 K
_P_TROPO = _P0 * (_T_STRAT / _T0) ** (-_G / (_LAPSE * _R))


@dataclass(frozen=True)
class AtmoState:
    h: float       # altitude [m]
    T: float       # temperature [K]
    p: float       # pressure [Pa]
    rho: float     # density [kg/m^3]
    a: float       # speed of sound [m/s]
    mu: float      # dynamic viscosity [Pa*s]


class ISA:
    @staticmethod
    def at(h: float) -> AtmoState:
        if h < 0 or h > 25000:
            raise ValueError(f"ISA model valid 0..25000 m; got {h}")
        if h <= _H_TROPO:
            T = _T0 + _LAPSE * h
            p = _P0 * (T / _T0) ** (-_G / (_LAPSE * _R))
        else:
            T = _T_STRAT
            p = _P_TROPO * math.exp(-_G * (h - _H_TROPO) / (_R * T))
        rho = p / (_R * T)
        a = math.sqrt(_GAMMA * _R * T)
        # Sutherland's law for air
        mu = 1.458e-6 * T ** 1.5 / (T + 110.4)
        return AtmoState(h=h, T=T, p=p, rho=rho, a=a, mu=mu)

    @staticmethod
    def delta(h: float) -> float:
        """Pressure ratio p/p_0."""
        return ISA.at(h).p / _P0

    @staticmethod
    def theta(h: float) -> float:
        """Temperature ratio T/T_0."""
        return ISA.at(h).T / _T0

    @staticmethod
    def sigma(h: float) -> float:
        """Density ratio rho/rho_0."""
        return ISA.at(h).rho / _RHO0

    @staticmethod
    def altitude_from_density(rho: float) -> float:
        """Invert: altitude that gives a given density. For climb-cruise.

        Uses bisection over the valid range; density is strictly decreasing.
        """
        lo, hi = 0.0, 25000.0
        if rho > ISA.at(0).rho:
            return 0.0
        if rho < ISA.at(hi).rho:
            return hi
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if ISA.at(mid).rho > rho:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)
