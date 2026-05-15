"""Single-point cruise solver.

Three modes, all returning a CruiseState (V, CL, CD, L/D, thrust required,
throttle, SFC, altitude):

  1. best_cl: Lewis-Postol Eq. A-5. Pick CL = CL_best, compute V from L=W.
     Required thrust comes from balance; throttle = T_required / T_available.

  2. fixed_V: speed and altitude given. Lewis-Postol's Table 2 method.

  3. engine_equilibrium: pick throttle setting; numerically solve
     T_engine(V, h, tau) = D(V, h, W) for V. This is the new mode.

  4. climb_cruise (handled here as a degenerate of best_cl with altitude
     varying to hold CL_best at a target speed; see range_solver).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

from scipy.optimize import brentq

from cruiser.atmosphere import ISA
from cruiser.aero import DragPolar, build_drag_polar
from cruiser.engine import Engine
from cruiser.geometry import Geometry


_G = 9.80665


@dataclass
class CruiseState:
    h: float          # altitude [m]
    V: float          # m/s
    M: float          # Mach
    CL: float
    CD: float
    LD: float
    drag: float       # N
    thrust_required: float       # N
    thrust_available: float      # N at full power, this M/h
    throttle: float
    sfc: float        # kg/(N*s)
    rho: float
    weight: float     # N
    polar: DragPolar

    def __repr__(self) -> str:
        from cruiser.units import tsfc_per_hour
        return (
            f"CruiseState(h={self.h:.0f}m, M={self.M:.3f}, V={self.V:.1f}m/s, "
            f"CL={self.CL:.3f}, L/D={self.LD:.2f}, throttle={self.throttle:.2f}, "
            f"SFC={tsfc_per_hour(self.sfc):.3f}/hr)"
        )


def _state(geom: Geometry, engine: Engine, mass_kg: float, h: float, V: float,
           throttle: float | None, polar: DragPolar) -> CruiseState:
    atmo = ISA.at(h)
    M = V / atmo.a
    W = mass_kg * _G
    q = 0.5 * atmo.rho * V * V
    CL = W / (q * geom.S_ref)
    CD = polar.CD(CL)
    drag = q * geom.S_ref * CD
    T_avail = engine.thrust(M, h, throttle=1.0)
    if throttle is None:
        # Implied throttle from required thrust.
        if T_avail <= 0:
            throttle_eff = float("inf")
        else:
            throttle_eff = drag / T_avail
    else:
        throttle_eff = throttle
    T_req = drag
    c = engine.sfc(M, h, throttle=min(max(throttle_eff, 0.2), 1.0))
    return CruiseState(
        h=h, V=V, M=M, CL=CL, CD=CD, LD=CL / CD,
        drag=drag, thrust_required=T_req, thrust_available=T_avail,
        throttle=throttle_eff, sfc=c, rho=atmo.rho, weight=W, polar=polar,
    )


def solve_cruise(
    geom: Geometry,
    engine: Engine,
    mass_kg: float,
    h: float,
    *,
    mode: Literal["best_cl", "fixed_V", "engine_equilibrium"] = "best_cl",
    V: float | None = None,
    throttle: float = 1.0,
    M_max: float = 0.92,
    M_min: float = 0.30,
) -> CruiseState:
    """Solve the cruise condition.

    mode='best_cl': pick V so CL = CL_best; throttle backs out from drag.
    mode='fixed_V': use given V; throttle backs out from drag.
    mode='engine_equilibrium': numerical root of T(V)=D(V) at given throttle.
    """
    atmo = ISA.at(h)
    W = mass_kg * _G

    if mode == "best_cl":
        # Need a polar to find CL_best, but the polar weakly depends on M.
        # Iterate: start at M=0.6, recompute polar at the V we find.
        M_iter = 0.6
        for _ in range(8):
            polar = build_drag_polar(geom, M_iter, h)
            CL_best = polar.CL_best_range()
            V_best = (2.0 * W / (atmo.rho * geom.S_ref * CL_best)) ** 0.5
            M_new = V_best / atmo.a
            if abs(M_new - M_iter) < 1e-4:
                M_iter = M_new
                break
            M_iter = M_new
        V_use = M_iter * atmo.a
        return _state(geom, engine, mass_kg, h, V_use, throttle=None, polar=polar)

    if mode == "fixed_V":
        if V is None:
            raise ValueError("mode='fixed_V' requires V (m/s).")
        polar = build_drag_polar(geom, V / atmo.a, h)
        return _state(geom, engine, mass_kg, h, V, throttle=None, polar=polar)

    if mode == "engine_equilibrium":
        return _engine_equilibrium(geom, engine, mass_kg, h, throttle, M_min, M_max)

    raise ValueError(f"Unknown mode {mode!r}")


def _engine_equilibrium(
    geom: Geometry, engine: Engine, mass_kg: float, h: float,
    throttle: float, M_min: float, M_max: float,
) -> CruiseState:
    """Solve throttle * T_max(V, h) = D(V, h, W) for V.

    The drag curve D(V) is U-shaped (min at V_md). With T(V) decreasing
    in V, the equation has 0 or 2 roots. We want the high-speed root,
    between V_md and V_max. If the engine cannot meet the minimum drag,
    no cruise solution exists.
    """
    import math
    atmo = ISA.at(h)
    W = mass_kg * _G

    # Pick a representative polar (use min-drag speed estimate at M=0.5
    # to get CDp, k; iterate once after locating V_md).
    polar_seed = build_drag_polar(geom, 0.5, h)
    CDp, k = polar_seed.CDp, polar_seed.k
    # Analytic minimum-drag speed for a parabolic polar.
    V_md = math.sqrt(2.0 * W / (atmo.rho * geom.S_ref) * math.sqrt(k / CDp))
    D_min = 2.0 * W * math.sqrt(k * CDp)

    def excess_thrust(V: float) -> float:
        M = V / atmo.a
        polar = build_drag_polar(geom, M, h)
        q = 0.5 * atmo.rho * V * V
        CL = W / (q * geom.S_ref)
        CD = polar.CD(CL)
        D = q * geom.S_ref * CD
        T = throttle * engine.thrust(M, h, throttle=1.0)
        return T - D

    f_md = excess_thrust(V_md)
    if f_md < 0:
        T_md = throttle * engine.thrust(V_md / atmo.a, h, throttle=1.0)
        raise RuntimeError(
            f"Engine cannot sustain cruise at h={h:.0f} m, mass={mass_kg:.0f} kg, "
            f"throttle={throttle:.2f}: max thrust at min-drag speed {T_md:.0f} N "
            f"is below minimum drag {D_min:.0f} N. Need throttle >= "
            f"{throttle * D_min / T_md:.2f}."
        )

    V_hi = M_max * atmo.a
    f_hi = excess_thrust(V_hi)
    if f_hi > 0:
        # Even at M_max, engine still has excess thrust. Return M_max as
        # the speed; the missile would actually try to keep accelerating.
        return _state(geom, engine, mass_kg, h, V_hi, throttle=throttle,
                      polar=build_drag_polar(geom, V_hi / atmo.a, h))

    V_eq = brentq(excess_thrust, V_md, V_hi, xtol=0.01)
    polar = build_drag_polar(geom, V_eq / atmo.a, h)
    return _state(geom, engine, mass_kg, h, V_eq, throttle=throttle, polar=polar)
