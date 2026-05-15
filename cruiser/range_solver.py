"""Range integrator following Lewis-Postol's discrete fuel-burn scheme.

The flight is broken into N fuel-burn steps. At each step we solve the
cruise condition for the current weight (and possibly altitude), then
advance R by dR = V * dm / (c * T_used) where c is SFC in kg/(N*s),
T_used = drag at the equilibrium cruise condition, and dm is fuel mass
burnt in this step.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

from cruiser.atmosphere import ISA
from cruiser.aero import build_drag_polar
from cruiser.missile import Missile
from cruiser.cruise import solve_cruise, CruiseState


_G = 9.80665


@dataclass
class RangeResult:
    range_m: float
    flight_time_s: float
    states: list[CruiseState] = field(default_factory=list)
    altitude_history: list[float] = field(default_factory=list)
    fuel_history: list[float] = field(default_factory=list)
    mode: str = ""
    notes: list[str] = field(default_factory=list)

    @property
    def range_km(self) -> float:
        return self.range_m / 1000.0

    @property
    def flight_time_hr(self) -> float:
        return self.flight_time_s / 3600.0

    def __repr__(self) -> str:
        return (f"RangeResult(range={self.range_km:.0f} km, "
                f"flight_time={self.flight_time_hr:.2f} hr, mode={self.mode!r})")


def compute_range(
    missile: Missile,
    *,
    altitude: float = 0.0,
    mode: Literal["best_cl", "fixed_V", "engine_equilibrium", "climb_cruise"] = "best_cl",
    V: float | None = None,
    throttle: float = 1.0,
    climb_mach: float = 0.70,
    n_steps: int = 1000,
    fuel_reserve_fraction: float = 0.0,
    record_states: bool = False,
) -> RangeResult:
    """Integrate the Breguet equation in n_steps fuel-burn increments.

    Parameters
    ----------
    altitude : initial cruise altitude [m]. For climb_cruise this is the
        starting altitude; it floats upward to keep CL = CL_best.
    mode : cruise solver mode at each step.
    V : required when mode='fixed_V' [m/s].
    throttle : required for engine_equilibrium.
    climb_mach : target Mach to maintain during climb_cruise.
    n_steps : Lewis-Postol use 1130; 500-2000 are reasonable.
    fuel_reserve_fraction : fraction of fuel held unburnt at end of cruise.
    """
    fuel_total = missile.mass.fuel * (1.0 - fuel_reserve_fraction)
    if fuel_total <= 0:
        raise ValueError("No fuel to burn.")
    dm = fuel_total / n_steps        # kg burnt per step
    m_kg = missile.mass.gross        # current total mass [kg]

    R = 0.0
    t = 0.0
    states: list[CruiseState] = []
    alt_hist: list[float] = []
    fuel_hist: list[float] = []
    h_current = altitude
    notes: list[str] = []

    for i in range(n_steps):
        if mode == "climb_cruise":
            # Float altitude so CL_best is reached at the chosen Mach.
            W_N = m_kg * _G
            polar = build_drag_polar(missile.geom, climb_mach, h_current)
            CL_best = polar.CL_best_range()
            a_local = ISA.at(h_current).a
            V_target = climb_mach * a_local
            rho_needed = 2.0 * W_N / (V_target ** 2 * missile.geom.S_ref * CL_best)
            try:
                h_current = ISA.altitude_from_density(rho_needed)
            except ValueError:
                notes.append(f"climb_cruise: target altitude out of ISA range at step {i}")
            state = solve_cruise(
                missile.geom, missile.engine, m_kg, h_current,
                mode="best_cl",
            )
        else:
            state = solve_cruise(
                missile.geom, missile.engine, m_kg, h_current,
                mode=mode, V=V, throttle=throttle,
            )

        # Step contribution.
        dt = dm / (state.sfc * state.drag)
        dR = state.V * dt
        R += dR
        t += dt
        m_kg -= dm

        if record_states:
            states.append(state)
        alt_hist.append(h_current)
        fuel_hist.append((i + 1) * dm)

    return RangeResult(
        range_m=R, flight_time_s=t, states=states,
        altitude_history=alt_hist, fuel_history=fuel_hist,
        mode=mode, notes=notes,
    )
