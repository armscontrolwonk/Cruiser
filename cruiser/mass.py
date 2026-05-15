"""Mass breakdown for a cruise missile.

Two modes:

  - Direct: user supplies empty_mass and fuel_mass; we trust them.
  - Scaling: estimate component masses from geometry and engine spec, sum,
    and (if a fuel mass is not given) size fuel to fill internal volume.

The Lewis-Postol values (Tomahawk Table A-1) are reproduced exactly when
masses are given directly.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import math

from cruiser.geometry import Geometry
from cruiser.units import to_kg


# Typical fuel densities [kg/m^3]
FUEL_DENSITIES = {
    "JP-5": 810.0,
    "JP-8": 805.0,
    "JP-10": 940.0,
    "RJ-4": 935.0,
    "RJ-5": 1080.0,
    "kerosene": 800.0,
}


@dataclass
class MassBreakdown:
    airframe: float            # kg
    engine: float              # kg
    warhead: float             # kg
    guidance: float            # kg
    fuel_system: float         # kg  (tanks, plumbing, residuals)
    fuel: float                # kg  (usable)
    other: float = 0.0

    @property
    def empty(self) -> float:
        return (self.airframe + self.engine + self.warhead
                + self.guidance + self.fuel_system + self.other)

    @property
    def gross(self) -> float:
        return self.empty + self.fuel

    def __repr__(self) -> str:
        return (
            f"MassBreakdown(gross={self.gross:.0f} kg, empty={self.empty:.0f} kg, "
            f"fuel={self.fuel:.0f} kg)"
        )


def _airframe_mass(geom: Geometry) -> float:
    """Areal-density estimate. Cruise-missile airframes run ~10-14 kg/m^2
    of wetted area for aluminium structure, less for composite."""
    return 12.0 * geom.total_wetted_area()


def estimate_mass(
    geom: Geometry,
    *,
    engine_mass=None,
    warhead_mass=0.0,
    guidance_mass=45.0,
    fuel_mass=None,
    fuel_density: float | str = "RJ-4",
    fuel_system_fraction: float = 0.10,
    empty_mass_override=None,
    airframe_mass_override=None,
) -> MassBreakdown:
    """Build a MassBreakdown for the given geometry.

    Parameters
    ----------
    engine_mass : mass-like or None
        Engine dry mass. If None, treated as 0 here (set engine.mass_dry
        and the missile builder forwards it).
    warhead_mass, guidance_mass : mass-like
        Direct inputs.
    fuel_mass : mass-like or None
        If None, sized to fill geom.volume_internal at the given density.
    fuel_density : float [kg/m^3] or name (e.g. 'RJ-4', 'JP-10').
    fuel_system_fraction : fraction of fuel mass for tanks/plumbing/residuals.
    empty_mass_override : if provided, replaces the summed empty mass and
        backs out airframe by subtraction.
    """
    rho_fuel = (FUEL_DENSITIES[fuel_density] if isinstance(fuel_density, str)
                else float(fuel_density))

    if airframe_mass_override is not None:
        airframe = to_kg(airframe_mass_override)
    else:
        airframe = _airframe_mass(geom)

    engine = to_kg(engine_mass) if engine_mass is not None else 0.0
    warhead = to_kg(warhead_mass) if warhead_mass else 0.0
    guidance = to_kg(guidance_mass) if guidance_mass else 0.0

    if fuel_mass is None:
        if geom.volume_internal is None:
            raise ValueError(
                "fuel_mass not given and geometry has no internal volume estimate."
            )
        fuel = rho_fuel * geom.volume_internal
    else:
        fuel = to_kg(fuel_mass)

    fuel_system = fuel_system_fraction * fuel

    if empty_mass_override is not None:
        empty_target = to_kg(empty_mass_override)
        # Back out airframe so the totals match the user's value.
        airframe = max(0.0, empty_target - (engine + warhead + guidance + fuel_system))

    return MassBreakdown(
        airframe=airframe, engine=engine, warhead=warhead,
        guidance=guidance, fuel_system=fuel_system, fuel=fuel,
    )
