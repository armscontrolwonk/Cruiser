"""Mass breakdown for a cruise missile.

Two modes:

  - Direct: user supplies empty_mass and fuel_mass; we trust them.
  - Scaling: estimate component masses from geometry and engine spec, sum,
    and (if a fuel mass is not given) size fuel to fill internal volume.

The Lewis-Postol values (Tomahawk Table A-1) are reproduced exactly when
masses are given directly.

Named configuration constants below are the "knobs" of the mass estimator.
Each has a citation; users can override at call site.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import math

from cruiser.geometry import Geometry
from cruiser.units import to_kg


# Fuel densities [kg/m^3] from CRC Handbook of Aviation Fuel Properties
# (CRC Report 530) and Lewis-Postol Eq. Appendix-A footnote on RJ-4.
FUEL_DENSITIES = {
    "JP-5": 810.0,
    "JP-8": 805.0,
    "JP-10": 940.0,
    "RJ-4": 935.0,    # TH-Dimer; used in conventional Tomahawk variants
    "RJ-5": 1080.0,   # Shelldyne-H; higher density, considered for cruise missiles
    "kerosene": 800.0,
}

# Airframe structural areal density [kg/m^2 of total wetted area].
# Range from Raymer "Aircraft Design" 6th ed. Ch. 15 statistical data for
# UAV/missile-class structures:
#   - Aluminium semi-monocoque:    ~12 kg/m^2
#   - Composite/honeycomb skin:     ~ 8 kg/m^2
#   - Heavily reinforced (penetrator): ~16 kg/m^2
# Default 12.0 assumes aluminium. Override in MassBreakdown for composites.
DEFAULT_AIRFRAME_AREAL_DENSITY = 12.0   # kg / m^2

# Fraction of total fuel that is unusable (tank residuals + plumbing +
# vapour). Lewis-Postol 1992 Table A-1 footnote: "Assuming that 90 percent
# of this is usable fuel, the rest being unusable fuel, gas tanks, tubing,
# etc." -- i.e., 10% non-usable. The fuel-system *mass* is then taken to
# be 10% of usable fuel mass (a separate but numerically equal assumption).
DEFAULT_FUEL_SYSTEM_FRACTION = 0.10

# Guidance-package mass for a TERCOM-equipped nuclear cruise missile.
# Lewis-Postol Table A-1 footnote: 45 kg. Conventional GPS+TERCOM units
# (Block IV Tomahawk) are heavier; user should override.
DEFAULT_GUIDANCE_MASS_NUCLEAR_KG = 45.0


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


def _airframe_mass(geom: Geometry, areal_density_kg_m2: float) -> float:
    return areal_density_kg_m2 * geom.total_wetted_area()


def estimate_mass(
    geom: Geometry,
    *,
    engine_mass=None,
    warhead_mass=0.0,
    guidance_mass: float = DEFAULT_GUIDANCE_MASS_NUCLEAR_KG,
    fuel_mass=None,
    fuel_density: float | str = "RJ-4",
    fuel_system_fraction: float = DEFAULT_FUEL_SYSTEM_FRACTION,
    airframe_areal_density: float = DEFAULT_AIRFRAME_AREAL_DENSITY,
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
        airframe = _airframe_mass(geom, airframe_areal_density)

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
