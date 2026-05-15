"""Missile container: bundles geometry, mass, and engine."""
from __future__ import annotations

from dataclasses import dataclass

from cruiser.geometry import Geometry
from cruiser.mass import MassBreakdown
from cruiser.engine import Engine


@dataclass
class Missile:
    name: str
    geom: Geometry
    mass: MassBreakdown
    engine: Engine
    fuel_density: float = 935.0   # kg/m^3 (RJ-4 default)

    @property
    def gross_mass(self) -> float:
        return self.mass.gross

    @property
    def empty_mass(self) -> float:
        return self.mass.empty

    @property
    def fuel_mass(self) -> float:
        return self.mass.fuel
