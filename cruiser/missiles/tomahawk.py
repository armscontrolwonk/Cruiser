"""Nuclear Tomahawk reference configuration.

Geometry and masses are from Lewis & Postol (1992), Table A-1. The engine
is the F107-WR-101 modelled per Lewis-Postol Figure A-2 (their SFC chart),
which is the closest match to their reported ranges in Table 2.
"""
from __future__ import annotations

from cruiser.geometry import WingBody
from cruiser.engine import F107_Lewis_Postol
from cruiser.mass import MassBreakdown, FUEL_DENSITIES
from cruiser.missile import Missile


def nuclear_tomahawk() -> Missile:
    geom = WingBody(
        length="5.55 m",
        diameter="0.52 m",
        wing_span="2.59 m",
        wing_chord="0.43 m",
        wing_thickness_chord=0.082,
        tail_wetted_area=0.84,
        tail_thickness_chord=0.083,
        fuselage_wetted_area=9.12,
    )

    # Lewis-Postol Table A-1: gross 1184 kg, usable fuel 513 kg.
    # Empty = 1184 - 513 = 671 kg. Use direct overrides to match exactly.
    mass = MassBreakdown(
        airframe=671.0 - 65.8 - 123.0 - 45.0 - 51.3,  # back-fill so empty=671
        engine=65.8,   # F107-WR-101 dry weight 145 lb
        warhead=123.0, # W80 nuclear warhead
        guidance=45.0, # Lewis-Postol Table A-1 footnote
        fuel_system=51.3,   # 10% of 513
        fuel=513.0,    # Lewis-Postol Table A-1
    )

    engine = F107_Lewis_Postol()
    return Missile(
        name="Nuclear Tomahawk (BGM-109A)",
        geom=geom, mass=mass, engine=engine,
        fuel_density=FUEL_DENSITIES["RJ-4"],
    )
