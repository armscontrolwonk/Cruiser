"""Nuclear Tomahawk reference configuration.

Geometry and masses are from Lewis & Postol (1992), Table A-1.

Two calibrations live here (not in framework code):

  1. k_extra = 0.010 added to the pure-wing induced drag. Lewis-Postol
     Eq. A-4 gives CD = 0.034 + 0.071 CL^2 for the Tomahawk. With AR=6
     and Raymer Oswald e=0.866, pure-wing k_induced = 1/(pi*6*0.866)
     = 0.0612. The paper's k of 0.071 implies an additional 0.010 from
     body-upwash, trim drag, and control-surface induced drag. Setting
     k_extra=0.010 reproduces Eq. A-4 to within 1 percent.

  2. The engine SFC table in F107_Lewis_Postol is hand-tuned to reproduce
     Lewis-Postol's Table 2 ranges. This is a calibration, not a derived
     SFC model. For predictive use on other engines, prefer SpecSheetEngine.
"""
from __future__ import annotations

from cruiser.geometry import WingBody
from cruiser.engine import F107_Lewis_Postol
from cruiser.mass import MassBreakdown, FUEL_DENSITIES
from cruiser.missile import Missile


# Calibration to Lewis-Postol Eq. A-4. See module docstring.
TOMAHAWK_K_EXTRA = 0.010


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
        k_extra=TOMAHAWK_K_EXTRA,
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
