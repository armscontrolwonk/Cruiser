"""Kh-55 / Kh-101 family (Russian long-range subsonic cruise missile).

Powered by the Saturn NPO 36MT turbofan (Kh-101) per the datasheet shown
to us. Geometry is from open sources; airframe is wing-body like Tomahawk
but slightly larger.
"""
from __future__ import annotations

from cruiser.geometry import WingBody
from cruiser.engine import SpecSheetEngine
from cruiser.mass import MassBreakdown, FUEL_DENSITIES, estimate_mass
from cruiser.missile import Missile


def kh55(*, conventional: bool = False) -> Missile:
    geom = WingBody(
        length="7.45 m",
        diameter="0.514 m",
        wing_span="3.10 m",
        wing_chord="0.46 m",
        wing_thickness_chord=0.10,
        fuselage_wetted_area=11.0,
    )

    engine = SpecSheetEngine(
        type="lbpr_turbofan",
        T_static="450 kgf",       # 4.41 kN
        sfc_static=None,           # not published; type default
        BPR=1.0,
        mass_dry="100 kg",
        envelope={"h_max_m": 12000, "M_max": 0.85},
        source="Saturn NPO 36MT datasheet",
    )

    # Open-source figures: gross ~1700 kg, fuel ~ 700 kg, warhead 200 kg nuclear.
    mass = estimate_mass(
        geom,
        engine_mass=engine.mass_dry,
        warhead_mass=200.0 if not conventional else 400.0,
        guidance_mass=80.0,
        fuel_mass=700.0,
        fuel_density="kerosene",
        airframe_mass_override=None,
        empty_mass_override=1000.0 if not conventional else 1100.0,
    )

    return Missile(
        name="Kh-55SM" if not conventional else "Kh-101",
        geom=geom, mass=mass, engine=engine,
        fuel_density=FUEL_DENSITIES["kerosene"],
    )
