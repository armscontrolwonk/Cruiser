"""Storm Shadow / SCALP-EG (MBDA, Anglo-French air-launched cruise missile).

Engine: Microturbo TR50 turbojet per the vendor datasheet. The airframe
is a faceted lifting-body shape with chine lift.

k_extra: 0.015. Larger than Tomahawk because lifting-body configurations
have higher trim drag (long body moment arm) and more interference. No
measured polar is published; this is an order-of-magnitude estimate
following Raymer Ch. 12 guidance for non-clean configurations.
"""
from __future__ import annotations

from cruiser.geometry import LiftingBody
from cruiser.engine import SpecSheetEngine
from cruiser.mass import MassBreakdown, FUEL_DENSITIES, estimate_mass
from cruiser.missile import Missile


STORM_SHADOW_K_EXTRA = 0.015


def storm_shadow() -> Missile:
    geom = LiftingBody(
        length="5.10 m",
        body_width="0.48 m",
        body_height="0.55 m",
        wing_span="3.00 m",
        wing_chord="0.40 m",
        wing_thickness_chord=0.07,
        wing_sweep_deg=35.0,
        k_extra=STORM_SHADOW_K_EXTRA,
    )

    engine = SpecSheetEngine(
        type="turbojet",
        T_static="340 daN",                # 3.4 kN max
        sfc_static="2.64 lb/(daN*hr)",     # 1.18 /hr SL static
        BPR=0.0,
        mass_dry="45 kg",
        envelope={"h_max_m": 7000, "M_max": 0.95},
        source="Microturbo TR50 datasheet (Scalp Naval)",
    )

    # Open-source: gross 1300 kg, warhead 450 kg (BROACH), fuel ~ 350 kg.
    mass = estimate_mass(
        geom,
        engine_mass=engine.mass_dry,
        warhead_mass=450.0,
        guidance_mass=60.0,
        fuel_mass=350.0,
        fuel_density="JP-10",
        empty_mass_override=950.0,
    )

    return Missile(
        name="Storm Shadow / SCALP-EG",
        geom=geom, mass=mass, engine=engine,
        fuel_density=FUEL_DENSITIES["JP-10"],
    )
