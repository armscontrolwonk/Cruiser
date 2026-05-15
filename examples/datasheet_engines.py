"""Demonstrate the datasheet-driven engine workflow.

Two engines as vendor datasheets, exactly as published:
  - Saturn NPO 36MT (turbofan, Russian, Kh-101 family)
  - Microturbo TR50 (turbojet, French, Storm Shadow/SCALP)

The SpecSheetEngine class consumes the published numbers in their native
units, defaults what is missing per engine type, and warns when asked
to operate outside the published envelope.
"""
from __future__ import annotations

import warnings

from cruiser.engine import SpecSheetEngine
from cruiser.units import tsfc_per_hour


def main() -> None:
    print("Saturn NPO 36MT (turbofan, Kh-101 family)")
    print("-" * 50)
    saturn = SpecSheetEngine(
        type="lbpr_turbofan",
        T_static="450 kgf",
        sfc_static=None,            # not published; use type default
        BPR=1.0,
        mass_dry="100 kg",
        source="Saturn NPO 36MT datasheet",
    )
    print(f"  Source:     {saturn.source}")
    print(f"  SL static:  {saturn.thrust(0.0, 0.0):.0f} N "
          f"({saturn.thrust(0.0, 0.0)/9.80665:.0f} kgf)")
    print(f"  SFC SL stat:{tsfc_per_hour(saturn.sfc(0.0, 0.0)):.3f} /hr  "
          f"(defaulted: {saturn.sfc_was_defaulted})")
    print(f"  At M=0.65, 6 km cruise:")
    print(f"    Thrust:    {saturn.thrust(0.65, 6100):.0f} N max")
    print(f"    SFC:       {tsfc_per_hour(saturn.sfc(0.65, 6100)):.3f} /hr")
    print()

    print("Microturbo TR50 (turbojet, Storm Shadow / SCALP-EG)")
    print("-" * 50)
    tr50 = SpecSheetEngine(
        type="turbojet",
        T_static="340 daN",
        sfc_static="2.64 lb/(daN*hr)",
        BPR=0.0,
        mass_dry="45 kg",
        envelope={"h_max_m": 7000, "M_max": 0.95},
        source="Microturbo TR50 datasheet (Scalp Naval)",
    )
    print(f"  Source:     {tr50.source}")
    print(f"  SL static:  {tr50.thrust(0.0, 0.0):.0f} N "
          f"({tr50.thrust(0.0, 0.0)/10:.0f} daN)")
    print(f"  SFC SL stat:{tsfc_per_hour(tr50.sfc(0.0, 0.0)):.3f} /hr "
          f"(equivalent to 2.64 lb/(daN*hr))")
    print(f"  At M=0.85, 6 km cruise:")
    print(f"    Thrust:    {tr50.thrust(0.85, 6100):.0f} N max")
    print(f"    SFC:       {tsfc_per_hour(tr50.sfc(0.85, 6100)):.3f} /hr")
    print()

    print("Envelope check: ask the TR50 to run outside its limits")
    print("-" * 50)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        tr50.thrust(M=0.5, h=10000)  # above h_max=7000
        for w in caught:
            print(f"  WARN: {w.message}")


if __name__ == "__main__":
    main()
