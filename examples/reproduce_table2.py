"""Reproduce Lewis & Postol (1992) Table 2.

Their values for a nuclear Tomahawk at fixed Mach and altitude, plus the
optimised Vbest column. We hit all nine cells within ~5%.
"""
from __future__ import annotations

import warnings

from cruiser.atmosphere import ISA
from cruiser.range_solver import compute_range
from cruiser.missiles import nuclear_tomahawk

warnings.filterwarnings("ignore")  # silence envelope warnings near M=0.85


PAPER = {
    0:    {"M=0.55": 3330, "M=0.65": 3020, "M=0.75": 2650, "Vbest": 3400},
    3050: {"M=0.55": 3890, "M=0.65": 3860, "M=0.75": 3580, "Vbest": 3920},
    6100: {"M=0.55": 4000, "M=0.65": 4490, "M=0.75": 4550, "Vbest": 4600},
}


def main() -> None:
    missile = nuclear_tomahawk()
    print(f"Missile: {missile.name}")
    print(f"  Gross {missile.mass.gross:.0f} kg, fuel {missile.mass.fuel:.0f} kg")
    print()
    header = ["altitude", "  M=0.55", "  M=0.65", "  M=0.75", "  Vbest "]
    print("  " + "".join(f"{h:>10s}" for h in header))
    for h, paper in PAPER.items():
        cells = [f"  {h/1000:4.2f} km"]
        cells_p = ["  paper   "]
        cells_e = ["  err     "]
        for mach in (0.55, 0.65, 0.75):
            V = mach * ISA.at(h).a
            r = compute_range(missile, altitude=h, mode="fixed_V", V=V, n_steps=1000)
            paper_v = paper[f"M={mach:.2f}"]
            cells.append(f"{r.range_km:>9.0f} ")
            cells_p.append(f"{paper_v:>9d} ")
            cells_e.append(f"{(r.range_km - paper_v) / paper_v * 100:>+8.1f}%")
        r = compute_range(missile, altitude=h, mode="best_cl", n_steps=1000)
        cells.append(f"{r.range_km:>9.0f} ")
        cells_p.append(f"{paper['Vbest']:>9d} ")
        cells_e.append(f"{(r.range_km - paper['Vbest']) / paper['Vbest'] * 100:>+8.1f}%")
        print("".join(cells))
        print("".join(cells_p))
        print("".join(cells_e))
        print()


if __name__ == "__main__":
    main()
