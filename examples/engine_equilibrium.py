"""The engine-equilibrium cruise mode: V emerges from T_engine(V) = D(V).

Lewis-Postol take cruise velocity as a given. This package's extension
solves for V directly from thrust/drag balance at a chosen throttle.
Two regimes:
  - throttle near 1.0 -> high-speed root (parasite-drag-limited cruise)
  - throttle just above the min-drag floor -> near best-CL conditions
"""
from __future__ import annotations

import warnings

from cruiser.cruise import solve_cruise
from cruiser.missiles import nuclear_tomahawk

warnings.filterwarnings("ignore")


def main() -> None:
    missile = nuclear_tomahawk()
    print(f"Missile: {missile.name}")
    print(f"  Gross mass: {missile.mass.gross:.0f} kg")
    print()

    print("Cruise equilibrium at 3,050 m, varying throttle:")
    print("  throttle    Mach     V (m/s)    L/D     range-equiv")
    for tau in [1.00, 0.95, 0.85, 0.75, 0.65, 0.55]:
        try:
            s = solve_cruise(missile.geom, missile.engine, missile.mass.gross,
                             h=3050.0, mode="engine_equilibrium", throttle=tau)
            print(f"    {tau:.2f}    {s.M:.3f}    {s.V:.1f}     {s.LD:.2f}    "
                  f"  (V/c)(L/D) = {s.V / s.sfc * s.LD * 1e-6:.1f} Mm")
        except RuntimeError as e:
            print(f"    {tau:.2f}    INFEASIBLE  ({str(e).splitlines()[0][:60]}...)")
    print()

    print("Comparison at 3,050 m and gross mass:")
    s_best = solve_cruise(missile.geom, missile.engine, missile.mass.gross,
                          h=3050.0, mode="best_cl")
    print(f"  best_cl:            M={s_best.M:.3f}, L/D={s_best.LD:.2f}, "
          f"throttle implied={s_best.throttle:.2f}")
    s_eq = solve_cruise(missile.geom, missile.engine, missile.mass.gross,
                        h=3050.0, mode="engine_equilibrium", throttle=1.0)
    print(f"  full throttle eq:   M={s_eq.M:.3f}, L/D={s_eq.LD:.2f}")


if __name__ == "__main__":
    main()
