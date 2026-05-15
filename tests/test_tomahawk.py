"""Reproduce Lewis & Postol (1992) Appendix A and Table 2."""
import pytest

from cruiser.atmosphere import ISA
from cruiser.aero import build_drag_polar
from cruiser.cruise import solve_cruise
from cruiser.range_solver import compute_range
from cruiser.missiles import nuclear_tomahawk


def test_drag_polar_matches_paper():
    """Lewis-Postol Eq. A-4: CD = 0.034 + 0.071 * CL^2 at M~0.65."""
    m = nuclear_tomahawk()
    polar = build_drag_polar(m.geom, M=0.65, h=3050.0)
    # Allow modest tolerance: their build-up uses slightly different form factors.
    assert polar.CDp == pytest.approx(0.034, abs=0.010)
    assert polar.k == pytest.approx(0.071, abs=0.020)


def test_breguet_table2_M055_sea_level():
    """Lewis-Postol Table 2: Mach 0.55, SL -> 3,330 km."""
    m = nuclear_tomahawk()
    a_sl = ISA.at(0.0).a
    V = 0.55 * a_sl
    r = compute_range(m, altitude=0.0, mode="fixed_V", V=V, n_steps=1000)
    # Within 10% is good for an independent build of the polar/SFC.
    assert r.range_km == pytest.approx(3330.0, rel=0.10), r


def test_breguet_table2_Vbest_sea_level():
    """Lewis-Postol Table 2: Vbest, SL -> 3,400 km."""
    m = nuclear_tomahawk()
    r = compute_range(m, altitude=0.0, mode="best_cl", n_steps=1000)
    assert r.range_km == pytest.approx(3400.0, rel=0.10), r


def test_breguet_table2_Vbest_6km():
    """Lewis-Postol Table 2: Vbest, 6.1 km -> 4,600 km."""
    m = nuclear_tomahawk()
    r = compute_range(m, altitude=6100.0, mode="best_cl", n_steps=1000)
    assert r.range_km == pytest.approx(4600.0, rel=0.10), r


def test_climb_cruise_beats_fixed_altitude():
    """Climb-cruise should match or exceed fixed-altitude best_cl at SL."""
    m = nuclear_tomahawk()
    r_fixed = compute_range(m, altitude=0.0, mode="best_cl", n_steps=500)
    r_climb = compute_range(m, altitude=0.0, mode="climb_cruise",
                            climb_mach=0.65, n_steps=500)
    assert r_climb.range_km >= r_fixed.range_km - 1.0


def test_engine_equilibrium_mode_runs():
    """The new mode should produce a sensible answer near the best_cl one.

    The Tomahawk at gross weight needs roughly 90-95% throttle to cruise
    at 3 km. At full throttle, the equilibrium speed is faster than V_best
    so L/D is lower and range is correspondingly less.
    """
    m = nuclear_tomahawk()
    r_eq = compute_range(m, altitude=3050.0, mode="engine_equilibrium",
                         throttle=1.0, n_steps=300)
    r_best = compute_range(m, altitude=3050.0, mode="best_cl", n_steps=300)
    # Full-throttle equilibrium picks the high-speed root with lower L/D;
    # range will be 60-100% of best.
    assert 0.5 * r_best.range_km < r_eq.range_km < 1.05 * r_best.range_km


def test_engine_equilibrium_throttle_too_low_raises():
    """Below the minimum-thrust-required throttle, no cruise solution exists."""
    import pytest
    m = nuclear_tomahawk()
    with pytest.raises(RuntimeError, match="cannot sustain cruise"):
        compute_range(m, altitude=3050.0, mode="engine_equilibrium",
                      throttle=0.30, n_steps=10)
