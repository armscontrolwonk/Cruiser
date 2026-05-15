"""Unit-conversion round-trip and edge cases."""
import math

import pytest

from cruiser.units import to_newtons, to_kg, to_meters, to_tsfc_si, tsfc_per_hour


def test_force_units():
    assert to_newtons(100.0) == pytest.approx(100.0)
    assert to_newtons("100 N") == pytest.approx(100.0)
    assert to_newtons("1 kN") == pytest.approx(1000.0)
    assert to_newtons("1 daN") == pytest.approx(10.0)
    assert to_newtons("1 lbf") == pytest.approx(4.4482, rel=1e-3)
    assert to_newtons("1 kgf") == pytest.approx(9.80665)
    assert to_newtons("340 daN") == pytest.approx(3400.0)
    assert to_newtons("450 kgf") == pytest.approx(450 * 9.80665)


def test_mass_units():
    assert to_kg("1 lb") == pytest.approx(0.4536, rel=1e-3)
    assert to_kg("145 lb") == pytest.approx(65.77, rel=1e-3)


def test_length_units():
    assert to_meters("1 in") == pytest.approx(0.0254)
    assert to_meters("26.8 in") == pytest.approx(0.681, rel=1e-3)
    assert to_meters("22970 ft") == pytest.approx(7002, rel=1e-3)


def test_tsfc_lewis_postol_form():
    # "0.686 1/hr" means 0.686 lb-fuel / (lbf-thrust * hr). The lb / lbf
    # ratio cancels *numerically* but we still divide by g_0 to get SI
    # kg/(N*s).
    c_si = to_tsfc_si("0.686 1/hr")
    expected = 0.686 / (3600.0 * 9.80665)
    assert c_si == pytest.approx(expected, rel=1e-4)
    # Round-trip back to the "/hr" form.
    assert tsfc_per_hour(c_si) == pytest.approx(0.686, rel=1e-4)


def test_tsfc_microturbo_form():
    # TR50: 2.64 lb/(daN*hr)
    c_si = to_tsfc_si("2.64 lb/(daN*hr)")
    # Convert by hand: 2.64 lb / (daN * hr) * 0.4536 kg/lb / 10 N/daN / 3600 s/hr
    expected = 2.64 * 0.45359237 / (10.0 * 3600.0)
    assert c_si == pytest.approx(expected, rel=1e-4)
    # And in "1/hr" form should be ~1.18 (lb/lbf/hr)
    # 2.64 lb/(daN*hr) * (1 daN / 2.2481 lbf) = 1.174 lb/(lbf*hr)
    assert tsfc_per_hour(c_si) == pytest.approx(1.174, rel=1e-3)
