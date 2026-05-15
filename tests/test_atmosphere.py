"""ISA model sanity."""
import pytest
from cruiser.atmosphere import ISA


def test_sea_level():
    a = ISA.at(0.0)
    assert a.T == pytest.approx(288.15, rel=1e-4)
    assert a.p == pytest.approx(101325.0, rel=1e-4)
    assert a.rho == pytest.approx(1.225, rel=1e-3)
    assert a.a == pytest.approx(340.29, rel=1e-3)


def test_11km():
    a = ISA.at(11000.0)
    assert a.T == pytest.approx(216.65, rel=1e-3)
    # Pressure at tropopause ~ 22632 Pa
    assert a.p == pytest.approx(22632.0, rel=5e-3)
    assert a.rho == pytest.approx(0.3639, rel=5e-3)


def test_3km_and_6km_for_paper_table():
    a3 = ISA.at(3050.0)    # 10 kft
    a6 = ISA.at(6100.0)    # 20 kft
    assert 0.88 < a3.rho < 0.92
    assert 0.65 < a6.rho < 0.68


def test_inverse_density():
    # ISA: rho = 0.5 kg/m^3 occurs near 8.4 km.
    h = ISA.altitude_from_density(0.5)
    assert 8000 < h < 9000
    # Round-trip: invert a known altitude.
    rho_target = ISA.at(5000.0).rho
    h_back = ISA.altitude_from_density(rho_target)
    assert abs(h_back - 5000.0) < 5.0
