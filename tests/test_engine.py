"""Engine model behaviour."""
import pytest

from cruiser.engine import SpecSheetEngine, F107_Lewis_Postol
from cruiser.units import tsfc_per_hour


def test_f107_static_matches_paper():
    eng = F107_Lewis_Postol()
    # Lewis-Postol cite 0.686 /hr SL static; we add +3% installation loss.
    c = eng.sfc(0.0, 0.0, throttle=1.0)
    assert tsfc_per_hour(c) == pytest.approx(0.686 * 1.03, rel=1e-2)
    # SL static thrust 635 lbf = 2825 N
    T = eng.thrust(0.0, 0.0, throttle=1.0)
    assert T == pytest.approx(635 * 4.4482, rel=1e-3)


def test_f107_cruise_sfc_rises():
    eng = F107_Lewis_Postol()
    c_static = eng.sfc(0.0, 0.0)
    c_cruise = eng.sfc(0.65, 0.0)
    # Lewis-Postol: "30-40% increase" at cruise.
    rise = c_cruise / c_static
    assert 1.25 < rise < 1.45


def test_f107_altitude_reduces_sfc():
    eng = F107_Lewis_Postol()
    c_sl = eng.sfc(0.65, 0.0)
    c_6km = eng.sfc(0.65, 6100.0)
    # Fig A-2 shows altitude reduces SFC.
    assert c_6km < c_sl


def test_saturn_36mt_specsheet():
    eng = SpecSheetEngine(
        type="lbpr_turbofan",
        T_static="450 kgf",
        BPR=1.0,
        mass_dry="100 kg",
    )
    # SL static max thrust: 450 kgf = ~4414 N
    T = eng.thrust(0.0, 0.0)
    assert T == pytest.approx(450 * 9.80665, rel=1e-3)
    # SFC defaulted, should fall within textbook turbofan range
    c = eng.sfc(0.0, 0.0)
    assert 0.5 < tsfc_per_hour(c) < 1.1
    assert eng.sfc_was_defaulted


def test_tr50_turbojet_specsheet():
    eng = SpecSheetEngine(
        type="turbojet",
        T_static="340 daN",
        sfc_static="2.64 lb/(daN*hr)",
        BPR=0.0,
        mass_dry="45 kg",
        envelope={"h_max_m": 7000, "M_max": 0.95},
    )
    # 340 daN = 3400 N
    assert eng.thrust(0.0, 0.0) == pytest.approx(3400.0, rel=1e-3)
    # SFC at SL static
    assert tsfc_per_hour(eng.sfc(0.0, 0.0)) == pytest.approx(1.174, rel=1e-2)
    # Envelope warning at high altitude
    import warnings
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        eng.thrust(0.5, 9000.0)
        assert any("envelope" in str(x.message) for x in w)


def test_calibration_with_two_points():
    """Provide static + cruise; the lapse fit should hit both."""
    from cruiser.units import to_tsfc_si
    eng = SpecSheetEngine(
        type="lbpr_turbofan",
        T_static="635 lbf",
        sfc_static="0.686 1/hr",
        BPR=1.0,
        calibration_points=[
            (0.0, 0.0, None, to_tsfc_si("0.686 1/hr")),
            (0.65, 0.0, None, to_tsfc_si("0.95 1/hr")),
        ],
    )
    c = eng.sfc(0.65, 0.0)
    assert tsfc_per_hour(c) == pytest.approx(0.95, rel=2e-2)
