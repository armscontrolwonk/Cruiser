# cruiser

A Python implementation of the cruise missile range model from Lewis & Postol
(1992), "Long-range Nuclear Cruise Missiles and Stability", *Science & Global
Security* Vol. 3, Appendix A. Extends the original by solving for cruise
velocity from engine thrust and SFC instead of treating it as a given.

## What's in the box

```
cruiser/
  atmosphere.py     ISA model (0-25 km)
  units.py          parser for vendor-datasheet units (kgf, daN, lb/(daN*hr), ...)
  engine.py         SpecSheetEngine, TabulatedEngine, F107_Lewis_Postol
  geometry.py       WingBody, LiftingBody, FlyingWing archetypes
  aero.py           component build-up of the drag polar
  mass.py           mass breakdown with direct or scaling inputs
  cruise.py         single-point cruise solver: best-CL, fixed-V, equilibrium
  range_solver.py   Breguet integrator with discrete fuel-burn steps
  missiles/         reference configurations (Tomahawk, Kh-55, Storm Shadow)
```

## Quick start

```python
from cruiser.missiles import nuclear_tomahawk
from cruiser.range_solver import compute_range

m = nuclear_tomahawk()
r = compute_range(m, altitude=6100.0, mode="best_cl", n_steps=1000)
print(r)   # RangeResult(range=4402 km, flight_time=5.0 hr, mode='best_cl')
```

## Cruise solver modes

The framework supports four cruise modes. Pick one when calling
`compute_range`:

1. **`best_cl`** (Lewis-Postol Eq. A-5). Picks
   $C_L = \sqrt{C_{Dp}\,\pi\,AR\,e\,/\,3}$ at each fuel-burn step, then
   computes $V$ from level-flight balance $L=W$. The throttle setting
   needed to produce that thrust is back-computed.

2. **`fixed_V`** (Lewis-Postol Table 2 method). User supplies $V$ (m/s)
   and altitude; everything else falls out.

3. **`engine_equilibrium`** (this package's extension). User supplies a
   throttle setting; we solve $\tau \cdot T_\text{available}(V,h) = D(V,h,W)$
   for the high-speed cruise root using `scipy.optimize.brentq`. The
   minimum-drag speed sets the lower bracket; if the engine cannot meet
   $D_\text{min}$, the solver raises a clear `RuntimeError`.

4. **`climb_cruise`**. Altitude floats upward as fuel burns, keeping
   $C_L = C_L^\text{best}$ at a chosen target Mach.

## Engine workflow with vendor datasheets

The `SpecSheetEngine` class consumes vendor numbers in their native units,
handles missing data per engine type, and warns when asked to operate
outside the published envelope.

```python
from cruiser.engine import SpecSheetEngine

# Saturn NPO 36MT (turbofan, Kh-101 family) — SFC not published, defaults applied
saturn = SpecSheetEngine(
    type="lbpr_turbofan",
    T_static="450 kgf",
    sfc_static=None,
    BPR=1.0,
    mass_dry="100 kg",
)

# Microturbo TR50 (turbojet, Storm Shadow) — full datasheet
tr50 = SpecSheetEngine(
    type="turbojet",
    T_static="340 daN",
    sfc_static="2.64 lb/(daN*hr)",
    BPR=0.0,
    mass_dry="45 kg",
    envelope={"h_max_m": 7000, "M_max": 0.95},
)
```

Calibration with more than one data point refits the lapse coefficients:

```python
eng = SpecSheetEngine(
    type="lbpr_turbofan",
    T_static="635 lbf",
    sfc_static="0.686 1/hr",
    BPR=1.0,
    calibration_points=[
        (0.00, 0.0,   None, c_at_static),
        (0.65, 0.0,   None, c_at_cruise),
        (0.65, 6100., None, c_at_altitude),
    ],
)
```

If a full thrust/SFC table exists (rare), use `TabulatedEngine` with arrays
of Mach, altitude, thrust, and SFC; the package interpolates with
`scipy.interpolate.RegularGridInterpolator`.

## Mass inputs

`MassBreakdown` supports two modes:

- **Direct**: provide `empty_mass` and `fuel_mass`. The Tomahawk reference
  config uses this to match Lewis-Postol Table A-1 exactly.
- **Scaling**: provide geometry only; `estimate_mass()` computes airframe
  from areal density, fuel from internal volume × fuel density, etc.

You can also mix and match: use scaling but override individual components
via the `*_override` kwargs.

## Validation

`tests/test_tomahawk.py` reproduces Lewis & Postol Table 2:

| Altitude | M=0.55 (paper / ours) | M=0.65 | M=0.75 | Vbest |
|---------:|----------------------:|-------:|-------:|------:|
| SL       | 3330 / 3302           | 3020 / 3096 | 2650 / 2760 | 3400 / 3379 |
| 3.05 km  | 3890 / 3743           | 3860 / 3793 | 3580 / 3610 | 3920 / 3839 |
| 6.10 km  | 4000 / 3825           | 4490 / 4312 | 4550 / 4379 | 4600 / 4403 |

All cells within 5%. The drag polar reproduces Eq. A-4
($C_D = 0.034 + 0.071\,C_L^2$) to 4 decimal places.

Run with:

```
pip install -e .[test]
pytest -v
```

## Examples

```
python examples/reproduce_table2.py
python examples/datasheet_engines.py
python examples/engine_equilibrium.py
```

## Reference

George N. Lewis and Theodore A. Postol, "Long-range Nuclear Cruise Missiles
and Stability", *Science & Global Security* (1992), Vol. 3, pp. 49–99.
Appendix A is at pp. 76–85.
