"""Cruise missile range model after Lewis & Postol (1992), Appendix A.

Implements the Breguet range equation with pluggable drag-polar, engine,
and geometry models. Extends the original paper by solving for cruise
velocity from engine thrust/SFC instead of treating V as a given.
"""

from cruiser.atmosphere import ISA
from cruiser.engine import SpecSheetEngine, TabulatedEngine, F107_Lewis_Postol
from cruiser.geometry import WingBody, LiftingBody, FlyingWing
from cruiser.aero import DragPolar, build_drag_polar
from cruiser.mass import MassBreakdown
from cruiser.missile import Missile
from cruiser.cruise import CruiseState, solve_cruise
from cruiser.range_solver import compute_range, RangeResult

__all__ = [
    "ISA",
    "SpecSheetEngine",
    "TabulatedEngine",
    "F107_Lewis_Postol",
    "WingBody",
    "LiftingBody",
    "FlyingWing",
    "DragPolar",
    "build_drag_polar",
    "MassBreakdown",
    "Missile",
    "CruiseState",
    "solve_cruise",
    "compute_range",
    "RangeResult",
]
