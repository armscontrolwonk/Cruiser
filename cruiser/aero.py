"""Drag polar build-up.

C_D = C_Dp + C_L^2 / (pi * AR * e)

Parasite drag is built up from component skin-friction and form factors:
  C_Dp = (1/S_ref) * sum_i [ C_f,i * FF_i * Q_i * S_wet,i ]
         + misc fraction
         + inlet/protuberance increments

Oswald efficiency e uses Raymer's straight-wing approximation:
  e = 1.78 * (1 - 0.045 AR^0.68) - 0.64    (AR > 3)
For high-sweep wings, multiply by cos(sweep)^0.15 (small correction).
"""
from __future__ import annotations

from dataclasses import dataclass
import math

from cruiser.atmosphere import ISA
from cruiser.geometry import Geometry, Component


@dataclass
class DragPolar:
    CDp: float          # parasite drag coefficient
    k: float            # induced-drag factor (1 / (pi*AR*e))
    AR: float
    e: float
    S_ref: float
    components_CDp: dict          # per-component contribution
    M: float = 0.0
    h: float = 0.0

    def CD(self, CL: float) -> float:
        return self.CDp + self.k * CL * CL

    def LD(self, CL: float) -> float:
        return CL / self.CD(CL)

    def CL_best_range(self) -> float:
        """Lewis-Postol Eq. A-5: CL that maximises V*L/D for fixed altitude
        when SFC is assumed independent of speed."""
        return math.sqrt(self.CDp / (3.0 * self.k))

    def LD_max(self) -> float:
        """Classic maximum lift-to-drag ratio."""
        return 0.5 / math.sqrt(self.CDp * self.k)

    def __repr__(self) -> str:
        return (f"DragPolar(CDp={self.CDp:.4f}, k={self.k:.4f}, "
                f"e={self.e:.3f}, AR={self.AR:.2f})")


def _Cf_turbulent(Re: float, M: float) -> float:
    """Prandtl-Schlichting turbulent flat-plate skin friction with
    compressibility correction."""
    Re = max(Re, 1e5)
    Cf_inc = 0.455 / (math.log10(Re) ** 2.58)
    return Cf_inc / (1.0 + 0.144 * M * M) ** 0.65


def _FF_body(fineness: float) -> float:
    """Hoerner/Raymer form factor for axisymmetric body."""
    f = max(fineness, 2.5)
    return 1.0 + 60.0 / (f ** 3) + f / 400.0


def _FF_wing(t_over_c: float, x_c_max: float, M: float, sweep: float) -> float:
    """Raymer form factor for a wing-like surface."""
    tc = max(t_over_c, 1e-3)
    xc = max(x_c_max, 0.10)
    return (1.0 + 0.6 * tc / xc + 100.0 * tc ** 4) * (
        1.34 * (M ** 0.18) * (math.cos(sweep) ** 0.28)
    )


def _oswald_e(AR: float, sweep: float = 0.0) -> float:
    """Raymer straight-wing Oswald efficiency, with mild sweep penalty."""
    e0 = 1.78 * (1.0 - 0.045 * AR ** 0.68) - 0.64
    return max(0.5, e0) * (math.cos(sweep) ** 0.15)


def build_drag_polar(
    geom: Geometry,
    M: float,
    h: float,
    misc_fraction: float = 0.10,
    inlet_loss: float = 0.0,
) -> DragPolar:
    """Build a drag polar at a given Mach and altitude.

    misc_fraction: bookkeeping fraction added to summed-component C_Dp to
        cover interference, trim, control-surface, and antenna drag.
        Lewis-Postol use 10%.

    inlet_loss: explicit additive contribution to C_Dp (referenced to S_ref)
        for inlet spillage, plume effects, etc.
    """
    atmo = ISA.at(h)
    if M < 1e-6:
        M_eval = 1e-6
        V = 1e-3
    else:
        M_eval = M
        V = M * atmo.a

    CDp_sum = 0.0
    parts = {}
    for comp in geom.components:
        Re = atmo.rho * V * comp.char_length / atmo.mu
        Cf = _Cf_turbulent(Re, M_eval)
        if comp.kind == "body":
            FF = _FF_body(comp.fineness)
        elif comp.kind in ("wing", "tail"):
            FF = _FF_wing(comp.t_over_c, comp.x_over_c_max, M_eval, comp.sweep)
        elif comp.kind == "inlet":
            FF = 1.0
        else:
            FF = 1.0
        contrib = Cf * FF * comp.interference_Q * comp.wetted_area / geom.S_ref
        parts[comp.name] = contrib
        CDp_sum += contrib

    CDp = CDp_sum * (1.0 + misc_fraction) + inlet_loss
    e = _oswald_e(geom.AR, geom.sweep) * geom.e_factor
    k = 1.0 / (math.pi * geom.AR * e)
    return DragPolar(
        CDp=CDp, k=k, AR=geom.AR, e=e, S_ref=geom.S_ref,
        components_CDp=parts, M=M, h=h,
    )
