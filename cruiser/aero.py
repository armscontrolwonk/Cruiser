"""Drag polar build-up.

  C_D = C_Dp + k * C_L^2,    k = k_induced + k_extra

Parasite drag from component skin-friction and form factors:
  C_Dp = (1/S_ref) * sum_i [ C_f,i * FF_i * Q_i * S_wet,i ]
         + misc fraction
         + inlet/protuberance increments

Drag due to lift has two parts:
  k_induced = 1 / (pi * AR * e)        ; pure lifting-line induced drag
  k_extra                              ; geometry.k_extra; captures trim,
                                       ; body-upwash, control-surface and
                                       ; other CL^2 effects not in e_wing.

Oswald efficiency uses Raymer's straight-wing approximation:
  e = 1.78 * (1 - 0.045 AR^0.68) - 0.64    (AR > 3, Raymer Eq. 12.49)
With a small sweep correction cos(Lambda)^0.15.

NOTE: Raymer's e is a "wing alone" estimate. For complete configurations
with bodies, tails, and control surfaces, the EFFECTIVE drag-due-to-lift
slope is typically 15-25 percent higher than 1/(pi*AR*e_Raymer). The
extra contribution belongs in geometry.k_extra so it is named and
sourced rather than hidden inside a fudged e.

References:
  - Raymer, D.P., "Aircraft Design: A Conceptual Approach", 6th ed., AIAA,
    Chapter 12 (drag polar) and Eq. 12.49 (Oswald e).
  - Shevell, R.S., "Fundamentals of Flight", 2nd ed., Chapter 11
    (component drag build-up).
  - Hoerner, S.F., "Fluid-Dynamic Drag", 1965 (form factors).
"""
from __future__ import annotations

from dataclasses import dataclass
import math

from cruiser.atmosphere import ISA
from cruiser.geometry import Geometry, Component


# Cited assumptions; users may override at call-site if they have reason.
# Lewis-Postol (1992) Note 2 of Appendix A use 10 percent for misc drag
# (inlet, interference, trim, control surfaces, antennas).
DEFAULT_MISC_FRACTION = 0.10


@dataclass
class DragPolar:
    CDp: float                  # total parasite drag coefficient
    k: float                    # total drag-due-to-lift = k_induced + k_extra
    k_induced: float            # 1 / (pi * AR * e)
    k_extra: float              # geometry.k_extra (trim, upwash, etc.)
    AR: float
    e: float                    # Raymer Oswald efficiency, wing-alone
    S_ref: float
    components_CDp: dict        # per-component parasite drag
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
        return (f"DragPolar(CDp={self.CDp:.4f}, k={self.k:.4f} "
                f"[induced={self.k_induced:.4f}, extra={self.k_extra:.4f}], "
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
    misc_fraction: float | None = None,
    inlet_loss: float = 0.0,
) -> DragPolar:
    """Build a drag polar at a given Mach and altitude.

    Parameters
    ----------
    misc_fraction : added to summed-component C_Dp to cover interference,
        trim drag, control-surface drag, and antennas. Default
        DEFAULT_MISC_FRACTION = 0.10 (Lewis-Postol 1992 Note 2).
    inlet_loss : additive C_Dp increment (referenced to S_ref) for inlet
        spillage, plume effects, or other documented protrusions.

    The drag-due-to-lift coefficient is
        k = 1/(pi*AR*e_Raymer) + geom.k_extra
    where geom.k_extra is the named, sourced contribution from trim drag,
    body-upwash and other CL^2 terms not in pure wing induced drag.
    """
    if misc_fraction is None:
        misc_fraction = DEFAULT_MISC_FRACTION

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
    e = _oswald_e(geom.AR, geom.sweep)
    k_induced = 1.0 / (math.pi * geom.AR * e)
    k = k_induced + geom.k_extra
    return DragPolar(
        CDp=CDp, k=k, k_induced=k_induced, k_extra=geom.k_extra,
        AR=geom.AR, e=e, S_ref=geom.S_ref,
        components_CDp=parts, M=M, h=h,
    )
