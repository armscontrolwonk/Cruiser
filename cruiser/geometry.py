"""Geometry archetypes for cruise missiles.

Each class exposes the geometric quantities the drag-polar builder needs:
  - S_ref:        reference area (wing planform, or projected planform for
                  lifting bodies) [m^2]
  - components:   list of Component dicts with wetted area, characteristic
                  length, form-factor inputs.
  - AR:           aspect ratio (lifting-surface)
  - sweep:        quarter-chord sweep [rad]
  - volume_internal: usable internal volume for fuel sizing [m^3] (optional)
  - k_extra:      additional drag-due-to-lift coefficient (added to
                  k_induced = 1/(pi*AR*e) by aero.build_drag_polar).
                  Captures trim drag, body-upwash, and control-surface
                  CL^2 terms not represented by Oswald efficiency alone.
                  Default 0; reference configs may set a non-zero value
                  calibrated to a published polar.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal
import math

from cruiser.units import to_meters


# ---------------------------------------------------------------------------
# Named module-level constants. These are configuration assumptions, not
# physical laws; each has a citation or rationale and can be overridden by
# the user.
# ---------------------------------------------------------------------------

# Usable internal volume fractions, by archetype. The complement is taken
# up by the warhead, engine, guidance, gas tanks, plumbing, structure, and
# unusable corners. Numbers from Raymer's "Aircraft Design: A Conceptual
# Approach" 6th ed., Table 19.1 (UAV/missile category) and Tomahawk
# mass-properties summaries (General Dynamics GDC-AUR-89-052).
DEFAULT_USABLE_VOLUME_FRACTION = {
    "wing_body":   0.45,
    "lifting_body": 0.42,
    "flying_wing":  0.35,
}

# Wing wetted-area factor. For thin airfoils, S_wet/S_planform ~ 2.03-2.07
# (Raymer Eq. 12.27, with thickness correction). We use 2.04.
WETTED_AREA_RATIO_WING = 2.04

# Fuselage wetted-area reduction from cylinder approximation (accounts for
# tapered nose and tail). Raymer Ch. 6 suggests 0.93-0.97 for cylindrical
# missile bodies.
FUSELAGE_WETTED_AREA_CYLINDER_FACTOR = 0.95


@dataclass
class Component:
    """One drag-contributing component."""
    name: str
    wetted_area: float          # m^2
    char_length: float          # m  (fuselage length, wing mean chord, ...)
    kind: Literal["body", "wing", "tail", "inlet"]
    t_over_c: float = 0.0       # for wing/tail
    fineness: float = 0.0       # L/D for body components
    x_over_c_max: float = 0.30  # location of max thickness for wing/tail
    sweep: float = 0.0          # rad, quarter-chord
    interference_Q: float = 1.0


@dataclass
class Geometry:
    S_ref: float
    AR: float
    sweep: float = 0.0          # rad
    components: list[Component] = field(default_factory=list)
    volume_internal: float | None = None  # m^3
    length: float | None = None
    diameter: float | None = None
    span: float | None = None
    # Additional CL^2-dependent drag coefficient (referenced to S_ref).
    # Captures trim, body-upwash, and control-surface induced drag not
    # included in the pure-wing 1/(pi*AR*e) term. Default 0 — set by
    # reference-config builders when calibrated to a published polar.
    k_extra: float = 0.0

    def total_wetted_area(self) -> float:
        return sum(c.wetted_area for c in self.components)


# ---------------------------------------------------------------------------
# Wing-body: Tomahawk class. Cylindrical fuselage + mid-mounted wing + cruciform
# tail. The fuselage carries no lift (S_ref = wing area).
# ---------------------------------------------------------------------------
class WingBody(Geometry):
    """Tomahawk-class wing-body. Cylindrical fuselage carries no lift;
    reference area is the wing planform."""

    def __init__(
        self,
        length, diameter, wing_span, wing_chord,
        wing_thickness_chord: float = 0.10,
        tail_wetted_area=None,
        tail_thickness_chord: float = 0.08,
        wing_sweep_deg: float = 0.0,
        fuselage_wetted_area=None,
        inlet_capture_area=None,
        usable_volume_fraction: float | None = None,
        k_extra: float = 0.0,
    ):
        L = to_meters(length)
        D = to_meters(diameter)
        b = to_meters(wing_span)
        c = to_meters(wing_chord)
        S_wing = b * c
        AR = b * b / S_wing
        sweep = math.radians(wing_sweep_deg)
        if usable_volume_fraction is None:
            usable_volume_fraction = DEFAULT_USABLE_VOLUME_FRACTION["wing_body"]

        # Fuselage wetted area: user-provided or estimated as a cylinder
        # corrected for tapered endcaps (Raymer Ch. 6).
        if fuselage_wetted_area is not None:
            S_wet_fuse = float(fuselage_wetted_area)
        else:
            S_wet_fuse = math.pi * D * L * FUSELAGE_WETTED_AREA_CYLINDER_FACTOR

        # Wing wetted area: WETTED_AREA_RATIO_WING * exposed planform.
        # "Exposed" planform excludes the part inside the fuselage.
        exposed_frac = max(0.0, (b - D) / b)
        S_wing_exposed = S_wing * exposed_frac
        S_wet_wing = WETTED_AREA_RATIO_WING * S_wing_exposed

        # Tail.
        if tail_wetted_area is None:
            # Typical sizing: tail wetted area ~ 0.75 * wing wetted area
            S_wet_tail = 0.75 * S_wet_wing
        else:
            S_wet_tail = float(tail_wetted_area)

        components = [
            Component(
                name="fuselage", wetted_area=S_wet_fuse, char_length=L,
                kind="body", fineness=L / D, interference_Q=1.0,
            ),
            Component(
                name="wing", wetted_area=S_wet_wing, char_length=c,
                kind="wing", t_over_c=wing_thickness_chord,
                x_over_c_max=0.30, sweep=sweep, interference_Q=1.0,
            ),
            Component(
                name="tail", wetted_area=S_wet_tail, char_length=c * 0.6,
                kind="tail", t_over_c=tail_thickness_chord,
                x_over_c_max=0.30, interference_Q=1.04,
            ),
        ]
        if inlet_capture_area is not None:
            A_inlet = float(inlet_capture_area)
            components.append(Component(
                name="inlet", wetted_area=2.0 * A_inlet, char_length=0.3,
                kind="inlet", fineness=2.0, interference_Q=1.0,
            ))

        volume_fuse = math.pi * (D / 2) ** 2 * L
        super().__init__(
            S_ref=S_wing, AR=AR, sweep=sweep, components=components,
            length=L, diameter=D, span=b,
            volume_internal=usable_volume_fraction * volume_fuse,
            k_extra=k_extra,
        )


# ---------------------------------------------------------------------------
# Lifting body: AGM-129 / JASSM. Chined fuselage generates additional lift
# so the effective S_ref combines wing + fuselage projected planform.
# ---------------------------------------------------------------------------
class LiftingBody(Geometry):
    """ACM-style lifting body. Chined fuselage adds lift area; effective
    S_ref combines wing planform and a fraction of the body planform."""

    def __init__(
        self,
        length, body_width, body_height, wing_span, wing_chord,
        wing_thickness_chord: float = 0.08,
        tail_wetted_area=None,
        wing_sweep_deg: float = 30.0,
        usable_volume_fraction: float | None = None,
        chine_lift_factor: float = 0.20,
        k_extra: float = 0.0,
    ):
        L = to_meters(length)
        W = to_meters(body_width)
        H = to_meters(body_height)
        b = to_meters(wing_span)
        c = to_meters(wing_chord)
        S_wing = b * c
        if usable_volume_fraction is None:
            usable_volume_fraction = DEFAULT_USABLE_VOLUME_FRACTION["lifting_body"]
        # Effective reference area: wing + fraction of body planform.
        # chine_lift_factor = fraction of body planform that contributes
        # usable lift at cruise CL. Range 0.15-0.30 for chined missile
        # fuselages per Raymer Ch. 12 (slender body theory). Defaults to
        # 0.20; user can override if a stronger or weaker chine is fitted.
        S_body_plan = L * W
        S_ref = S_wing + chine_lift_factor * S_body_plan
        # Effective span includes the body width.
        b_eff = b + 0.5 * W
        AR = b_eff * b_eff / S_ref
        sweep = math.radians(wing_sweep_deg)

        # Wetted areas. Cross section approximated as an ellipse with
        # semi-axes W/2 and H/2; perimeter via Ramanujan.
        a_e, b_e = W / 2, H / 2
        h_e = ((a_e - b_e) / (a_e + b_e)) ** 2
        perim = math.pi * (a_e + b_e) * (1 + 3 * h_e / (10 + math.sqrt(4 - 3 * h_e)))
        S_wet_body = perim * L * 0.95

        S_wet_wing = 2.03 * S_wing * max(0.0, (b - W) / b)
        S_wet_tail = float(tail_wetted_area) if tail_wetted_area is not None else 0.5 * S_wet_wing

        D_equiv = math.sqrt(W * H)  # for fineness
        components = [
            Component(
                name="body", wetted_area=S_wet_body, char_length=L,
                kind="body", fineness=L / D_equiv, interference_Q=1.02,
            ),
            Component(
                name="wing", wetted_area=S_wet_wing, char_length=c,
                kind="wing", t_over_c=wing_thickness_chord,
                x_over_c_max=0.35, sweep=sweep, interference_Q=1.0,
            ),
        ]
        if S_wet_tail > 0:
            components.append(Component(
                name="tail", wetted_area=S_wet_tail, char_length=c * 0.5,
                kind="tail", t_over_c=0.06, x_over_c_max=0.35,
                interference_Q=1.04,
            ))

        volume_body = math.pi * a_e * b_e * L
        super().__init__(
            S_ref=S_ref, AR=AR, sweep=sweep, components=components,
            length=L, diameter=D_equiv, span=b,
            volume_internal=usable_volume_fraction * volume_body,
            k_extra=k_extra,
        )


# ---------------------------------------------------------------------------
# Flying wing: tailless, single lifting surface, no separate fuselage.
# ---------------------------------------------------------------------------
class FlyingWing(Geometry):
    """Tailless flying wing — a single lifting surface, no fuselage."""

    def __init__(
        self,
        span, mean_chord, thickness_chord: float = 0.10,
        sweep_deg: float = 25.0,
        usable_volume_fraction: float | None = None,
        k_extra: float = 0.0,
    ):
        b = to_meters(span)
        c = to_meters(mean_chord)
        S = b * c
        AR = b * b / S
        sweep = math.radians(sweep_deg)
        if usable_volume_fraction is None:
            usable_volume_fraction = DEFAULT_USABLE_VOLUME_FRACTION["flying_wing"]
        # Wetted area: WETTED_AREA_RATIO_WING * planform, no fuselage exclusion.
        S_wet = WETTED_AREA_RATIO_WING * S

        components = [
            Component(
                name="wing", wetted_area=S_wet, char_length=c,
                kind="wing", t_over_c=thickness_chord, x_over_c_max=0.35,
                sweep=sweep, interference_Q=1.0,
            ),
        ]
        # Internal volume: t * c * b * fraction (filling-factor of an airfoil).
        vol_box = thickness_chord * c * S
        super().__init__(
            S_ref=S, AR=AR, sweep=sweep, components=components,
            length=c, diameter=thickness_chord * c, span=b,
            volume_internal=usable_volume_fraction * vol_box,
            k_extra=k_extra,
        )
