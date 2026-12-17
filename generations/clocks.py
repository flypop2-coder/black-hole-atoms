# SPDX-License-Identifier: Apache-2.0
"""Independent proposals for selecting one mass, and two horizons in one metric."""
from __future__ import annotations

from dataclasses import replace
from decimal import Decimal as D

from core import (C, HBAR, PI, KB, YEAR, MSUN, ZERO, ONE, HERE, Hole, Transfer,
                  elapsed_flat, positive, precise)
from constraints import (old_inventory, overlap, hole_thresholds, expansion_limits)


@precise
def static_pair(mass,world=HERE):
    """Static Schwarzschild-de Sitter horizons, same Killing-time normalization.

    Use x=(H_vac/c)*r. For accurate small black holes, solve the small root
    first and recover the other by factoring the cubic. No rotation or charge.
    """
    positive(mass)
    eps = world.g*mass*world.h_vac/C**3
    if eps>=1/(3*D(3).sqrt()):
        raise ValueError("two distinct positive horizons required")
    x = 2*eps
    for _ in range(180):
        step = ((x-x**3)-2*eps)/(1-3*x*x)
        x -= step
        if abs(step)<=D("1e-70")*x:
            break
    else:
        raise ArithmeticError("degenerate horizon or root did not converge")
    y = ((4-3*x*x).sqrt()-x)/2
    t = world.horizon_temperature
    return dict(black_r_m=C*x/world.h_vac,cosmic_r_m=C*y/world.h_vac,
                black_K=t*(1/x-3*x)/2,cosmic_K=t*(3*y-1/y)/2,
                x=x,y=y,gap_over_vacuum_T=(x+y)*(y-x)**2/(2*x*y))


@precise
def equal_radiation_mass(t=Transfer()):
    """M such that redshifted background and the isolated hole have equal T
    at the slice implied by the number constraint. This is an additional rule.
    """
    w = t.hole.world
    if abs(t.hole.spin)==1:
        raise ValueError("positive temperature requires a nonextremal primary")
    rho0 = old_inventory(w)[0]
    temp_kg = replace(t.hole,mass=ONE).scales()["hawking_K"]
    # Number conservation gives a = A M^(2/3) / theta. Temperature equality
    # gives a = T_0 M / temp_kg. Thus theta = k M^(-1/3).
    a,b,d,norm = t.terms()
    k = (rho0/(norm*t.load))**(ONE/3)*HBAR*C*temp_kg/(t.omega*t.hole.mass*w.cmb)
    # u=M^(1/3) solves (d/Mref^2)u^10 = a k^4 + b k^3 u, with one positive root.
    scale = (a*k**4*t.hole.mass**2/d)**D(".1")
    p = b*scale/(a*k)
    x = max(ONE,(1+p)**(ONE/9))
    for _ in range(48):
        step = (x**10-1-p*x)/(10*x**9-p)
        x -= step
        if abs(step)<D("1e-67")*x:
            return (scale*x)**3
    raise ArithmeticError("temperature crossing did not converge")


@precise
def cold_clock(t=Transfer()):
    hole = t.hole
    w = hole.world
    temp = hole.scales()["hawking_K"]
    if temp==0:
        raise ValueError("no finite free-photon equality for strictly zero T")
    age = elapsed_flat(w.cmb/temp,hl=w.h_vac)
    ref = elapsed_flat(ONE,hl=w.h_vac)
    return dict(scale_at_equal=w.cmb/temp,age_at_equal_yr=age/YEAR,
                wait_for_equal_yr=(age-ref)/YEAR)


@precise
def choices(t=Transfer()):
    w = t.hole.world
    limits = expansion_limits(t)
    values = {"reference":t.hole.mass,
              "evap_efold":hole_thresholds(w)["lifetime_one_efold_kg"],
              "one_per_H":limits["one_per_hubble_primary_kg"],
              "tensor_threshold":limits["tensor_primary_upper_kg"],
              "nominal_solar":(MSUN/HERE.proton)*w.proton,
              "cold_equal":equal_radiation_mass(t)}
    for label,m in values.items():
        tt = replace(t,hole=replace(t.hole,mass=m))
        link = tt.evaluate()
        bg = overlap(tt)
        yield dict(condition=label,load=tt.load,mass_kg=m,nominal_solar_ratio=m/w.proton*HERE.proton/MSUN,
                   **{k:tt.hole.scales()[k] for k in ("radius_area_m","hawking_K","schwarz_evap_ref_yr")},
                   **{k:link[k] for k in ("exit_K","exit_age_s","exit_GeV","units_per_hubble_ball",
                                           "exit_T_over_planck")},
                   **{k:bg[k] for k in ("sample_age_yr","sample_photon_K","vacuum_ratio")},
                   radiation_equal_yr=cold_clock(tt)["age_at_equal_yr"])


if __name__=="__main__":
    for load in (ONE,D(2)):
        for row in choices(Transfer(load=load)):
            print(" ".join(v if isinstance(v,str) else format(v,".6E") for v in row.values()))
