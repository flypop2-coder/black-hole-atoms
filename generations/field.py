# SPDX-License-Identifier: Apache-2.0
"""Optional old field with w=-2/3. A background source, not inside the horizon."""
from __future__ import annotations

from decimal import Decimal as D
from math import comb

from core import (C, PI, HBAR, KB, YEAR, ZERO, ONE, Transfer,
                  thermal_root, precise)
from constraints import hole_thresholds, horizon_to_hydrogen, old_inventory


@precise
def power_law(u):
    """M_eff per conserved object proportional to a_old^u."""
    if not u.is_finite() or u>=3:
        raise ValueError("positive trace branch needs u < 3")
    return dict(w_old=-u/3,w_new=(u-2)/3,trace_factor=3-u,
                trace_mass_power=2-u,size_factor=3/(3-u))


@precise
def literal_growth(t=Transfer(),u=D(2)):
    """Time upper bound if that growth is imposed on a Schwarzschild mass."""
    b = t.hole
    if not u.is_finite() or u<=0 or b.spin!=0:
        raise ValueError("use a positive power and zero spin for this comparison")
    max_mass = hole_thresholds(b.world)["nariai_kg"]
    if b.mass>=max_mass:
        raise ValueError("no distinct Schwarzschild-de Sitter horizons")
    efolds = (max_mass/b.mass).ln()/u
    return dict(efold_limit=efolds,years_upper=efolds/(b.world.h_vac*YEAR),
                required_three_minus_u_for_H=3/horizon_to_hydrogen(t)["bohr_over_projection"])


@precise
def field_age_integral(r,f):
    """Integral of z/[1+r*(2f/3+(1-f)z+fz^3/3)]^1/2. Exact moments."""
    if not f.is_finite() or not r.is_finite() or not ZERO<=f<=ONE or not ZERO<=r<=D(".01"):
        raise ValueError("positive radiation dominated branch required")
    a,b,d = 2*f/3,1-f,f/3
    def term(x,n):
        return x**n if n else ONE
    total,coefficient = ZERO,ONE
    for i in range(50):
        moment = ZERO
        for l in range(i+1):
            for j in range(i-l+1):
                weight = comb(i,l)*comb(i-l,j)
                moment += weight*term(d,l)*term(b,j)*term(a,i-j-l)/(2+3*l+j)
        total += coefficient*moment
        coefficient *= -r*(2*i+1)/(2*i+2)
        if abs(coefficient)<D("1e-73"):
            return total
    raise ArithmeticError("moment series failed")


@precise
def external(t=Transfer(),f=D(".5")):
    """f of the final trace comes from cold dust, the rest from the w=-2/3 field.

    The field is separate from all primary and relic black holes. Its coefficient
    is fixed here by desired f, not derived. No need to alter black hole masses.
    """
    if not f.is_finite() or not ZERO<f<=ONE:
        raise ValueError("nonzero cold share in (0, 1] required")
    a,b,d,norm = t.terms()
    theta = thermal_root(a,f*b,d/f**2)
    gamma = t.hole.world.g/t.new.g
    om = f*t.omega
    radiation = a*theta**4/(HBAR*C)**3
    n = norm*(theta/(HBAR*C))**3
    rho = t.marker.mass*n*C**2
    r = rho/radiation
    h_rad = (8*PI*t.new.g*radiation/(3*C*C)).sqrt()
    age = field_age_integral(r,f)/h_rad
    n_old = n*om**3
    dust = t.load*t.hole.mass*C**2*n_old
    field = (1-f)*rho*om**2/gamma
    old = t.hole.world
    rho0,_,u0 = old_inventory(old)
    expansion = (rho0/(t.load*t.hole.mass*n_old))**(ONE/3)
    vac_ratio = gamma*u0/(expansion**4*om**2*t.new.vacuum)
    return dict(cold_share=f,omega=om,exit_K=theta/KB,age_s=age,
                radiation_J_m3=radiation,matter_J_m3=rho,
                old_cold_J_m3=dust,old_field_J_m3=field,
                old_field_to_cold=field/dust,
                field_today_over_matter=field*expansion/(rho0*C**2),
                projected_H_m=f*horizon_to_hydrogen(t)["projection_m"],
                radiation_vacuum_ratio=vac_ratio,
                exit_over_planck=theta/(t.new.planck_mass*C**2))


if __name__=="__main__":
    for f in map(D,("1",".5",".1",".01",".0001")):
        print(*(format(v,".6E") for v in external(f=f).values()))
