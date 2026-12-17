# SPDX-License-Identifier: Apache-2.0
"""A conservative transfer of old photons to a distinct cold component.

Fix the outgoing marker budget, turn on Gamma = beta H for a finite interval,
then turn it off *before* the slice where the previous reciprocal match is
used. This is an inverse problem, not a measured interaction or a mechanism
for turning off the ordinary Hawking source. All quantities use SI.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass, replace
from decimal import Decimal as D
import json

from core import (C, KB, YEAR, ONE, ZERO, Transfer, precise, positive)
from constraints import old_inventory, overlap, hawking_source
from history import Scenario, strings


@precise
def minus_expm1(x):
    """Return 1-exp(-x) without subtracting close numbers."""
    if not x.is_finite() or x<0:
        raise ValueError("nonnegative finite exposure required")
    if x>=D("1e-10"):
        return ONE-(-x).exp()
    # A decimal Taylor recurrence for a vanishing exposure.
    term,part=x,x
    for n in range(2,15):
        term *= -x/n
        part += term
    return part


@precise
def fraction(beta,length):
    """Comoving mass gain / available initial photon mass-equivalent."""
    if not beta.is_finite() or not length.is_finite() or min(beta,length)<0:
        raise ValueError("positive or zero inputs required")
    return beta/(1+beta)*minus_expm1((1+beta)*length)


@precise
def clock_interval(a0,a1,matter_over_vacuum,hl):
    """Time in years with H^2=hl^2*(1+matter_over_vacuum/a^3)."""
    positive(a0,a1,matter_over_vacuum,hl)
    if a1<a0:
        raise ValueError("backward interval")
    def value(a):
        x=(a**3/matter_over_vacuum).sqrt()
        return (x+(1+x*x).sqrt()).ln()
    return 2*(value(a1)-value(a0))/(3*hl*YEAR)


@precise
def transfer_rate(vac_ratio,epsilon,length):
    """Unique nonnegative beta such that remapped radiation gives the target vacuum."""
    positive(vac_ratio,epsilon,length)
    if vac_ratio<1:
        raise ValueError("absorption cannot raise a photon deficit")
    if vac_ratio==1:
        return ZERO
    target=vac_ratio.ln()
    lo,hi=ZERO,target/length
    for _ in range(250):
        guess=(lo+hi)/2
        moved=epsilon*fraction(guess,length)
        value=length*guess+4*(1+moved).ln()/3
        if value>target:
            hi=guess
        else:
            lo=guess
        if hi-lo<=D("1e-68")*hi:
            return (lo+hi)/2
    raise ArithmeticError("rate not bracketed to requested precision")


@precise
def emission_bound(t=Transfer(),temperature_limit=ONE,span=D(".5")):
    """Global, necessary power bound for fixed thermal and vacuum inputs.

    span is (a_end - a_start)/a_sample, before the final source-free interval.
    Require H<=H(1) and P_esc >= f P_bb(M_sample) over that span. The primary
    number remains fixed. Maximizing Q_allowed/P_bb occurs at C=1 and the
    highest allowed temperature; see exchange.md for the monotonicity proof.
    """
    positive(temperature_limit,span)
    if temperature_limit>1 or span>=1 or t.hole.spin:
        raise ValueError("choose a sub-Planckian ceiling, zero spin and a fractional span")
    old=t.hole.world
    unit_load=replace(t,load=ONE)
    theta=temperature_limit*t.new.planck_mass*C*C
    mass=unit_load.mass_for_energy(theta)
    high=replace(unit_load,hole=replace(t.hole,mass=mass))
    power=hawking_source(high)
    duration=power["allowed_by_vacuum_J"]/power["schwarz_power_W"]
    rho0,_,u0=old_inventory(old)
    h1=old.h_vac*(1+(rho0*C*C+u0)/old.vacuum).sqrt()
    return dict(temperature_fraction=temperature_limit,span=span,critical_mass_kg=mass,
                time_upper_s=duration,power_fraction_upper=h1*duration/span)


@dataclass(frozen=True)
class Layer:
    pair: Transfer=Transfer(load=D(2))
    start: D=D(2)
    stop: D=D(100)

    def __post_init__(self):
        positive(self.start,self.stop)
        if self.start<1 or self.start>=self.stop:
            raise ValueError("require 1 <= start < stop")
        if self.pair.hole.spin!=0:
            raise ValueError("the power benchmark here is for zero spin")

    @precise
    def state(self,a,beta):
        """Old energy densities before, during, or after absorption."""
        positive(a)
        if a<1 or not beta.is_finite() or beta<0:
            raise ValueError("need a>=1 and beta>=0")
        world=self.pair.hole.world
        d0,_,u0=old_inventory(world)
        length=(max(self.start,min(a,self.stop))/self.start).ln()
        gain=u0/self.start*fraction(beta,length)
        d=(d0*C**2+gain)/a**3
        u=u0*(-beta*length).exp()/a**4
        h=world.h_vac*(1+(d+u)/world.vacuum).sqrt()
        return dict(dust=d,photons=u,H=h,temperature_eq=world.cmb*(-beta*length/4).exp()/a)

    @precise
    def solve(self):
        """Sufficient fit for the two background amplitudes. No subsequent emission."""
        t=self.pair
        old=t.hole.world
        d0,_,u0=old_inventory(old)
        d0*=C**2
        reference=overlap(t)
        pre=reference["sample_expansion"]
        v=reference["vacuum_ratio"]
        length=(self.stop/self.start).ln()
        eps=u0/(d0*self.start)
        beta=transfer_rate(v,eps,length)
        delta=eps*fraction(beta,length)
        tau=beta*length
        surv=(-tau).exp()
        sample=pre*(1+delta)**(ONE/3)
        if sample<=self.stop:
            raise ValueError("conversion must finish before the number slice")
        required=reference["required_expansion_from_photons"]*surv.sqrt().sqrt()
        state=self.state(sample,beta)
        gamma=old.g/t.new.g
        n0=d0*(1+delta)/(t.load*t.hole.mass*C*C)
        new=t.evaluate()
        check=state["photons"]*gamma/(t.new.vacuum*t.omega**2)
        # After a=1 the dust+light comoving energy decreases monotonically
        # and lies between d0 and d0+u0. These give rigorous brackets.
        low=clock_interval(ONE,sample,(d0+u0)/old.vacuum,old.h_vac)
        high=clock_interval(ONE,sample,d0/old.vacuum,old.h_vac)
        final=self.state(self.stop,beta)
        th=t.hole.scales()["hawking_K"]
        # Entropy assumes a thermal photon distribution throughout, not grey dilution.
        loss=4*u0*minus_expm1(3*tau/4)/(3*KB*old.cmb*n0)
        limits=hawking_source(t)
        qmax=limits["allowed_by_vacuum_J"]
        power=limits["schwarz_power_W"]
        # If emitting after shutoff, the integrated emission has this lower
        # bound when H(a)<=H(stop), no sinks and P>=f*P_bb. It alone must fit.
        wave_floor=power*(1-self.stop/sample)/final["H"]
        return dict(start=self.start,stop=self.stop,log_interval=length,load=t.load,
                    M_kg=t.hole.mass,hot_K=new["exit_K"],heat_age_s=new["exit_age_s"],
                    initial_vacuum_ratio=v,epsilon=eps,beta=beta,depth=tau,
                    depth_min_any_history=max(ZERO,v.ln()-4*(1+eps).ln()/3),
                    depth_max_any_history=v.ln(),survival=surv,
                    mass_gain_ratio=delta,mass_per_marker_from_light_kg=delta*d0/(C*C*n0),
                    initial_count_per_m3=n0,number_scale=sample,photon_scale=required,
                    ratio_after=check,elapsed_low_yr=low,elapsed_high_yr=high,
                    sample_energy_T_K=state["temperature_eq"],end_energy_T_K=final["temperature_eq"],
                    dust_J_m3=state["dust"],light_J_m3=state["photons"],
                    H_ambient_sample_per_s=state["H"],
                    thermal_entropy_per_marker_kB=loss,hawking_K=th,
                    passive_thermal_min_fraction=(self.stop*th/old.cmb)**4,
                    allowed_per_marker_J=qmax,emission_floor_per_marker_J=wave_floor,
                    emission_fraction_ceiling=qmax/wave_floor,
                    steady_rate_time_s=qmax/power)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--start",type=D,default=D(2))
    p.add_argument("--stop",type=D,default=D(100))
    p.add_argument("--mass",type=D,default=D("1e26"))
    p.add_argument("--q",type=D,default=D(".5"))
    p.add_argument("--step",type=D,default=ONE)
    p.add_argument("--old-index",type=int,default=0)
    args=p.parse_args()
    try:
        t=Scenario(mass=args.mass,q=args.q,step=args.step).link(args.old_index)
        solved=Layer(t,args.start,args.stop).solve()
        solved["uniform_bound"]=emission_bound(t)
        print(json.dumps(strings(solved,14),indent=2))
    except (ValueError,ArithmeticError) as err:
        p.error(str(err))


if __name__=="__main__":
    main()
