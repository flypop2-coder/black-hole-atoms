# SPDX-License-Identifier: Apache-2.0
"""Adjacent and ancestral generations in an explicitly specified convention."""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from decimal import Decimal as D
import json

from core import (C, H, HBAR, GEV, KB, EV, HERE, MREF, H0, ONE, ZERO, GF,
                  Y, GRE, Transfer, Hole, precise, positive, mixture, late_times)
from memory import total, relative
from constraints import (horizon_to_hydrogen, overlap, thermal_transfer, vacuum_step,
                         common_survival_bound, entropy_tests, opacity)

ALPHA_S = D(".1180")


@precise
def constants(scale=ONE):
    """A set of benchmarks, not universal constants determined by the hypothesis."""
    w = HERE.scaled(scale)
    m_pl = w.planck_mass
    return dict(c_m_s=C,h_J_s=H,hbar_J_s=HBAR,kB_J_K=KB,e_C=EV,
                G_SI=w.g,me_kg=w.electron,mp_kg=w.proton,mH_kg=w.m_h,
                fine_structure=w.alpha,alpha_s_at_corresponding_Z=ALPHA_S,
                GF_over_hbar_c_cubed_per_GeV2=GF*scale**2,
                GF_times_mp2=GF*(w.proton*C**2*scale/GEV)**2,
                mp_over_me=w.proton/w.electron,alpha_G=w.alpha_gravity,
                bohr_m=w.bohr,rydberg_eV=w.alpha**2*w.electron*C**2/(2*EV),
                planck_length_m=w.planck_time*C,planck_time_s=w.planck_time,
                planck_mass_kg=m_pl,planck_temperature_K=m_pl*C**2/KB,
                planck_density_kg_m3=m_pl/(C*w.planck_time)**3,
                H0_per_s=H0/scale,Hvac_per_s=w.h_vac,reference_cmb_K=w.cmb,
                vacuum_in_planck_units=w.vacuum*HBAR*w.g**2/C**7)


@dataclass(frozen=True)
class Scenario:
    # The mass is for a hole in generation zero. A hole in n seeds n+1.
    mass: D = MREF
    spin: D = ZERO
    q: D = D(".5")
    depth: int | None = None
    step: D = ONE
    extra: D = ZERO
    helium: D = Y
    gr: D = GRE
    gs: D = GRE

    def __post_init__(self):
        positive(self.mass,self.step,self.gr,self.gs)
        if not self.spin.is_finite() or abs(self.spin)>1:
            raise ValueError("invalid spin")
        total(self.q,self.depth)
        if not self.extra.is_finite() or self.extra<0:
            raise ValueError("extra radiation must be nonnegative")
        mixture(HERE,self.helium)

    @precise
    def link(self,index):
        """All n -> n+1 pairs use the same normalized mass and retention rule."""
        if type(index) is not int:
            raise ValueError("integer generation required")
        s = self.step**index
        new = HERE.scaled(s*self.step)
        hole = Hole(self.mass/s,self.spin,HERE.scaled(s))
        return Transfer(hole,new,mixture(new,self.helium),total(self.q,self.depth),
                        self.extra,self.gr,self.gs)

    @precise
    def row(self,index):
        """One generation n: its hot epoch comes from n-1, its own hole seeds n+1."""
        incoming = self.link(index-1)
        outgoing = self.link(index)
        hot = incoming.evaluate()
        leave = outgoing.evaluate()
        w = outgoing.hole.world
        s = self.step**index
        match = overlap(outgoing)
        atom = horizon_to_hydrogen(incoming)
        return dict(generation=index,length_scale=s,step=self.step,
                    retention=self.q,depth="inf" if self.depth is None else self.depth,
                    third_share=relative(self.q,3,self.depth),
                    **constants(s),**late_times(w),
                    incoming_primary_kg=incoming.hole.mass,
                    **{k:hot[k] for k in ("load","marker_mass_kg","baryons_per_unit",
                                          "entropy_per_unit_kB","omega","exit_K","exit_GeV",
                                          "exit_age_s","exit_H_per_s","exit_T_over_planck",
                                          "units_per_hubble_ball","new_spacing_m",
                                          "radius_projected_m","projected_over_planck")},
                    H_projection_m=atom["projection_m"],
                    H_bohr_over_projection=atom["bohr_over_projection"],
                    self_primary_kg=outgoing.hole.mass,spin=self.spin,**outgoing.hole.scales(),
                    outgoing_old_wave_K=leave["old_matched_wave_K"],
                    outgoing_spacing_m=leave["old_spacing_m"],
                    **{k:match[k] for k in ("sample_expansion","sample_age_yr",
                                            "from_reference_yr","sample_photon_K",
                                            "required_age_from_photons_yr","vacuum_ratio",
                                            "photon_survival_upper")},
                    **opacity(outgoing),whole_proper_duration_yr="inf")


def parse_depth(value):
    return None if value.lower()=="inf" else int(value)


def strings(obj,digits=11):
    if isinstance(obj,D):
        return "0" if obj==0 else format(obj,f".{digits}E")
    if isinstance(obj,dict):
        return {k:strings(v,digits) for k,v in obj.items()}
    if isinstance(obj,list):
        return [strings(v,digits) for v in obj]
    return obj


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mass",type=D,default=MREF,help="reference primary hole in kg")
    p.add_argument("--spin",type=D,default=ZERO)
    p.add_argument("--q",type=D,default=D(".5"))
    p.add_argument("--depth",type=parse_depth,default=None,help="positive integer, or inf")
    p.add_argument("--step",type=D,default=ONE,help="length multiplier per generation")
    p.add_argument("--extra",type=D,default=ZERO,help="extra radiation / visible at exit")
    p.add_argument("--helium",type=D,default=Y,help="helium share by baryon count")
    p.add_argument("--g",type=D,default=GRE,help="common g_rho and g_s")
    p.add_argument("--index",type=int,nargs="+",default=[-3,-2,-1,0,1])
    p.add_argument("--digits",type=int,default=11,help="digits after the decimal (0..55)")
    args = p.parse_args()
    try:
        if not 0<=args.digits<=55 or any(abs(n)>1000 for n in args.index):
            raise ValueError("invalid display precision or generation")
        sc = Scenario(args.mass,args.spin,args.q,args.depth,args.step,
                      args.extra,args.helium,args.g,args.g)
        rows = [sc.row(i) for i in args.index]
        t = sc.link(0)
        result = dict(condition="scenario only; ages are not observed; see generations/README.md",
                      generations=rows,outgoing_tests={
                          "source":thermal_transfer(t),"entropy":entropy_tests(t),
                          "vacuum":vacuum_step(t),"shared_q":common_survival_bound(t)})
        print(json.dumps(strings(result,args.digits),indent=2,allow_nan=False))
    except (ArithmeticError,ValueError) as err:
        p.error(str(err))


if __name__=="__main__":
    main()
