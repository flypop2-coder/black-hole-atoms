# SPDX-License-Identifier: Apache-2.0
"""Optional SciPy check with log roots & direct quadrature. Never used to fit data."""
from __future__ import annotations

import argparse
from decimal import Decimal as D
from math import exp, sqrt, pi, log
from random import Random

from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

from core import C, HBAR, KB, YEAR, OM
import constraints
import clocks
import field
from exchange import Layer
from history import Scenario

c,h,k,yr,om=map(float,(C,HBAR,KB,YEAR,OM))


def residual(a,b):
    a,b=float(a),float(b)
    return abs(a-b)/max(abs(a),abs(b),1e-300)


def calc(t,f=1.0):
    old,new=t.hole.world,t.new
    go,gn,hl=map(float,(old.g,new.g,old.h_vac))
    weight=float(t.hole.mass*t.load)
    unit,sigma=map(float,(t.marker.mass,t.sigma))
    vac=3*hl*hl*c*c/(8*pi*go)
    # Solve matching of the trace and energy using cell densities.
    w=unit*gn*f/(3*weight*go)
    def values(e):
        n=(2*pi*pi/45)*float(t.gs)*(e/(h*c))**3/sigma
        rho=pi*pi/30*float(t.gr*(1+t.extra))*e**4/(h*c)**3
        dust=n*unit*c*c
        old_d=n*w**3*weight*c*c
        old_field=(1-f)*dust*w*w*gn/go
        return n,rho,dust,old_d,old_field
    def error(s):
        n,rho,d,do,fo=values(exp(s))
        return log((rho+d)*gn*w*w)-log((vac+do+fo)*go)
    e=exp(brentq(error,-40,60,xtol=1e-14))
    n,rho,d,do,fo=values(e)
    def integrand(z):
        return z/sqrt(8*pi*go*(vac+do*z**3+fo*z)/(3*c*c*w*w))
    age=quad(integrand,0,1,epsabs=0,epsrel=2e-13)[0]
    matter_now=3*hl*hl*om/(8*pi*go*(1-om))
    a=(matter_now/(weight*n*w**3))**(1/3)
    present=float(old.cmb)
    photon=pi*pi/15*(k*present/a)**4/(h*c)**3
    ratio=go*photon/(w*w*gn*float(new.vacuum))
    # Reconstruct the age by integrating d ln(a)/H. Omitted a < exp(-70)
    # contributes < 10^-44 of 1/H_vac in the specified matter background.
    old_age=quad(lambda l:1/sqrt(1+om/(1-om)*exp(-3*l)),-70,log(a),
                 epsabs=0,epsrel=2e-13)[0]/(yr*hl)
    return e/k,age,ratio,old_age,present/a


def exchange_ode():
    """Dimensionless old energy equations in log(a), including elapsed time."""
    peak=0
    for start,stop in ((2,10),(2,100),(2,10000),(100,10000)):
        for d in (D(1),D(2),D(10)):
            pair=Scenario(q=1-1/d).link(0)
            layer=Layer(pair,D(start),D(stop))
            x=layer.solve()
            old=pair.hole.world
            rho,_,u0=constraints.old_inventory(old)
            a,b=log(start),log(stop)
            ud,uv=float(u0/(rho*C*C)),float(u0/old.vacuum)
            dv=float(rho*C*C/old.vacuum)
            init=quad(lambda l:1/sqrt(1+dv*exp(-3*l)+uv*exp(-4*l)),0,a)[0]
            beta=float(x["beta"])

            def ode(l,state):
                # g=ln(u/u0); m=ln(d/d0); tau=H_vac*(t-t0).
                g,m,_=state
                return [-4-beta,-3+beta*ud*exp(g-m),1/sqrt(1+dv*exp(m)+uv*exp(g))]
            y=solve_ivp(ode,(a,b),[-4*a,-3*a,init],method="DOP853",
                        rtol=2e-13,atol=3e-15,max_step=(b-a)/80)
            if not y.success:
                raise ArithmeticError(y.message)
            g,m,tau=y.y[:,-1]
            mu,ph=exp(m+3*b),exp(g+4*b)
            t_end=log(float(x["number_scale"]))
            tau+=quad(lambda l:1/sqrt(1+dv*mu*exp(-3*l)+uv*ph*exp(-4*l)),b,t_end)[0]
            elapsed=tau/(float(old.h_vac)*yr)
            if not float(x["elapsed_low_yr"])<elapsed<float(x["elapsed_high_yr"]):
                raise ArithmeticError("clock interval")
            peak=max(peak,residual(mu,1+float(x["mass_gain_ratio"])),
                     residual(ph,float(x["survival"])),
                     abs(float(x["initial_vacuum_ratio"])*ph/mu**(4/3)-1))
            if (start,stop,d)==(2,100,2):
                print("exchange reference interval, years:",format(elapsed,".12g"))
    print("12 exchange histories; peak relative residual:",format(peak,".4g"))
    if peak>=2e-10:
        raise ArithmeticError("exchange integration")


def run(count):
    rng=Random(629112)
    errors={}
    def add(key,x,y):
        errors[key]=max(errors.get(key,0),residual(x,y))
    for j in range(count):
        sc=Scenario(mass=D(10)**rng.randint(13,31),q=D(rng.randrange(990))/1000,
                    step=D(rng.randrange(20,500))/100,
                    spin=D(rng.randrange(-999,1000))/1000,
                    extra=D(rng.randrange(35))/1000,helium=D(rng.randrange(101))/100)
        t=sc.link(rng.randint(-3,1))
        f=D(rng.randint(1,1000))/1000
        a,b,ratio,age,_=calc(t)
        x=t.evaluate()
        link=constraints.overlap(t)
        add("thermal",a,x["exit_K"])
        add("hot_clock",b,x["exit_age_s"])
        add("vacuum",ratio,link["vacuum_ratio"])
        add("late_clock",age,link["sample_age_yr"])
        y=field.external(t,f)
        aa,bb,rr,_,_=calc(t,float(f))
        add("field_T",aa,y["exit_K"])
        add("field_time",bb,y["age_s"])
        add("field_ratio",rr,y["radiation_vacuum_ratio"])
        if j%10==0:
            from dataclasses import replace
            def eq(z):
                trial=replace(t,hole=replace(t.hole,mass=D(str(exp(z)))))
                return log(float(trial.hole.scales()["hawking_K"])/calc(trial)[4])
            cross=exp(brentq(eq,log(1e15),log(1e42),xtol=1e-12))
            add("thermal_crossing",cross,clocks.equal_radiation_mass(t))
    print(count,"random links; maximum relative differences")
    for key,error in sorted(errors.items()):
        print(f"{key:20s} {error:.4g}")
    if max(errors.values())>=3e-11:
        raise ArithmeticError("independent check failed")
    exchange_ode()


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--count",type=int,default=1000)
    n=p.parse_args().count
    if n<1:
        p.error("positive count required")
    run(n)
