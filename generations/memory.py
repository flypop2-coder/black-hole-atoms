# SPDX-License-Identifier: Apache-2.0
"""Kernels for disjoint cold relics, alternating components, and signed memory.

A generation age of 1 denotes the immediate predecessor. These coefficients
are model inputs after dilution and rescaling. No age weights were measured.
"""
from __future__ import annotations

from decimal import Decimal as D, ROUND_CEILING
from fractions import Fraction as F

from core import ZERO, ONE, PI, GMEV, GRE, precise


def _ratio(q):
    if not isinstance(q,D) or not q.is_finite() or not ZERO<=q<=ONE:
        raise ValueError("retention between zero and one required")


def _depth(n):
    if type(n) is not int or n<1:
        raise ValueError("positive integer required")


@precise
def total(q,depth=None):
    """Mass per primary in units of M. None denotes an infinite sequence."""
    _ratio(q)
    if depth is not None:
        _depth(depth)
        if q==1:
            return D(depth)
        if depth==1 or not q:
            return ONE
        # Use pairwise sums for finite depths to avoid subtractive cancellation.
        result = ZERO
        block,power = ONE,q
        while depth:
            if depth%2:
                result = block+power*result
            block,power = (1+power)*block,power*power
            depth //= 2
        return result
    if q==1:
        raise ValueError("positive nondecaying deposits do not have a finite sum")
    return 1/(1-q)


@precise
def relative(q,age,depth=None):
    _depth(age)
    denom = total(q,depth)
    if depth is not None and age>depth:
        return ZERO
    return (ONE if age==1 else q**(age-1))/denom


@precise
def capture(q,target=D(".99")):
    """Fewest generations carrying at least target of the convergent sum."""
    _ratio(q)
    if q==1 or not target.is_finite() or not ZERO<target<ONE:
        raise ValueError("no such convergent share")
    if not q:
        return 1
    ans = max(1,int(((1-target).ln()/q.ln()).to_integral_value(rounding=ROUND_CEILING)))
    if ans>1 and q**(ans-1)<=1-target:
        ans -= 1
    if q**ans>1-target:
        ans += 1
    return ans


@precise
def constant_history(q):
    factor = total(q)
    return dict(load=factor,first=relative(q,1),second=relative(q,2),
                third=relative(q,3),third_and_older=q*q,older_than_third=q**3,
                count_99=capture(q),mean_age=factor,
                equivalent_independent_sources=(1+q)/(1-q))


@precise
def power_two_share(age):
    """A different convergent memory law, proportional to j^-2."""
    _depth(age)
    return 6/(PI*age)**2


@precise
def phase_power(q,cos_phi):
    """q is successive *power* ratio. A phase-locked amplitude decays as sqrt(q)."""
    _ratio(q)
    if q==1 or not cos_phi.is_finite() or abs(cos_phi)>ONE:
        raise ValueError("ordinary convergence required")
    root = q.sqrt()
    return 1/((1-root)**2+2*root*(1-cos_phi))


def two_step(a,b,source):
    """Stationary solution to x'=u+a*y, y'=v+b*x, in exact rational arithmetic."""
    if len(source)!=2:
        raise ValueError("two components required")
    a,b,u,v = map(F,(a,b,*source))
    if min(a,b,u,v)<0 or a*b>=1:
        raise ValueError("positive convergent pair required")
    return (u+a*v)/(1-a*b),(v+b*u)/(1-a*b)


@precise
def permanent_charge(initial,transfer):
    """Rearrange a fixed amount between two components, injecting no new amount."""
    left,right = initial
    if not transfer.is_finite() or not -right<=transfer<=left or min(left,right)<0:
        raise ValueError("invalid exchange")
    return left-transfer,right+transfer


@precise
def random_rms(q,corr=ZERO):
    """RMS of a signed linear response to unit-variance stationary innovations.

    Cov(source_i,source_j)=corr^|i-j|. Mean and variance of a positive
    mass are different and must not be inferred from this quantity.
    """
    _ratio(q)
    if not corr.is_finite() or abs(corr)>1 or q==1:
        raise ValueError("invalid or nonstationary response")
    return ((1+q*corr)/((1-q*q)*(1-q*corr))).sqrt()


@precise
def extra_neff_per_ratio(gr=GRE,gs=GRE):
    """One free radiation component, visible entropy conserved to neutrino decoupling."""
    if not all(x.is_finite() and x>0 for x in (gr,gs)):
        raise ValueError("positive degrees of freedom required")
    return 4*gr/7*(GMEV/gs)**(D(4)/3)


@precise
def radiation_test(q,x1=D(".01"),gr=GRE,gs=GRE,limit=D(".107"),depth=None):
    """x1 is one generation's extra/ordinary energy ratio at the chosen epoch."""
    if not x1.is_finite() or x1<0 or not limit.is_finite() or limit<=0:
        raise ValueError("bad radiation scale or limit")
    c = extra_neff_per_ratio(gr,gs)
    x = x1*total(q,depth)
    # A nonpositive critical q means even q=0 cannot meet the strict condition.
    return dict(ratio=x,delta=c*x,allowed=c*x<limit,ratio_limit=limit/c,
                q_limit_for_infinite=1-c*x1/limit)


@precise
def drift(index, q=D(".5"), pulse=-3, strength=D(".01")):
    """An illustrative change in ln(alpha) from one pulse, relative to n=0."""
    _ratio(q)
    if type(index) is not int or type(pulse) is not int or pulse>0 or not strength.is_finite():
        raise ValueError("invalid pulse")
    def value(n):
        return ZERO if n<pulse else ONE if n==pulse else q**(n-pulse)
    return (strength*(value(index)-value(0))).exp()


@precise
def survival(rate_over_h, exponent, efolds=None):
    """A rate Gamma/H = beta*a^-p, from a=1. efolds=None means infinite time."""
    if not rate_over_h.is_finite() or rate_over_h<0 or not exponent.is_finite():
        raise ValueError("invalid rate")
    if efolds is not None and (not efolds.is_finite() or efolds<0):
        raise ValueError("invalid duration")
    if rate_over_h==0 or efolds==0:
        return ONE
    if efolds is None:
        return ZERO if exponent<=0 else (-rate_over_h/exponent).exp()
    if not exponent:
        return (-rate_over_h*efolds).exp()
    x = -exponent*efolds
    if abs(x)<D("1e-21"):
        exposure = efolds*(1+x/2+x*x/6+x**3/24)
    else:
        exposure = (1-x.exp())/exponent
    return (-rate_over_h*exposure).exp()


@precise
def finite_store(start,fill,steps=None):
    """The same finite store is filled, not an infinite stack of fresh masses."""
    _ratio(start)
    _ratio(fill)
    if steps is not None:
        _depth(steps)
    if not fill:
        return start
    return ONE if steps is None else 1-(1-start)*(1-fill)**steps


@precise
def persistent_bits(age):
    """A bounded binary record. The age-j bit's weight is 2^-j."""
    _depth(age)
    return D(2)**(-age)


@precise
def ancestral_gain(retention,length_step=ONE,conversion=ONE):
    """Relative size of consecutive deposits at a fixed epoch.

    A primary j generations back starts lambda^(j-1) times as massive as
    the immediate one. Each additional transition transports a fraction
    retention, and rescales its assigned mass by conversion. No cap on gain.
    """
    _ratio(retention)
    if not all(x.is_finite() and x>0 for x in (length_step,conversion)):
        raise ValueError("positive scale and conversion required")
    return retention*length_step*conversion


@precise
def clock_tails(interval,step):
    """Only for finite intervals summed in a single, deliberately shared clock.

    Both sums exclude generation 0. None indicates unbounded total duration.
    """
    if not all(x.is_finite() and x>0 for x in (interval,step)):
        raise ValueError("positive finite intervals and step required")
    return dict(past=interval/(step-1) if step>1 else None,
                future=interval*step/(1-step) if step<1 else None)


@precise
def gains_from_pulse(q,amplitude,slopes,index,pulse=-3):
    """Relative responses of dimensionless constants to a single old perturbation."""
    return {label:drift(index,q,pulse,amplitude*d) for label,d in slopes.items()}


@precise
def inferred_pulse(retro,forward):
    """ln ratios at n=-1,+1 relative to n=0 for one exponentially decaying pulse."""
    if not retro.is_finite() or not forward.is_finite() or retro==0:
        raise ValueError("unidentified pulse")
    q = -forward/retro
    if not ZERO<q<ONE:
        raise ValueError("data inconsistent with fading pulse before generation -1")
    return q


if __name__=="__main__":
    for q in map(D,("0",".5",".9",".99",".999")):
        print(q,constant_history(q))
    for g in (GMEV,GRE):
        print("energy and entropy g",g,radiation_test(D(".5"),gr=g,gs=g))
