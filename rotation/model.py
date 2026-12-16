# SPDX-License-Identifier: Apache-2.0
"""抽象交换模型。所有量都是计数、比例或几何量。无外部依赖。"""
from __future__ import annotations

import argparse
import csv
import io
import math
from pathlib import Path
import random
from typing import NamedTuple


def require_nonnegative(*values):
    if any(not math.isfinite(x) or x < 0 for x in values):
        raise ValueError("finite nonnegative inputs required")


def probability(x):
    if not (0 <= x <= 1):
        raise ValueError("probability outside [0,1]")


def opening(load, timing="regular"):
    """Probability that a connection lasts for one more uninterrupted step."""
    require_nonnegative(load)
    if timing == "regular":
        return max(0., 1-load)
    if timing == "random":
        return math.exp(-load)
    raise ValueError(timing)


def simpson(fn, a, b, n=2048):
    if n <= 0 or n%2:
        raise ValueError("positive even interval count required")
    h=(b-a)/n
    return h/3*(fn(a)+fn(b)+math.fsum((4 if i%2 else 2)*fn(a+i*h)
                                    for i in range(1,n)))


def first_pass(q, timing):
    """Return angular averages of g and p*g, using equal-area weighting."""
    require_nonnegative(q)
    if timing == "regular":
        if q <= 1:
            return 1-math.pi*q/4, math.pi*q/4-2*q*q/3
        theta=math.asin(1/q)
        if q <= 12:
            u=math.cos(theta)
            sin2=(theta-u/q)/2
            sin3=(1-u)**2*(2+u)/3
            return 1-u-q*sin2, q*sin2-q*q*sin3
    elif timing == "random":
        theta=math.pi/2
    else:
        raise ValueError(timing)
    # Integrate on the support. When interruptions are random, integrate p
    # instead for large q to resolve the polar layer to machine precision.
    if timing == "random" and q>100:
        def density(p):
            return math.exp(-p)*p/(q*q*math.sqrt(1-(p/q)**2))
        return (simpson(density,0,60,8192),
                simpson(lambda p:p*density(p),0,60,8192))
    def weight(t):
        return math.sin(t)*opening(q*math.sin(t),timing)
    return simpson(weight,0,theta),simpson(lambda t:q*math.sin(t)*weight(t),0,theta)


class Result(NamedTuple):
    q: float
    retry: float
    timing: str
    area: float
    capacity: float
    first: float
    extra: float
    threshold: float
    peak_deg: float
    peak: float
    output: float
    loss: float


def profile(p, extra, timing="regular"):
    return (p+extra)*opening(p,timing)


def local_retry(p, retry):
    """Control experiment: try again at a fresh time, always at the same site."""
    if not 0<=retry<1:
        raise ValueError("retry must be in [0,1) for this control")
    g=opening(p)
    return p*g/(1-retry*(1-g))


def local_peak(q, retry):
    require_nonnegative(q)
    local_retry(0,retry)
    if not q:
        return math.nan
    return math.degrees(math.asin(min(1.,1/(q*(1+math.sqrt(1-retry))))))


def solve(q=2., retry=.5, timing="regular"):
    """q is equatorial partner changes per completion time; retry after a miss."""
    require_nonnegative(q)
    probability(retry)
    c,h=first_pass(q,timing)
    input_rate=math.pi*q/4
    d=max(0.,input_rate-h)
    if c<=0:
        raise ArithmeticError("capacity too small for this precision")
    extra=retry*d/((1-retry)+retry*c)
    cost=d+(1-c)
    threshold=1/cost if cost>0 else math.inf
    if q==0:
        pstar=peak_deg=math.nan  # no production, no meaningful maximum
    else:
        pstar=min(q,max(0.,(1-extra)/(2 if timing=="regular" else 1)))
        peak_deg=math.degrees(math.asin(pstar/q))
    area=1.
    if q>1 and timing=="regular":
        area=(1/q)**2/(1+math.sqrt(1-(1/q)**2))
    peak=profile(pstar,extra,timing) if q else 0.
    return Result(q,retry,timing,area,c,h,extra,threshold,peak_deg,peak,
                  h+c*extra,(1-retry)*(d+(1-c)*extra))


class Sample(NamedTuple):
    accepted: int
    lost: int
    attempts: int
    cap_hits: int
    north: int


def sample(q, retry, timing="regular", draws=100000, seed=7129):
    """Independent event experiment. No profile or analytic opening used.
    Draw original sites proportional to local production and area, then draw
    the remaining time to a partner change, rerouting after a missed attempt.
    """
    if not 0 < q <= 10 or not 0 < draws <= 2_000_000:
        raise ValueError("the sampling demo uses 0<q<=10 and 1..2000000 draws")
    probability(retry)
    if timing not in ("regular","random"):
        raise ValueError(timing)
    rng=random.Random(seed)
    accepted=lost=attempts=cap_hits=north=0
    for _ in range(draws):
        # x = cos(theta) is uniform in area. Accept in proportion to sin(theta).
        while True:
            x=rng.uniform(-1,1)
            s=math.sqrt(1-x*x)
            if rng.random()<s:
                break
        while True:
            attempts+=1
            p=q*math.sqrt(1-x*x)
            if p==0:
                remaining=math.inf
            elif timing=="regular":
                remaining=(1-rng.random())/p
            else:
                remaining=rng.expovariate(p)
            if remaining>1:
                accepted+=1
                cap_hits+=int(abs(x)>=math.sqrt(3)/2)
                north+=int(x>0)
                break
            if rng.random()>=retry:
                lost+=1
                break
            x=rng.uniform(-1,1)
    return Sample(accepted,lost,attempts,cap_hits,north)


def cap_share(result, angle_deg=30):
    """Fraction of completed events in either of two caps by colatitude."""
    if not 0<=angle_deg<=90 or not result.output:
        raise ValueError("nonzero output and angle in [0,90] required")
    theta=math.radians(angle_deg)
    if result.q>1 and result.timing=="regular":
        if result.q*math.sin(theta)>=1-1e-14:
            return 1.
    def weight(t):
        return profile(result.q*math.sin(t),result.extra,result.timing)*math.sin(t)
    return simpson(weight,0,theta)/result.output


def oriented_volume(first, second, advance):
    """Scalar triple product of successive offsets and an outward increment."""
    ax,ay,az=first
    bx,by,bz=second
    cx,cy,cz=advance
    return (ay*bz-az*by)*cx+(az*bx-ax*bz)*cy+(ax*by-ay*bx)*cz


def outgoing(phase, delta, radius, distance, side):
    """One discrete step of two outgoing sequences sharing a turning order."""
    if side not in (-1,1):
        raise ValueError("side must be +1 or -1")
    require_nonnegative(radius,distance)
    def offset(angle):
        return radius*math.cos(angle),radius*math.sin(angle),0.
    return offset(phase),offset(phase+delta),(0.,0.,distance*side)


def ordered_profile(q,retry,memory,timing="regular"):
    """Only ordered histories contribute to the mean signed result.
    Return magnitude profile; the signs on the two sides are opposite.
    """
    probability(retry)
    probability(memory)
    return solve(q,retry*memory,timing)


def step(m,error):
    """Successive two-direction copying with orientation errors."""
    if not (-1<=m<=1 and 0<=error<=.5):
        raise ValueError("m in [-1,1], error in [0,1/2] required")
    return (1-2*error)*2*m/(1+m*m)


def direction_limit(m0,error):
    step(m0,error)
    if m0==0 or error>=.25:
        return 0.
    return math.copysign(math.sqrt(1-4*error),m0)


def min_sites(relative_spin, drift):
    """Unit sphere; relative axis along z. Drift=(u,0,w) in crossing units.
    Returns geometric minimum sites and the load there. Empty tuple means
    every point ties; these are not necessarily the strongest output sites.
    """
    u,w=drift
    require_nonnegative(relative_spin)
    if not (math.isfinite(u) and math.isfinite(w)):
        raise ValueError("nonfinite drift")
    if not relative_spin:
        return (), math.hypot(u,w)
    delta=u/relative_spin
    if abs(delta)>=1:
        return ((0.,math.copysign(1.,delta),0.),),math.hypot(abs(u)-relative_spin,w)
    z=math.sqrt(1-delta*delta)
    return ((0.,delta,z),(0.,delta,-z)),abs(w)


def shell(n):
    """Number of positions with max(|i|,|j|,|k|) = n on a cubic grid."""
    if not isinstance(n,int) or n<=0:
        raise ValueError("positive integer shell required")
    return 24*n*n+2


def shift(right, left):
    if min(right,left)<0 or right+left<=0:
        raise ValueError("positive total required")
    return (right-left)/(right+left)


def pair_shift(size_a, size_b, active_a, active_b, n, overlap):
    """Optional, separate matching hypothesis. Return expected signed changes.
    Events must be dilute; reject any rate higher than the available records.
    """
    require_nonnegative(size_a,size_b,active_a,active_b,overlap)
    if not(0<size_a and 0<size_b and active_a<=size_a and active_b<=size_b):
        raise ValueError("active record counts must fit")
    matches=overlap*active_a*active_b/shell(n)
    if matches>min(active_a,active_b)/2:
        raise ValueError("outside the dilute example at rest")
    return 2*matches/size_a,-2*matches/size_b


def table():
    text=io.StringIO()
    out=csv.writer(text,lineterminator="\n")
    out.writerow(Result._fields)
    for timing in ("regular","random"):
        for q in (.25,.5,1.,1.5,2.,3.,4.):
            for r in (0.,.2,.4,.5,.8,1.):
                row=solve(q,r,timing)
                out.writerow([s if isinstance(s,str) else format(s,'.10g') for s in row])
    return text.getvalue()


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--q",type=float,default=2.)
    ap.add_argument("--retry",type=float,default=.5)
    ap.add_argument("--timing",choices=["regular","random"],default="regular")
    ap.add_argument("--draws",type=int,default=0)
    ap.add_argument("--write",action="store_true",help="更新同目录的 profiles.csv")
    args=ap.parse_args()
    if args.write:
        Path(__file__).with_name("profiles.csv").write_text(table(),encoding="utf-8")
    else:
        sol=solve(args.q,args.retry,args.timing)
        for key,val in sol._asdict().items():
            print(key,val)
        if args.draws:
            print(sample(args.q,args.retry,args.timing,args.draws))
            print("expected acceptance",sol.output/(math.pi*args.q/4))
            print("expected cap share",cap_share(sol))
