# SPDX-License-Identifier: Apache-2.0
"""Small, deliberately separate oxygen and gold checks; see chemistry.md."""
from __future__ import annotations

import json
from math import acos, log, log10, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
FARADAY = 96.48533212     # kJ/mol per volt per electron
R = 8.314462618          # J/mol/K
HBARC = 197.32698        # MeV fm
U_C2 = 931.4941          # MeV
COULOMB = 1.439965       # MeV fm


def vapor(t):
    if not 54.36<=t<=100.16:
        raise ValueError("temperature outside coefficient range")
    return 10**(3.85845-325.675/(t-5.667))


def boiling(t1=70.,t2=80.,p=1.01325):
    """Bar, kelvin, constant-latent-heat interpolation/extrapolation."""
    if not t1<t2 or p<=0:
        raise ValueError("invalid two-point estimate")
    p1,p2 = vapor(t1),vapor(t2)
    h = R*log(p2/p1)/(1/t1-1/t2)
    inv = 1/t2-R*log(p/p2)/h
    if inv<=0:
        raise ValueError("no positive solution")
    return h,1/inv


def oxygen():
    """0K thermochemical-cycle values, rounded inputs in eV."""
    neutral = 493.686/FARADAY
    positive = neutral+13.61806-12.0697
    negative = neutral+.4480-1.4610
    return positive,neutral,negative


def redox(metal):
    """O2/H2O minus metal couple in standard acid, per mole of metal."""
    electrons,potential = {"Au":(3,1.498),"Ag":(1,.7996),"Cu":(2,.340)}[metal]
    emf = 1.229-potential
    return emf,-electrons*FARADAY*emf


def gold_release():
    table = json.loads((HERE/"mass.json").read_text(encoding="utf8"))
    return {k:float(v["keV"])/1000 for k,v in table["2026"]["channels"]["gold"].items()}


def barrier(q,r0=1.2):
    """Bare two-body Coulomb WKB estimate. Not a half-life."""
    if not (q>0 and r0>0):
        raise ValueError("need positive release and radius scale")
    mass = 4*193/197*U_C2
    a = 2*77*COULOMB
    r = r0*(193**(1/3)+4**(1/3))
    b = a/q
    if r>=b:
        raise ValueError("no outer forbidden interval")
    x = r/b
    integral = a/sqrt(q)*(acos(sqrt(x))-sqrt(x*(1-x)))
    power = -2*sqrt(2*mass)*integral/(HBARC*log(10))
    return r,b,power


if __name__=="__main__":
    h,t = boiling()
    print("O2: p70, p80 bar, effective J/mol, inferred K:",vapor(70),vapor(80),h,t)
    print("O2: direct fit at 1 atm:",5.667+325.675/(3.85845-log10(1.01325)))
    pos,zero,neg = oxygen()
    print("O2 charge +1, 0, -1 D0 / eV:",pos,zero,neg)
    print("second difference / eV:",pos+neg-2*zero)
    for metal in ("Au","Ag","Cu"):
        print(metal,"V, kJ/mol:",*redox(metal))
    print("Gold channel differences / MeV:",gold_release())
    for r in (1.1,1.2,1.3):
        print("inner, outer radius (fm), log10(P):",*barrier(gold_release()["alpha"],r))
