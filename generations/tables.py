# SPDX-License-Identifier: Apache-2.0
"""Generate the archival tables and an offline test fixture for the new chapter."""
from __future__ import annotations

import argparse
from dataclasses import replace
from decimal import Decimal as D
from itertools import product
from pathlib import Path
import csv
import io
import json

import clocks
import field
import exchange
import constraints as tests
from core import (G, HERE, ONE, ZERO, T0, H0_KM, MPC, OM, ETA, Y,
                  GMEV, GRE, Transfer, Hole, precise, mixture)
from history import Scenario, strings
from memory import (total, constant_history, radiation_test, relative,
                    random_rms, phase_power, gains_from_pulse)
import radii

BASE = Path(__file__).resolve().parent
OUTPUT_DIGITS = 15


def csv_rows(rows):
    rows = [strings(row,OUTPUT_DIGITS) for row in rows]
    buf = io.StringIO()
    writer = csv.DictWriter(buf,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue()


@precise
def corners():
    """Individual +/- ranges combined as a 64-corner challenge, not a likelihood."""
    for i,j,k,l,m,n in product((-1,1),repeat=6):
        h0,om = H0_KM+i*D(".5"),OM+j*D(".007")
        cmb,eta = T0+k*D(".00057"),ETA+l*D(".038e-10")
        g,y = G+m*D(".00015e-11"),Y+n*D(".005")
        w = replace(HERE,g=g,cmb=cmb,h_vac=h0*1000/MPC*(1-om).sqrt())
        t = Transfer(Hole(world=w),w,mixture(w,y),load=D(2),eta=eta)
        a = t.evaluate()
        b = tests.overlap(t,matter=om)
        yield dict(H0_km_s_Mpc=h0,Omega_m=om,T0_K=cmb,eta_B=eta,G_SI=g,Y=y,
                   T_vac_K=w.horizon_temperature,
                   **{f:a[f] for f in ("exit_K","exit_age_s","omega","units_per_hubble_ball")},
                   **{f:b[f] for f in ("sample_age_yr","required_age_from_photons_yr",
                                        "vacuum_ratio","photon_upper_kg")})


@precise
def histories():
    for step in map(D,("1",".5","2")):
        for q,depth in ((ZERO,1),(D(".5"),3),(D(".5"),None),(D(".9"),None)):
            scenario = Scenario(q=q,depth=depth,step=step)
            for index in (-3,-2,-1,0,1):
                yield scenario.row(index)


@precise
def comparisons():
    for q in map(D,("0",".1",".25",".5",".66666666666666666667",".75",".9",".95",
                    ".96",".99",".999",".9999")):
        r = Transfer(load=total(q))
        t = r.evaluate()
        v = tests.overlap(r)
        lo = radiation_test(q,gr=GMEV,gs=GMEV)
        hi = radiation_test(q)
        yield dict(q=q,**constant_history(q),third_if_three=relative(q,3,3),
                   rms_white=random_rms(q),power_aligned=phase_power(q,ONE),
                   power_opposed=phase_power(q,-ONE),
                   **{k:t[k] for k in ("exit_K","exit_age_s","units_per_hubble_ball")},
                   **{k:v[k] for k in ("sample_age_yr","sample_photon_K","vacuum_ratio")},
                   neff_low=lo["delta"],neff_high=hi["delta"])


@precise
def results():
    block = {}
    for count in (1,2):
        t = Transfer(load=D(count))
        block[str(count)] = {fn.__name__:fn(t) for fn in (
            tests.horizon_to_hydrogen,tests.thermal_transfer,tests.entropy_tests,
            tests.overlap,tests.vacuum_step,tests.hawking_source,tests.opacity,
            tests.common_survival_bound,tests.expansion_limits)}
        block[str(count)].update(early=t.evaluate(),primary=t.hole.scales(),
                                 cmb=clocks.cold_clock(t))
    rows = list(corners())
    block["ranges"] = {k:[min(i[k] for i in rows),max(i[k] for i in rows)] for k in rows[0]}
    block["holes"] = tests.hole_thresholds()
    block["growth"] = field.literal_growth()
    block["conversion_bounds"] = [exchange.emission_bound(temperature_limit=D(s))
                                  for s in ("1",".01",".0001")]
    block["external"] = [field.external(f=D(s)) for s in ("1",".5",".1",".01",".0001")]
    block["radii"] = radii.summary(radii.check())
    block["dark_radiation"] = {str(g):radiation_test(D(".5"),gr=g,gs=g) for g in (GRE,GMEV)}
    block["pulse"] = {str(i):gains_from_pulse(D(".5"),D(".01"),
                          dict(alpha=ONE,mu=D("-2"),alpha_G=D(".5"),alpha_s=ZERO),
                          i) for i in range(-4,4)}
    return block


def encode(x):
    def serial(v):
        if isinstance(v,D):
            return strings(v,OUTPUT_DIGITS)
        raise TypeError(v)
    return json.dumps(x,indent=2,default=serial,allow_nan=False,ensure_ascii=False)+"\n"


def build():
    return {"history.csv":csv_rows(histories()),"memory.csv":csv_rows(comparisons()),
            "exchange.csv":csv_rows(exchange.Layer(Transfer(load=D(d)),D(start),D(stop)).solve()
                                     for d in (1,2,10)
                                     for start,stop in ((2,10),(2,100),(2,10000),(100,10000))),
            "conditions.csv":csv_rows(row for d in (1,2) for row in clocks.choices(Transfer(load=D(d)))),
            "sensitivity.csv":csv_rows(corners()),"checks.json":encode(results())}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group()
    g.add_argument("--write",action="store_true")
    g.add_argument("--check",action="store_true")
    args = p.parse_args()
    for name,content in build().items():
        path = BASE/name
        if args.write:
            path.write_text(content,encoding="utf8")
        elif path.read_text(encoding="utf8")!=content:
            raise SystemExit(f"stale result {name}")
        print(name,len(content.splitlines()),"lines")


if __name__=="__main__":
    main()
