# SPDX-License-Identifier: Apache-2.0
"""Package or verify the standalone offline page; serve Python test cases for Node."""
from __future__ import annotations
import argparse
from decimal import Decimal as D
import json
from pathlib import Path
import sys

from history import Scenario
from exchange import Layer
import field
import memory

BASE = Path(__file__).resolve().parent


def page():
    source = (BASE/"page.html").read_text(encoding="utf8")
    for key,name in (("CSS","page.css"),("ENGINE","lab.js"),("CONTROL","controls.js")):
        marker="/* BHA-"+key+" */"
        body=(BASE/name).read_text(encoding="utf8")
        if source.count(marker)!=1 or "</script" in body or "</style" in body:
            raise ValueError("unsafe or duplicate template marker")
        source=source.replace(marker,body)
    return source


def oracle(job):
    c=Scenario(mass=D(job["mass"]),q=D(job["q"]),step=D(job["step"]),spin=D(job["chi"]),
               depth=job["depth"],helium=D(job["y"]))
    t=c.link(0)
    v=t.evaluate()
    y=field.external(t,D(job["f"]))
    row=c.row(0)
    trial=Layer(Scenario(mass=c.mass,q=c.q,depth=c.depth,helium=c.helium).link(0)).solve()
    weights={k:float(memory.relative(c.q,i,c.depth)) for i,k in enumerate(["first","second","third"],1)}
    return {k:float(r) for k,r in dict(**weights,load=t.load,T=y["exit_K"]*c.step,age=y["age_s"]/c.step,
            transfer_beta=trial["beta"],transfer_delta=trial["mass_gain_ratio"],
            transfer_sample=trial["number_scale"],transfer_after=trial["sample_energy_T_K"],
            transfer_survival=trial["survival"],transfer_ceiling=trial["emission_fraction_ceiling"],
            omega=y["omega"]/c.step,TH=row["hawking_K"],RA=row["radius_area_m"],
            tau=row["schwarz_evap_ref_yr"],Tde=row["vacuum_T_K"],V=y["radiation_vacuum_ratio"],
            mapped=y["projected_H_m"]/c.step,a0=row["bohr_m"],
            N=v["units_per_hubble_ball"] if job["f"]==1 else -1,
            aTime=row["sample_age_yr"] if job["f"]==1 else -1,
            lightTime=row["required_age_from_photons_yr"] if job["f"]==1 else -1,
            neffHigh=memory.radiation_test(c.q,depth=c.depth)["delta"]).items()}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group()
    g.add_argument("--write",action="store_true")
    g.add_argument("--check",action="store_true")
    g.add_argument("--oracle",action="store_true")
    a=p.parse_args()
    if a.oracle:
        print(json.dumps([oracle(x) for x in json.load(sys.stdin,parse_float=D)],allow_nan=False))
        return
    text=page()
    dest=BASE/"index.html"
    if a.write:
        dest.write_text(text,encoding="utf8")
    elif text!=dest.read_text(encoding="utf8"):
        raise SystemExit("rebuild the offline page with --write")
    print("offline page",len(text.encode("utf8")),"bytes")


if __name__=="__main__":
    main()
