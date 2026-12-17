# SPDX-License-Identifier: Apache-2.0
"""Algebra, independent integrals, failed alternatives and regression checks."""
from __future__ import annotations

from dataclasses import replace
from decimal import Decimal as D, localcontext, getcontext
from fractions import Fraction as F
import importlib.util
import math
from pathlib import Path
from random import Random
import sys
import unittest

from core import (C, EV, G, GEV, GRE, H, HBAR, HERE, HL, KB, MREF, MP, ME, BOHR, MSUN,
                  ONE, PI, PREC, YEAR, ZERO, Unit, World, Hole, Transfer, age_integral,
                  elapsed_flat, late_times, mixture, size_projection, thermal_root)
import memory as m
import constraints as con
import clocks
import field
import exchange
import radii
import tables
from history import Scenario, constants


class Check(unittest.TestCase):
    def setUp(self):
        self.context = localcontext()
        self.context.__enter__().prec = PREC
        self.addCleanup(self.context.__exit__,None,None,None)

    def close(self,x,y,rtol="1e-64"):
        x,y = D(x),D(y)
        self.assertLessEqual(abs(x-y),max(abs(x),abs(y))*D(rtol),(x,y))


class Memory(Check):
    def test_sum(self):
        for q in map(D,("0",".01",".5",".875",".999999999999999999999999999","1")):
            acc = ZERO
            for n in range(1,100):
                acc = 1+q*acc
                self.close(m.total(q,n),acc)
            self.close(sum(m.relative(q,k,99) for k in range(1,100)),ONE)
            self.assertEqual(m.relative(q,100,99),ZERO)
        self.close(m.total(D(".9999999999999999"),10**9),
                   (1-D(".9999999999999999")**(10**9))/D("1e-16"))

    def test_permanent_and_divergent(self):
        self.assertEqual(m.total(ONE,10**40),10**40)
        self.assertRaises(ValueError,m.total,ONE)
        self.assertEqual(m.permanent_charge((D(".2"),D(".8")),D("-.5")),(D(".7"),D(".3")))
        self.assertRaises(ValueError,m.permanent_charge,(D(".2"),D(".8")),D(".5"))
        self.assertEqual(m.finite_store(ZERO,D(".5"),3),D(".875"))
        self.assertEqual(m.finite_store(ZERO,D(".5")),ONE)
        self.assertEqual(m.finite_store(D(".2"),ZERO),D(".2"))
        self.close(sum(m.persistent_bits(j) for j in range(1,101)),1-D(2)**-100)
        self.close(m.power_two_share(1)/m.power_two_share(3),D(9))

    def test_tails(self):
        for q,n in zip(map(D,("0",".1",".5",".9",".99",".999",".9999")),[1,2,7,44,459,4603,46050]):
            self.assertEqual(m.capture(q),n)
            self.assertLessEqual(q**n,D(".01"))
            if n>1:
                self.assertGreater(q**(n-1),D(".01"))
            r=m.constant_history(q)
            self.close(sum(r[k] for k in ("first","second","third","older_than_third")),ONE)
            self.close(r["third"]+r["older_than_third"],r["third_and_older"])
        self.close(m.relative(D(2)/3,3),D(4)/27)

    def test_signed(self):
        for q in map(D,("0",".1",".5",".9")):
            self.close(m.random_rms(q,ONE),m.total(q))
            self.close(m.random_rms(q,-ONE),1/(1+q))
            self.close(m.random_rms(q)**2,1/(1-q*q))
            self.close(m.phase_power(q,-ONE),1/(1+q.sqrt())**2)
            self.close(m.phase_power(q,ONE),1/(1-q.sqrt())**2)
        x,y=m.two_step("1/2","1/4",(3,2))
        self.assertEqual((x,y),(F(32,7),F(22,7)))
        self.assertRaises(ValueError,m.two_step,1,1,(1,0))

    def test_dilution(self):
        self.close(m.extra_neff_per_ratio(D("10.75"),D("10.75")),D(43)/7)
        for g,accepted in ((GRE,True),(D("10.75"),False)):
            z=m.radiation_test(D(".5"),gr=g,gs=g)
            self.assertEqual(z["allowed"],accepted)
            self.close(m.radiation_test(z["q_limit_for_infinite"],gr=g,gs=g)["delta"],D(".107"))
        self.assertTrue(m.radiation_test(ONE,x1=ZERO,depth=20)["allowed"])

    def test_pulse(self):
        self.assertEqual(m.drift(0),ONE)
        for q in map(D,(".01",".25",".5",".9999")):
            past,future=[m.drift(k,q).ln() for k in (-1,1)]
            self.close(m.inferred_pulse(past,future),q)
        r=m.gains_from_pulse(D(".5"),D(".01"),{"a":ONE,"b":D(-2)},-1)
        self.close(r["a"]**2*r["b"],ONE)
        self.assertRaises(ValueError,m.inferred_pulse,ZERO,ZERO)

    def test_long_time(self):
        self.assertEqual(m.survival(ONE,ZERO),ZERO)
        self.assertEqual(m.survival(ZERO,-ONE),ONE)
        self.close(m.survival(D(3),D(2)),D("-1.5").exp())
        self.close(m.survival(ONE,ZERO,D(3)),D("-3").exp())
        self.close(m.survival(ONE,D("1e-40"),D(3)),D("-3").exp(),"1e-38")
        self.close(m.survival(ONE,ONE,D(200)),m.survival(ONE,ONE))
        self.close(m.ancestral_gain(D(".5"),D(3)),D("1.5"))
        self.close(m.ancestral_gain(D(".5"),D(3),ONE/3),D(".5"))
        self.assertEqual(m.clock_tails(ONE,D(".5")),dict(past=None,future=ONE))
        self.assertEqual(m.clock_tails(ONE,D(3)),dict(past=D(".5"),future=None))

    def test_invalid(self):
        for fn,args in ((m.total,(D("1.1"),)),(m.total,(D("NaN"),)),(m.total,(D(1),0)),
                        (m.relative,(D(".1"),False)),(m.total,(D(".1"),True)),
                        (m.phase_power,(ONE,ZERO)),(m.capture,(D(".1"),ONE)),
                        (m.random_rms,(D(".3"),D(2))),(m.survival,(-ONE,ONE)),
                        (m.radiation_test,(D(".3"),-ONE))):
            self.assertRaises(ValueError,fn,*args)


class Physics(Check):
    def test_reference(self):
        self.close(HERE.bohr,BOHR,"2e-10")
        self.close(HERE.planck_time,D("5.391247e-44"),"2e-7")
        self.close(HERE.alpha_gravity,D("5.90615e-39"),"1e-6")
        self.close(Hole(MSUN).scales()["hawking_K"],D("6.1703e-8"),"1e-5")
        self.close(con.old_inventory()[1],D("410.718e6"),"1e-6")
        self.assertFalse(math.isclose(float(MP),float(mixture().mass),rel_tol=.01))

    def test_context_isolation(self):
        with localcontext() as ctx:
            ctx.prec=9
            self.assertEqual(getcontext().prec,9)
            self.close(Transfer().evaluate()["exit_K"],D("4.0887777802698e27"),"1e-11")
            self.assertEqual(getcontext().prec,9)

    def test_units(self):
        self.assertEqual(mixture(HERE,ZERO),Unit(HERE.m_h,ONE))
        self.assertEqual(mixture(HERE,ONE),Unit(HERE.m_he,D(4)))
        self.close(mixture().baryons,D("1.22511485452"),"1e-11")

    def test_age(self):
        for r in map(D,("0","1e-34",".0001",".01")):
            for f in map(D,("0",".1",".5","1")):
                # Composite Simpson in binary64, no moment series.
                n = 1000
                def integrand(x):
                    return x/math.sqrt(1+float(r)*(x+float(f)*(x*x*x-3*x+2)/3))
                val = math.fsum((1 if j in (0,n) else 4 if j%2 else 2)*integrand(j/n)
                                for j in range(n+1))/(3*n)
                self.close(field.field_age_integral(r,f),D(str(val)),"1e-13")
                if f==1:
                    self.close(field.field_age_integral(r,f),age_integral(r))
        self.close(elapsed_flat(ONE)/YEAR,D("1.37962e10"),"1e-5")
        self.close(elapsed_flat(D("1e-32"))/elapsed_flat(D("1e-34")),1000,"1e-65")
        e=late_times()
        self.close(e["vacuum_T_K"]*e["cmb_equals_horizon_a"],HERE.cmb)

    def test_kerr(self):
        for a in map(D,("0",".5","-.7",".9999999999999999999999","1","-1")):
            b=Hole(D("1e24"),a)
            x=b.scales()
            rg=G*b.mass/C**2
            rp=x["radius_bl_m"]
            self.close(x["radius_area_m"]**2,rp**2+(a*rg)**2)
            self.close(x["entropy_kB"],PI*x["radius_area_m"]**2/(C*HERE.planck_time)**2)
            self.close(x["angular_frequency_rad_s"]*rp, C*a/2)
            self.assertEqual(x["hawking_K"]==0,abs(a)==1)
            if abs(a)<1:
                self.close(x["hawking_K"],HBAR*C*(rp-rg)/(2*PI*KB*x["radius_area_m"]**2))
        b=Hole().scales()
        self.close(b["schwarz_evap_ref_yr"],D("2.66544e54"),"2e-6")

    def test_static_pair(self):
        cap=con.hole_thresholds()["nariai_kg"]
        for u in map(D,("1e-30",".01",".5",".999",".999999999999")):
            s=clocks.static_pair(u*cap)
            x,y=s["x"],s["y"]
            self.assertTrue(0<x<y<1)
            self.close(x*x+x*y+y*y,ONE)
            self.close(x*(1-x*x),2*u/(3*D(3).sqrt()))
            self.assertGreater(s["black_K"],s["cosmic_K"])
            self.close(s["black_K"]-s["cosmic_K"],HERE.horizon_temperature*s["gap_over_vacuum_T"],"1e-60")
        self.assertRaises(ValueError,clocks.static_pair,cap*2)
        self.close(clocks.static_pair(MREF)["black_K"],Hole().scales()["hawking_K"],"1e-51")

    def test_limits(self):
        for fn,args in ((Hole,(ZERO,)),(Hole,(MP,D("1.01"))),(World,(D("NaN"),)),
                        (age_integral,(D(".1"),)),(mixture,(HERE,D("1.01"))),
                        (thermal_root,(ZERO,ZERO,ONE)),(size_projection,(MP,ZERO,D(".1"))),
                        (elapsed_flat,(ZERO,)),(field.power_law,(D(3),))):
            self.assertRaises(ValueError,fn,*args)
        for kw in [dict(extra=-ONE),dict(load=D(".5")),dict(eta=ZERO),dict(gr=D("Infinity"))]:
            self.assertRaises(ValueError,Transfer,**kw)


class Links(Check):
    def test_pairing(self):
        rng=Random(91384)
        for _ in range(128):
            s=D(rng.randrange(1,500))/50
            q=D(rng.randrange(0,99))/100
            b=Hole(D(10)**rng.randrange(15,32),D(rng.randrange(-999,1000))/1000,HERE.scaled(s))
            w=HERE.scaled(D(rng.randrange(1,1000))/100)
            t=Transfer(b,w,load=m.total(q),extra=D(".05")*q)
            v=t.evaluate()
            self.close(t.mass_for_energy(KB*v["exit_K"]),b.mass)
            self.close(v["n_new_per_m3"]*v["omega"]**3,v["n_old_per_m3"])
            self.close(v["exit_H_per_s"]*v["omega"],v["old_H_per_s"])
            self.close((v["radiation_J_m3"]+v["matter_J_m3"])*t.omega**2*w.g,
                       (b.world.vacuum+v["old_dust_J_m3"])*b.world.g)
            self.close(v["radius_projected_m"],size_projection(t.marker.mass,b.spin,t.load,w))
            self.close(v["exit_K"]/v["exit_T_over_planck"],w.planck_mass*C**2/KB)
            self.close(v["old_spacing_m"]*t.omega,v["new_spacing_m"])
            self.close((v["old_spacing_m"]**3)*v["n_old_per_m3"],ONE)

    def test_legacy(self):
        folder=Path(__file__).resolve().parents[1]
        spec=importlib.util.spec_from_file_location("previous_aeons",folder/"aeons"/"model.py")
        old=importlib.util.module_from_spec(spec)
        sys.modules[spec.name]=old
        spec.loader.exec_module(old)
        for gev,g in ((".01","10.75"),("1e15","106.75")):
            for fraction in ("1",".98",".7"):
                energy=D(gev)*GEV
                t=Transfer(unit=Unit(MP,ONE),gr=D(g),gs=D(g),extra=1/D(fraction)-1)
                mass=t.mass_for_energy(energy)
                v=replace(t,hole=Hole(mass)).evaluate()
                e=old.endpoint(energy=float(energy),f=float(fraction),g_rho=float(g),g_s=float(g))
                self.close(mass,D(e.mass_old),"2e-14")
                self.close(v["old_spacing_m"],D(e.spacing_old),"2e-14")
                self.close(v["omega"],D(e.omega),"2e-14")

    def test_symmetric(self):
        for q in (ZERO,D(".5"),D(".95")):
            sc=Scenario(q=q)
            base=sc.row(0)
            for step in (D(".1"),D(".5"),D("3.25")):
                for n in range(-3,2):
                    row=replace(sc,step=step).row(n)
                    for k in ("units_per_hubble_ball","entropy_kB","exit_T_over_planck",
                              "sample_expansion","fine_structure","alpha_G","vacuum_ratio",
                              "GF_times_mp2","mp_over_me","vacuum_in_planck_units"):
                        self.close(row[k],base[k])
                    for k in ("exit_age_s","schwarz_evap_ref_s","radius_area_m","sample_age_yr",
                              "required_age_from_photons_yr","H_projection_m","bohr_m",
                              "vacuum_efold_yr","new_spacing_m"):
                        self.close(row[k],base[k]*step**n)
                    for k in ("self_primary_kg","hawking_K","vacuum_T_K","sample_photon_K","exit_K"):
                        self.close(row[k]*step**n,base[k])
                    self.close(row["G_SI"],base["G_SI"]*step**(2*n))
                    self.close(row["omega"],base["omega"]*step)
                    self.close(row["incoming_primary_kg"],row["self_primary_kg"]*step)

    def test_degeneracy(self):
        a,b=Transfer(),Transfer(Hole(MREF/2),load=D(2))
        for key in ("omega","exit_K","exit_age_s","units_per_hubble_ball","old_spacing_m"):
            self.close(a.evaluate()[key],b.evaluate()[key])
        self.close(a.hole.scales()["schwarz_evap_ref_s"],8*b.hole.scales()["schwarz_evap_ref_s"])
        self.close(con.overlap(a)["vacuum_ratio"],con.overlap(b)["vacuum_ratio"])
        self.close(a.evaluate()["radius_projected_m"],2*b.evaluate()["radius_projected_m"])

    def test_survivor(self):
        for depth in (1,3,40,None):
            for q in map(D,(".1",".5",".75",".95")):
                t=Scenario(q=q,depth=depth,step=D("1.6")).link(-1)
                x=con.overlap(t)
                a=x["sample_expansion"]
                self.close(t.load*t.hole.mass*t.evaluate()["n_old_per_m3"]*a**3,
                           con.old_inventory(t.hole.world)[0])
                self.close(x["vacuum_ratio"],(x["required_expansion_from_photons"]/a)**4)
                self.close(x["vacuum_ratio"]*(1+2*t.evaluate()["rho_m_over_r"]/3),
                           (t.load*t.hole.mass/x["photon_reference_kg"])**(D(4)/3))
                self.assertGreater(x["vacuum_ratio"],ONE)
                self.assertLess(x["photon_survival_upper"],con.common_survival_bound(t)["q_upper"])
                self.assertLess(x["photon_upper_over_pl"],D("5e-19"))
                f=con.vacuum_step(t)
                self.close(f["before"]*f["factor"],f["photon_floor"])

    def test_hawking(self):
        for k in ("1e20","1e26","1e31"):
            t=Transfer(Hole(D(k)))
            v=con.thermal_transfer(t)
            self.close(v["direct_rescaled_hawking_K"],3*HBAR*C**3/(8*PI*G*t.marker.mass*KB))
            z=v["spin_gap_for_equality"]
            s=(z*(2-z)).sqrt()
            self.close(2*s/(1+s)*v["schwarz_over_target"],ONE)
            self.close(con.hawking_source(t)["steady_over_vacuum"],
                       con.hawking_source(t)["steady_over_trial_wave"],"1e-19")
        self.assertEqual(con.thermal_transfer(Transfer(Hole(spin=ONE)))["hawking_over_target"],0)

    def test_inventory(self):
        t=Transfer()
        x=con.entropy_tests(t)
        self.close(Hole(x["bh_equal_thermal_kg"]).scales()["entropy_kB"],t.sigma)
        self.close(con.entropy_tests(Transfer(load=D(2)))["visible_entropy_fraction_max"]*2,
                   x["visible_entropy_fraction_max"])
        self.assertLess(con.opacity()["optical_trial_upper"],D("1e-27"))
        self.assertLess(con.opacity()["all_mass_trial_ceiling"],D(".3"))
        self.assertGreater(con.opacity()["optical_required"],D(159))
        self.assertEqual(con.spread([ONE,D(3)],[D(".5"),D(".5")]),(D(2),D("1.25")))
        self.assertRaises(ValueError,con.spread,[ONE],[ZERO])

    def test_triggers(self):
        for t in (Transfer(),Scenario(step=D(".48")).link(-1),Transfer(load=D(10))):
            v=con.expansion_limits(t)
            tt=replace(t,hole=replace(t.hole,mass=v["one_per_hubble_primary_kg"]))
            self.close(tt.evaluate()["units_per_hubble_ball"],ONE)
            tt=replace(t,hole=replace(t.hole,mass=v["tensor_primary_upper_kg"]))
            self.close(tt.evaluate()["exit_H_per_s"],v["tensor_H_per_s"])
            x=clocks.equal_radiation_mass(t)
            tt=replace(t,hole=replace(t.hole,mass=x))
            self.close(con.overlap(tt)["sample_photon_K"],tt.hole.scales()["hawking_K"])
            self.close(con.overlap(tt)["sample_age_yr"],clocks.cold_clock(tt)["age_at_equal_yr"])
        self.assertTrue(35<clocks.equal_radiation_mass()/MSUN<36)
        self.assertRaises(ValueError,clocks.equal_radiation_mass,Transfer(Hole(spin=ONE)))

    def test_field(self):
        self.assertEqual(field.power_law(D(2))["trace_mass_power"],ZERO)
        self.assertEqual(field.power_law(ZERO)["trace_factor"],3)
        self.assertGreater(field.literal_growth()["efold_limit"],30)
        for t in (Transfer(),Scenario(step=D(".5")).link(0)):
            for f in map(D,("1",".5",".01")):
                w=field.external(t,f)
                self.close(w["old_field_to_cold"],3*(1-f)/f)
                self.close(w["radiation_J_m3"]+w["matter_J_m3"],
                           (t.hole.world.vacuum+w["old_field_J_m3"]+w["old_cold_J_m3"])*
                           t.hole.world.g/(t.new.g*w["omega"]**2))
                self.close(w["radiation_vacuum_ratio"],con.overlap(t)["vacuum_ratio"],"1e-23")
                if f==1:
                    self.close(w["exit_K"],t.evaluate()["exit_K"])
                    self.close(w["age_s"],t.evaluate()["exit_age_s"])

    def test_tables(self):
        rows=list(tables.corners())
        self.assertEqual(len(rows),64)
        for r in rows:
            self.assertTrue(D("5.46e69")<r["vacuum_ratio"]<D("6.23e69"))
            self.assertTrue(r["sample_age_yr"]*2<r["required_age_from_photons_yr"])


class Exchange(Check):
    def test_loss_gain_balance(self):
        z=exchange.Layer()
        v=z.solve()
        beta=v["beta"]
        for a in (D("1.8"),D(3),D(80),D(120)):
            w=z.state(a,beta)
            rate=beta if z.start<a<z.stop else ZERO
            h=D("1e-20")
            p=z.state(a*h.exp(),beta)
            n=z.state(a*(-h).exp(),beta)
            self.close((p["dust"]-n["dust"])/(2*h),-3*w["dust"]+rate*w["photons"],"1e-33")
            self.close((p["photons"]-n["photons"])/(2*h),-(4+rate)*w["photons"],"1e-33")
        self.close(exchange.minus_expm1(D("1e-50")),D("1e-50"),"1e-48")

    def test_inverse(self):
        for d in (1,2,10):
            z=exchange.Layer(Transfer(load=D(d)))
            for a,b in ((2,10),(2,100),(2,10000),(100,10000),(1,1000000)):
                layer=replace(z,start=D(a),stop=D(b))
                v=layer.solve()
                self.close(v["ratio_after"],ONE,"1e-63")
                self.close(v["photon_scale"],v["number_scale"])
                self.assertTrue(v["depth_min_any_history"]<v["depth"]<v["depth_max_any_history"])
                self.assertTrue(0<v["mass_gain_ratio"]<v["epsilon"])
                self.assertTrue(v["elapsed_low_yr"]<v["elapsed_high_yr"])
                self.close(v["dust_J_m3"],layer.pair.evaluate()["old_dust_J_m3"])
                self.close(v["initial_count_per_m3"],layer.pair.evaluate()["n_old_per_m3"]*v["number_scale"]**3)
                self.assertGreater(v["passive_thermal_min_fraction"],v["survival"])
                self.assertLess(v["emission_fraction_ceiling"],D("1e-33"))

    def test_benchmark(self):
        v=exchange.Layer().solve()
        self.close(v["beta"],D("41.063393505452"),"1e-13")
        self.close(v["survival"],D("1.71603506551524e-70"),"1e-13")
        self.assertTrue(v["elapsed_low_yr"]<D("332512359713")<v["elapsed_high_yr"])
        self.close(v["thermal_entropy_per_marker_kB"],D("1.10059e62"),"1e-5")
        self.close(v["emission_fraction_ceiling"],D("1.46222731256e-37"),"1e-10")

    def test_bound(self):
        upper=exchange.emission_bound()
        self.close(upper["power_fraction_upper"],D("2.07901e-23"),"1e-6")
        self.close(upper["time_upper_s"],D("4.75889e-6"),"1e-6")
        for f in map(D,("1",".01",".0001")):
            ref=exchange.emission_bound(temperature_limit=f)
            for j in range(12):
                t=Transfer(Hole(ref["critical_mass_kg"]*(D(".1")**j)/D(j+1)),load=D(j+1))
                light=con.hawking_source(t)
                self.assertLessEqual(light["allowed_by_vacuum_J"]/light["schwarz_power_W"],
                                     ref["time_upper_s"]*(1+D("1e-60")))

    def test_other_rulers(self):
        base=exchange.Layer().solve()
        for i in (-3,-1,0,1):
            link=Scenario(step=D(".5")).link(i)
            v=exchange.Layer(link).solve()
            for k in ("beta","number_scale","photon_scale","depth","emission_fraction_ceiling",
                      "thermal_entropy_per_marker_kB","survival"):
                self.close(base[k],v[k])
            self.close(base["elapsed_low_yr"]*D(".5")**i,v["elapsed_low_yr"])
            self.close(base["sample_energy_T_K"],v["sample_energy_T_K"]*D(".5")**i)

    def test_invalid(self):
        self.assertRaises(ValueError,exchange.Layer,Transfer(),D(2),D(1))
        self.assertRaises(ValueError,exchange.Layer,Transfer(Hole(spin=ONE)))
        self.assertRaises(ValueError,exchange.transfer_rate,D(".9"),ONE,ONE)
        self.assertEqual(exchange.transfer_rate(ONE,ONE,ONE),ZERO)
        self.assertRaises(ValueError,exchange.Layer(stop=D("1e11")).solve)
        self.assertRaises(ValueError,exchange.emission_bound,Transfer(),D(2))
        self.assertRaises(ValueError,exchange.emission_bound,Transfer(),D(".5"),ONE)
        self.assertRaises(ValueError,exchange.fraction,-ONE,ONE)


class Geometric(Check):
    def test_inventory(self):
        s=radii.summary(radii.check())
        self.assertEqual((s["elements"],s["available"],s["stable"],s["stable_elements"]),(118,99,250,80))
        self.assertEqual(s["widest_pair"],((1,1),(79,197)))
        self.assertTrue(D("9.99")<s["minimax_multiplicative"]<10)
        self.assertGreater(s["least_gap"][0],D("9.56e41"))

    def test_closed(self):
        self.assertEqual(radii.cover([(1,2,1,1),(2,3,2,3),(2,2,1,2)]),(3,2,2))
        self.assertRaises(ValueError,list,radii.windows(radii.check(),F(-1)))

    def test_sweep_vs_brute_force(self):
        for p,answer in ((0,(86,24)),(5,(109,27)),(20,(144,39)),(50,(202,58))):
            wins=list(radii.windows(radii.check(),F(p,100)))
            self.assertEqual(radii.cover(wins)[:2],answer)
            supports=[[z for a,b,z,_ in wins if a<=x<=b] for x,_,_,_ in wins]
            self.assertEqual((max(map(len,supports)),max(len(set(s)) for s in supports)),answer)


if __name__=="__main__":
    unittest.main()
