# SPDX-License-Identifier: Apache-2.0
"""Independent identities and regressions. No network, no scientific packages."""
from __future__ import annotations

from collections import Counter
import copy
from decimal import Decimal
from fractions import Fraction as F
import json
import math
from pathlib import Path
import unittest

import build
import attitude
import certificate
import charge
import coherent
import disk
import forces
import ions
import isobars
import kerr
import mass
import material
import neutral
import prediction
import resonator as ring
import response
import tumble
import model

HERE = Path(__file__).resolve().parent


class Light(unittest.TestCase):
    def test_formula_and_growth(self):
        for direction in (-1,1):
            for chi in (0,.01,.2,.5,.85,.99,.9999):
                r = kerr.radius(chi,direction)
                omega = direction/(r**1.5+direction*chi)
                delta = r*r-2*r+chi**2
                lam = abs(2*math.sqrt(3)*delta*omega/(r**1.5*(r-1)))
                self.assertAlmostEqual(omega,kerr.ray(chi,direction),places=13)
                self.assertAlmostEqual(kerr.lyapunov(r),lam,places=12)
                self.assertAlmostEqual(kerr.spin_square(r),chi*chi,places=12)
                if direction==1:
                    t = 2*math.pi/(omega-kerr.horizon(chi))
                    self.assertAlmostEqual(kerr.exponent(r,kerr.tracking(chi)),lam*t,places=9)

    def test_fixed_azimuth(self):
        for d,limit in ((1,1),(-1,3.5)):
            seq = [kerr.fixed(i/2000,d) for i in range(2001)]
            self.assertEqual(seq[0],0)
            self.assertEqual(seq[-1],limit)
            self.assertTrue(all(a<b for a,b in zip(seq,seq[1:])))

    def test_turns_not_phase(self):
        self.assertAlmostEqual(kerr.tracking(.9),8.2103109,places=7)
        for chi in (.3,.9,.998):
            h,o = kerr.horizon(chi),kerr.ray(chi)
            t = 2*math.pi/(o-h)
            m = 8
            self.assertAlmostEqual((m*o-m*h)*t,2*math.pi*m,places=11)
            self.assertEqual((m*h-m*h)*t,0)

    def test_entire_inverse_table(self):
        old = None
        for row in kerr.rows():
            z = row["z"]
            lo,hi = kerr.root_box(z)
            self.assertEqual(hi-lo,F(1,2**106))
            self.assertGreaterEqual(kerr.compare(lo,F(z,z+1)),0)
            self.assertLessEqual(kerr.compare(hi,F(z,z+1)),0)
            a,b,c = [row["tracking_spin_"+s] for s in ("low","center","high")]
            self.assertTrue(a<b<c)
            if old:
                self.assertEqual(a,old)
            self.assertAlmostEqual(kerr.tracking(float(b)),z,delta=1e-8)
            old = c

    def test_extreme_limit(self):
        r = kerr.centre(10**6)[1]
        limit = 4*math.pi*math.sqrt(3)/(2*math.sqrt(3)-3)
        self.assertAlmostEqual(kerr.exponent(r,10**6),limit,delta=.001)
        self.assertRaises(ValueError,kerr.tracking,1)
        self.assertRaises(ValueError,kerr.radius,-.01)
        self.assertRaises(ValueError,kerr.root_box,-1)
        self.assertRaises(ValueError,kerr.radius,.9,0)


class Ring(unittest.TestCase):
    def test_metric_equatorial_components(self):
        for chi,x in ((0,4),(.2,6),(.7,3),(.99,2.5)):
            r = ring.metric(chi,x,0 if x>2 else None)
            self.assertAlmostEqual(-r.lapse**2+r.radius**2*r.drag**2,-1+2/x)
            self.assertAlmostEqual(-r.radius**2*r.drag,-2*chi/x)
            u,m = 4.3,7
            self.assertAlmostEqual(r.mode(u,m)-r.omega*m,
                                   r.gap_scale*ring.energy(m,u,r.beta))

    def test_bounds(self):
        self.assertRaises(ValueError,ring.metric,0,2)
        self.assertRaises(ValueError,ring.metric,.99,80)
        self.assertRaises(ValueError,ring.minimum,-1,.4)
        self.assertRaises(ValueError,ring.energy,1,1,1)
        self.assertRaises(ValueError,ring.threshold,1,0)
        self.assertRaises(ValueError,ring.optimal,0,.6)
        self.assertRaises(ValueError,ring.probability,8,1,.3,.2)

    def test_vacuum_and_counterrotation(self):
        for beta in (0,.25,.9,.999):
            self.assertEqual(ring.minimum(0,beta),(0,))
        for u in (.5,5,9.1,30):
            self.assertEqual(ring.minimum(u,0),(0,))
            self.assertEqual(ring.minimum(u,-.8),
                             tuple(sorted(-k for k in ring.minimum(u,.8))))

    def test_closed_form_threshold(self):
        for beta in (.05,.3,math.sqrt(.5),.95):
            for m in range(119):
                u = ring.threshold(m,beta)
                self.assertAlmostEqual(ring.energy(m,u,beta),ring.energy(m+1,u,beta),
                                       delta=1e-12)
                self.assertEqual(ring.minimum(u,beta),(m,m+1))

    def test_optimal_gap(self):
        for m in range(1,119):
            beta = math.sqrt(.5)
            u,delta = ring.optimal(m,beta)
            self.assertEqual(ring.minimum(u,beta),(m,))
            for side in (-1,1):
                self.assertAlmostEqual(ring.energy(m+side,u,beta)-ring.energy(m,u,beta),
                                       delta,places=12)
            for v in (u-.1,u+.1):
                smallest = min(ring.energy(m+k,v,beta) for k in (-1,1))-ring.energy(m,v,beta)
                self.assertLess(smallest,delta)

    def test_partition_and_competing_state(self):
        chi,r = ring.example()
        self.assertAlmostEqual(chi,.3829232209197,places=12)
        for z in (1,8,79,118):
            beta,theta = r.beta,r.temperature/r.gap_scale
            u,gap = ring.optimal(z,beta)
            prob,tail = ring.probability(z,u,beta,theta)
            self.assertLess(tail,1.e-13)
            weights = [math.exp((ring.energy(z,u,beta)-ring.energy(m,u,beta))/theta)
                       for m in range(-200,501)]
            self.assertAlmostEqual(prob,1/math.fsum(weights),places=13)
            self.assertLess(prob,1/(1+math.exp(-gap/theta)))

    def test_local_geometry_only(self):
        _,r = ring.example()
        other = ring.Ring(r.radius,r.lapse,r.drag,r.omega,r.beta,0)
        for z in range(1,119):
            self.assertEqual(other.mode(10,z),r.mode(10,z))
            self.assertEqual(ring.minimum(z,r.beta),ring.minimum(z,other.beta))


class Field(unittest.TestCase):
    def test_poles_and_nearby_directions(self):
        for t in (0.,1e-14,1e-9,math.pi-1e-10,math.pi):
            x,y,z = charge.texture(1,t,0.35)
            self.assertAlmostEqual(x,math.sin(t)*math.cos(.35))
            self.assertAlmostEqual(y,math.sin(t)*math.sin(.35))
            self.assertAlmostEqual(z,math.cos(t))
            for b in (False,True):
                self.assertAlmostEqual(math.hypot(*charge.texture(118,t,.35,b)),1)
        self.assertEqual(charge.texture(3,math.pi,.35,True),(0.,0.,1.))

    def test_poles_can_change_degree(self):
        for z in (1,2,8,79,118):
            for back in (False,True):
                def f(theta,phi):
                    return charge.texture(z,theta,phi,back)
                self.assertAlmostEqual(charge.equator(f,4*z+4),z)
                self.assertAlmostEqual(charge.surface_degree(f,16,4*z+4),0 if back else z)

    def test_screening_and_splitting(self):
        for r,expected in ((.5,2),(1.,1),(1.5,0)):
            self.assertAlmostEqual(charge.enclosing(2,r,(.75,-1.25j)),expected,places=10)
        for r,expected in ((.25,0),(1.,3)):
            self.assertAlmostEqual(charge.enclosing(3,r,split=.125),expected,places=10)
        self.assertRaises(ValueError,charge.defect,1.,0.,0.,1,(1,))
        self.assertRaises(ValueError,charge.equator,lambda a,b:charge.texture(8,a,b),16)

    def test_he_quadrupole(self):
        self.assertAlmostEqual(charge.moment(2),math.pi-3,places=12)
        self.assertAlmostEqual(charge.quadrupole(1),0)
        self.assertAlmostEqual(charge.quadrupole(2),2.5*(3*math.pi-10),places=12)
        vals = [charge.moment(z) for z in (1,2,8,79,118)]
        self.assertTrue(all(a>b>0 for a,b in zip(vals,vals[1:])))
        for z in (2,8,79,118):
            self.assertAlmostEqual(charge.moment(z),charge.moment(z,2048),places=12)

    def test_quadratic_penalty(self):
        trials = {(z,k):charge.split_gain(z,k,6962,1)
                  for z in range(2,119) for k in range(1,z)}
        self.assertEqual(max(trials.values()),0)
        self.assertEqual([pair for pair in trials if trials[pair]==0],[(118,59)])

    def test_induced_inertia(self):
        for m in (1.,1.e25,1.e-25):
            r = forces.G*m/(3*forces.C**2)
            g = math.sqrt(4*math.pi*forces.G)*m
            self.assertAlmostEqual(forces.inertia(g,r,forces.C)/m,1)
            self.assertAlmostEqual(forces.induced_fraction(m,6*r),1/6)
        self.assertAlmostEqual(forces.induced_fraction(forces.H_MASS,forces.BOHR)*1e45,
                               7.82845698,places=7)
        self.assertAlmostEqual(forces.co_moving_trace(2,7,10,3)*3**2/2,14/(40*math.pi))

    def test_sign_and_mixture(self):
        self.assertEqual(forces.dipole(1,3,2,2),0)
        self.assertEqual(forces.dipole(1,3,2,-2),-forces.dipole(1,3,-2,2))
        self.assertLess(float(forces.mixture()),7.e-14)
        self.assertAlmostEqual(forces.echo_delay(1e-10),91.330815,places=6)
        self.assertRaises(ValueError,forces.echo_delay,.5)

    def test_rank_obstruction(self):
        for m,q,n,s in ((1,0,1,1),(3,2,5,9),(7,2,14,4)):
            self.assertEqual(forces.matrix_det((m,q),(n,s),2,7),-14*(m*s-n*q)**2)
        self.assertEqual(forces.dimensions(3,2),(24,8,3,1,12))


class Direction(unittest.TestCase):
    def test_exact_even_moments(self):
        for i in range(4):
            self.assertEqual(disk.axis_moment(i),F(1,2*i+1))
            self.assertEqual(disk.ring_moment(i),F(1,2*i+1))
        self.assertEqual(F(1,9)-disk.ring_moment(4),F(1,630))
        self.assertEqual(disk.ring_moment(2,lambda j:F(1,3)**j),F(1,6))

    def test_every_monomial(self):
        grid = list(disk.nodes())
        self.assertEqual(len(grid),98)
        self.assertAlmostEqual(sum(w for p,w in grid),1)
        for p,w in grid:
            self.assertAlmostEqual(sum(x*x for x in p),1)
        data = list(disk.moments(grid))
        self.assertEqual(len(data),84)
        self.assertLess(max(abs(x-y) for n,x,y in data),5e-15)

    def test_angular_gram(self):
        g = disk.gram(disk.nodes())
        self.assertEqual(len(g),16)
        for i,a in enumerate(g):
            self.assertGreater(a[i],0)
            self.assertLess(max(abs(t) for j,t in enumerate(a) if j!=i),2e-14)
        self.assertAlmostEqual(g[1][1],1/3)
        self.assertAlmostEqual(g[4][4],1/15)
        self.assertAlmostEqual(g[13][13],1/105)

    def test_euler_obstruction(self):
        for i in range(101):
            v,w = disk.euler_moments(i/100,256)
            self.assertGreaterEqual(v,.5-1e-14)
            self.assertLessEqual(w,1.5*v*v+1e-14)
        self.assertEqual(F(1,5)-F(3,16),F(1,80))

    def test_sp3(self):
        m = disk.tetra_projection(math.sqrt(1/3))
        for i,row in enumerate(m):
            for j,a in enumerate(row):
                self.assertAlmostEqual(a,float(i==j),places=14)
        self.assertGreater(abs(disk.tetra_projection(.1)[0][2]),.1)


class FreeRotation(unittest.TestCase):
    def test_small_tilt_obstruction(self):
        t = F(1,20)
        d = t*F(2,3)/(1-2*t)
        self.assertEqual(d,F(1,27))
        self.assertEqual(F(1,6)+(1+t)*d-F(9,2)*d*d,F(323,1620))
        self.assertLess(F(323,1620),F(1,5))

    def test_integral_bounds(self):
        # A longer sum must still be inside the coarser positive-tail enclosure.
        c = tumble.val(1)/2
        a,b = [tumble.integrals(tumble.Jet(c,{0:tumble.val(1)}),5,n) for n in (25,90)]
        for v,w in zip(a,b):
            self.assertTrue(w.x.inside(v.x))
            self.assertTrue(w.d[0].inside(v.d[0]))
        with self.assertRaises(ValueError):
            tumble.integrals(tumble.val(1),3)
        for i,k in enumerate(tumble.coefficients(50)):
            self.assertLessEqual(k.lo*4**i,math.comb(2*i,i)*tumble.SCALE)
            self.assertGreaterEqual(k.hi*4**i,math.comb(2*i,i)*tumble.SCALE)

    def test_three_certificates(self):
        for n,near,q,s,sign in [(3,False,7.e-8,2.1e-15,-1),
                                (4,False,3.4e-7,9.6e-15,1),
                                (4,True,9.3e-6,4.1e-15,1)]:
            proof = tumble.prove(n,tumble.center(n,near))
            self.assertLess(proof.ratio/tumble.SCALE,q)
            self.assertLess(proof.shift/tumble.SCALE,s)
            self.assertGreater((sign*proof.next_error).lo,0)
            self.assertLess(2*proof.duration.hi,proof.turns*tumble.SCALE)
            case = attitude.setup(n,near)
            self.assertAlmostEqual(float(proof.duration),case.period/(2*math.pi),places=8)

    def test_modified_parameters_fail(self):
        for n in (3,4):
            x = tumble.center(n)
            x[0] += tumble.val(1)/100
            with self.assertRaises(ArithmeticError):
                tumble.prove(n,x)
            x[0] = tumble.val(1)
            with self.assertRaises(ValueError):
                tumble.prove(n,x)

    def test_time_and_tilt(self):
        for n,near in [(3,False),(4,False),(4,True)]:
            case = attitude.setup(n,near)
            self.assertAlmostEqual(math.hypot(*case.normal),1,places=13)
            i,j,k = [1/r for r in case.inverse]
            self.assertLess(i,j)
            self.assertLess(j,k)
            self.assertLess(k,i+j)
            self.assertAlmostEqual(attitude.vertical(case),1/3,places=12)
            self.assertGreater(abs(attitude.vertical(attitude.tilted(case,1))-1/3),.0003)

    def test_independent_pose(self):
        case = attitude.setup(3)
        # Regression guard for the direction of the spatial phase advance.
        result = attitude.compare(case,1024)
        self.assertLess(result["pose"],2.e-5)
        self.assertLess(result["moment"],1.e-7)
        self.assertLess(result["energy"],2.e-8)
        self.assertAlmostEqual(result["peak"],.75848366,places=6)


class JointRing(unittest.TestCase):
    def test_azimuth_rate_and_cost(self):
        for s in (-1.,-.3,.035,.340,.861,1.):
            avg,cost = coherent.phase_check(s)
            self.assertAlmostEqual(avg,math.copysign(1,s),places=12)
            self.assertAlmostEqual(cost,(1+s*s)/(2*abs(s)),places=11)
        with self.assertRaises(ValueError):
            coherent.local_phase(0,0)

    def test_two_tilt_bounds(self):
        a,b,ratio,drive,cost = map(float,coherent.bounds())
        self.assertGreater(ratio,5/3)
        self.assertLess(drive/math.sqrt(2),math.sqrt(2)-1)
        self.assertAlmostEqual(math.sqrt(cost-1),.64938317033,places=10)
        for s in (a,b):
            self.assertEqual(ring.minimum(3.8,.4*s),(1,))
        for p in (1,2,3):
            mean = sum(v**p*w for v,w in disk.tilts())
            self.assertAlmostEqual(mean,1/(2*p+1))

    def test_transverse_visibilities(self):
        for m in (1,6,8,79,118):
            for s in (0.,.34,.95,1.):
                amp = coherent.weakest(m,s)
                surface = charge.texture(m,math.asin(s),0.)
                self.assertAlmostEqual(amp,surface[0],delta=max(amp*1.e-12,1.e-260))

    def test_fixed_axis_crossings(self):
        self.assertLess(coherent.half_bound().hi*3,tumble.SCALE)
        for (order,near),expected in zip(coherent.EXAMPLES,(-1,1,-1),strict=True):
            delta,avg = coherent.scenario(order,near)
            self.assertGreater((delta*expected).lo,0)
            case = attitude.setup(order,near)
            values = [attitude.rotate(q,case.normal)[2] for t,q in attitude.orbit(case,4096)
                      if t<4096]
            self.assertEqual(1 if min(values)>0 else -1,expected)
            self.assertAlmostEqual(sum(values)/len(values),float(avg),places=6)

    def test_projected_assignments(self):
        import csv
        data = [tuple(map(int,row[2:])) for row in list(csv.reader(coherent.table().splitlines()))[1:]]
        self.assertEqual(len(data),118)
        self.assertEqual(data[7],(8,1,3,2,3))
        self.assertEqual(data[78],(79,14,30,23,31))
        s = [1.]+[float(coherent.scenario(*key)[1]) for key in coherent.EXAMPLES]
        s.append(float(coherent.bounds()[3]))
        for u,row in enumerate(data,1):
            for j,c in zip(row,s,strict=True):
                self.assertEqual((j,),ring.minimum(u,c/math.sqrt(2)))

    def test_uncertain_winner_rejected(self):
        s = tumble.SCALE
        with self.assertRaises(ArithmeticError):
            coherent.certified_mode(1,tumble.Box(4*s//10,5*s//10))
        with self.assertRaises(ValueError):
            coherent.certified_mode(1,tumble.val(1))


class Mass(unittest.TestCase):
    def test_independent_interval_proof(self):
        for edition in (2020,2026):
            samples = [mass.Box(int(row["z"]),int(row["a"]),
                       F(int(row["lower"]),mass.STEPS),F(int(row["upper"]),mass.STEPS))
                       for row in build.rows("enclosures.csv") if row["year"]==str(edition)]
            results = mass.bound(samples)
            self.assertEqual(results["max_stable_count"],52)
            self.assertEqual(results["max_element_count"],37)
            self.assertEqual(results["monotone_best"],194)
            self.assertEqual(results["limiting_pairs"],[[20,40],[80,204]])
            self.assertGreater(float(results["scale_floor"]),1.2359)
            self.assertEqual(sum(t.covers(mass.K_ALL) for t in samples),30)

    def test_open_ties_and_label_union(self):
        entries = [(0,2,5),(1,2,5),(2,4,6),(2,4,7),(5,6,5)]
        self.assertEqual(mass.by_sweep(entries),(2,2))
        self.assertEqual(mass.disjoint_rows(mass.united(entries)),2)
        unit = mass.Box(1,1,F(1),F(1))
        self.assertFalse(unit.covers(F(1,8)))
        self.assertTrue(unit.covers(F(1,8)+F(1,1000000)))
        self.assertFalse(unit.covers(F(17,8)))

    def test_formula_matches_rotor(self):
        for z in range(1,119):
            for b in (F(1,8),F(1,20),F(1,5)):
                beta = math.sqrt(4*b)
                for k in (mass.K_ALL,mass.K_COUNT):
                    for a in (z,2*z+2,round(2.5*z)):
                        x = F(1000*a+5,1000)
                        u = float(x)*math.sqrt(float(k)*(1-beta**2))/beta
                        self.assertEqual(mass.Box(z,a,x,x).covers(k,b),ring.minimum(u,beta)==(z,))

    def test_known_exceptions(self):
        rows = build.join()
        self.assertEqual(rows[7]["at16"],["19","20","21"])
        self.assertEqual([r[0] for r in rows[7]["m"]],[16,17,18])
        self.assertEqual(rows[78]["at16"],["197","198"])
        self.assertEqual(rows[117]["estimate"],rows[117]["at16"])
        self.assertEqual(len({(d["x"],d["y"]) for d in rows}),118)
        self.assertEqual(len({d["s"] for d in rows}),118)

    def test_integer_enclosures(self):
        for n in (0,1,2,26,27,28,10**60-1,10**60,10**60+1):
            d = isobars.root3(n)
            self.assertTrue(d**3<=n<(d+1)**3)
        x = isobars.Bound(-1,3)
        self.assertEqual(x.scaled(-3,2),(-5,2))

    def test_isobar_scores(self):
        st = isobars.known()
        result = isobars.checks(st)
        self.assertEqual([w[1] for w in result],[124,167,168,171])
        self.assertEqual([w[2] for w in result],[124,197,198,203])
        self.assertEqual([w[4] for w in result],[None,None,168,171])
        added = [(z,a) for z,a in st if isobars.winner(a,"rotor")==z and isobars.winner(a)!=z]
        self.assertEqual(added,[(36,83)])
        self.assertEqual(isobars.ceiling([(z,a) for z,a in st if a!=83],"rotor"),167)
        self.assertIsNone(isobars.relaxed_interval(50,112))
        self.assertEqual(isobars.winner(197),79)


class Atoms(unittest.TestCase):
    def test_changed_atoms(self):
        cases = list(neutral.table())
        self.assertEqual([r["z"] for r in cases if r["moved"]],
                         [41,44,45,46,58,74,78,90,91,92,93,103,106,111])
        self.assertEqual(Counter(r["basis"] for r in cases[:108]),
                         Counter(fixed=21,implied=61,necessary=26))
        self.assertEqual(cases[57]["term"],"3H° 4")
        self.assertEqual(cases[102]["fitted"],"[Rn] 5f¹⁴ 7s² 7p¹")
        self.assertEqual(cases[110]["fitted"],"[Rn] 5f¹⁴ 6d⁹ 7s²")
        self.assertFalse(any(r["comparison"]=="in_sample" for r in cases[108:]))

    def test_capacity_and_no_ties(self):
        for z in range(119):
            for q in range(z+1):
                t = response.occupancy(z,q)
                self.assertEqual(sum(t.values()),z-q)
                for b,v in t.items():
                    self.assertTrue(0<v<=model.capacity(b))
        self.assertRaises(ValueError,response.occupancy,119)
        self.assertRaises(ValueError,response.occupancy,8,9)
        self.assertRaises(ArithmeticError,response.occupancy,41,0,{"s":(0,)*7})

    def test_concavity(self):
        for z in (41,44,45,78,58,91,92,93):
            c = response.active(z)
            k = response.occupancy(z)[str(c.n)+"d"]
            values = [model.pair_cost(c.total,k+i,c.kind,0) for i in (-1,0,1)]
            self.assertLess(values[0]+values[2]-2*values[1],0)

    def test_examples(self):
        def values(z):
            items = response.active(z).ranked()
            return sorted((c.d,v) for v,c in items if not c.p)
        self.assertEqual(values(41),[(3,-63),(4,-64),(5,-55)])
        self.assertEqual(values(58),[(0,20),(1,16),(2,29)])
        self.assertEqual(values(90),[(0,20),(1,-5),(2,-12)])

    def test_essential_rows(self):
        proofs = certificate.read()
        anchored = set()
        for key,item in proofs.items():
            result = certificate.verify(key,item)
            self.assertEqual(result["extreme"],16 if key=="s" else 11)
            anchored.update(result["not_forced"])
            owners = certificate.constraints(key)
            for idx,w in zip(item["extremes"],item["separators"]):
                target, = owners[list(owners)[idx]]
                changed = [z for z in range(1,109)
                           if response.occupancy(z,0,{**response.WEIGHTS,key:w})
                           !=response.occupancy(z)]
                self.assertEqual(changed,[target])
        self.assertEqual(len(anchored),26)

    def test_forged_certificate_fails(self):
        p = copy.deepcopy(certificate.read()["f"])
        p["separators"][0] = list(response.WEIGHTS["f"])
        self.assertRaises(ValueError,certificate.verify,"f",p)
        p = certificate.read()["s"]
        cert = next(c for c in p["positive"] if c)
        cert[0] += 1
        self.assertRaises(ValueError,certificate.verify,"s",p)

    def test_q_crossing(self):
        for q in prediction.PRIMARY:
            s = prediction.sequence(q)
            self.assertLess(s.index("4f"),s.index("5s"))
            self.assertEqual(s[78],"5f" if q>=21 else "6s")
            # The frozen program returns only the first 91 slots.
            # Once 5f comes first, the 6s band starts beyond this list.
            if q>=21:
                self.assertNotIn("6s",s)
            else:
                self.assertLess(s.index("6s"),s.index("5f"))
            for n in range(1,109-q):
                self.assertEqual(sum(prediction.predict(n,q).values()),n)
        self.assertRaises(ValueError,prediction.sequence,16)
        self.assertRaises(ValueError,prediction.sequence,41)
        self.assertRaises(ValueError,prediction.predict,92,17)

    def test_common_subset(self):
        for q in prediction.STRESS:
            for n in range(47,68):
                self.assertEqual(prediction.predict(n,q),prediction.predict(n,q,True))
        for n in range(1,47):
            for q in prediction.PRIMARY:
                self.assertEqual(model.occupancy(n+q,q),prediction.predict(n,q))

    def test_energy_scale(self):
        pred = prediction.forecast(1,20,Decimal("144"),Decimal("256"))
        self.assertEqual(pred["secant"],400)
        self.assertEqual(pred["mixed"],pred["radial"])
        self.assertAlmostEqual(float(pred["mixed"]),(16+4*math.sqrt(float(prediction.RYDBERG)))**2)

    def test_q_regression(self):
        raw = json.loads(ions.STORED.read_text(encoding="utf8"))
        csv_text = ions.PEAKS.read_text(encoding="utf8")
        ions.verify(raw,csv_text)
        self.assertEqual(raw["primary"]["all"]["mixed"]["exact"],555)
        self.assertEqual(raw["primary"]["all"]["copy16"]["exact"],564)
        self.assertEqual(raw["stress"]["all"]["radial"]["exact"],357)
        self.assertEqual(raw["energy"]["all"]["rows"],582)
        self.assertEqual(raw["peaks"]["different"]["proposed_result"],{"hit":2,"incomplete":5})
        raw["energy"]["all"]["rows"] += 1
        self.assertRaises(ValueError,ions.verify,raw,csv_text)


class Materials(unittest.TestCase):
    def test_two_pressures(self):
        h,t = material.boiling()
        self.assertAlmostEqual(t,89.9760274,places=6)
        self.assertAlmostEqual(h,7301.41204,places=3)
        self.assertAlmostEqual(material.boiling(p=material.vapor(70))[1],70)
        self.assertRaises(ValueError,material.vapor,293.15)
        self.assertRaises(ValueError,material.boiling,90,70)

    def test_oxygen_energies(self):
        positive,neutral_d,negative = material.oxygen()
        self.assertGreater(positive,neutral_d)
        self.assertGreater(neutral_d,negative)
        self.assertAlmostEqual(positive+negative-2*neutral_d,.53536)

    def test_gold_oxidation(self):
        self.assertGreater(material.redox("Au")[1],0)
        self.assertLess(material.redox("Ag")[1],0)
        self.assertAlmostEqual(material.redox("Au")[1],77.86366302)

    def test_gold_nuclear(self):
        release = material.gold_release()
        self.assertLess(release["capture"],0)
        self.assertLess(release["beta_minus"],0)
        q = release["alpha"]
        self.assertAlmostEqual(q,.97161964,places=8)
        r,b,y = material.barrier(q)
        self.assertAlmostEqual(y,-99.82103,places=4)
        # Independent quadrature after r=b*sin^2(t).
        start = math.asin(math.sqrt(r/b))
        h = (math.pi/2-start)/4096
        integral = h*sum(2*b*math.sqrt(q)*math.cos(start+(i+.5)*h)**2 for i in range(4096))
        check = -2*math.sqrt(2*material.U_C2*4*193/197)*integral/(material.HBARC*math.log(10))
        self.assertAlmostEqual(y,check,places=5)
        self.assertRaises(ValueError,material.barrier,0)
        self.assertRaises(ValueError,material.barrier,100)


if __name__=="__main__":
    unittest.main(verbosity=1)
