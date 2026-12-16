# SPDX-License-Identifier: Apache-2.0
"""Independent arithmetic, enumeration and individual-event checks."""
from __future__ import annotations

import csv
import io
import math
import random
from pathlib import Path
import unittest

import model as m


class Checks(unittest.TestCase):
    def test_known_angles(self):
        s=m.solve(2,0)
        self.assertAlmostEqual(s.area,1-math.sqrt(3)/2)
        self.assertAlmostEqual(s.peak_deg,math.degrees(math.asin(.25)))
        self.assertAlmostEqual(m.solve(2,.5).peak_deg,0.)
        self.assertAlmostEqual(m.solve(2,.2).peak_deg,8.87264551633)
        self.assertAlmostEqual(s.threshold,.39913592088)
        self.assertAlmostEqual(m.solve(2,.5,'random').threshold,.49294920966)
        self.assertLess(m.solve(2,.5).output,m.solve(1,.5).output)
        self.assertGreater(m.solve(2,.5).peak,m.solve(1,.5).peak)

    def test_same_site_control(self):
        self.assertAlmostEqual(m.local_peak(2,.5),17.0312484582)
        self.assertEqual(m.local_retry(0,.5),0.)
        for q in (.25,.7,1.,2.,4.):
            for r in (0.,.2,.5,.95):
                p=q*math.sin(math.radians(m.local_peak(q,r)))
                grid=max(m.local_retry(q*j/10000,r) for j in range(10001))
                self.assertAlmostEqual(m.local_retry(p,r),grid,places=6)
                self.assertGreater(m.local_peak(q,r),0.)

    def test_balance_and_extrema(self):
        for timing in ('regular','random'):
            for q in (.25,.5,.75,1.,1.2,2.,3.,4.,8.):
                for retry in (0,.2,.4,.5,.9,1.):
                    s=m.solve(q,retry,timing)
                    self.assertAlmostEqual(s.output+s.loss,math.pi*q/4)
                    self.assertAlmostEqual(s.extra,(s.extra+math.pi*q/4-s.output)*retry)
                    # Use a sweep without using the stationary-point formula.
                    grid=max(m.profile(q*i/10000,s.extra,timing) for i in range(10001))
                    self.assertLessEqual(grid,s.peak+1e-10)
                    self.assertLess(s.peak-grid,2e-7)
                    self.assertEqual(s.peak_deg==0,retry>=s.threshold)
                    self.assertAlmostEqual(m.cap_share(s,90),1.,places=8)

    def test_analytic_vs_direct_integrals(self):
        for q in (.12,.5,1.,2.,4.,8.,12.,15.,20.):
            c,h=m.first_pass(q,"regular")
            end=math.asin(min(1,1/q))
            for n,goal in enumerate([c,h]):
                got=m.simpson(lambda t:(q*math.sin(t))**n*(1-q*math.sin(t))*math.sin(t),0,end,1024)
                self.assertAlmostEqual(got,goal,places=10)

    def test_experiment(self):
        draws=200000
        rows=[]
        for timing in ('regular','random'):
            for retry in (0.,.2,.5):
                s=m.solve(2,retry,timing)
                run=m.sample(2,retry,timing,draws=draws,seed=7129+len(rows))
                self.assertEqual(run.accepted+run.lost,draws)
                for n,k,p in [(draws,run.accepted,s.output/(math.pi/2)),
                              (run.accepted,run.cap_hits,m.cap_share(s)),
                              (run.accepted,run.north,.5)]:
                    self.assertLessEqual(abs(k-n*p),6*math.sqrt(n*p*(1-p))+2)
                rows.append((timing,retry,draws,run.accepted,run.cap_hits,run.north))
        print("timing retry trials completed within_30deg north")
        for row in rows:
            print(*row)

    def test_both_outgoing(self):
        rng=random.Random(701)
        for _ in range(300):
            phase,delta=rng.uniform(-10,10),rng.uniform(-math.pi,math.pi)
            radius,distance=rng.random()+.2,rng.random()+.2
            a,b=rng.uniform(-3,3),rng.uniform(-3,3)
            def rotate(v):
                x,y,z=v
                X=math.cos(a)*x-math.sin(a)*y
                Y=math.sin(a)*x+math.cos(a)*y
                return X,math.cos(b)*Y-math.sin(b)*z,math.sin(b)*Y+math.cos(b)*z
            for side in [-1,1]:
                v=m.outgoing(phase,delta,radius,distance,side)
                truth=side*radius**2*distance*math.sin(delta)
                self.assertAlmostEqual(m.oriented_volume(*v),truth)
                self.assertAlmostEqual(m.oriented_volume(*map(rotate,v)),truth)
                reverse=m.outgoing(phase,-delta,radius,distance,side)
                self.assertAlmostEqual(m.oriented_volume(*reverse),-truth)
        self.assertEqual(m.oriented_volume(*m.outgoing(0,.5,0,1,1)),0.)

    def test_order_memory(self):
        s=m.solve(2,.5)
        self.assertEqual(m.ordered_profile(2,.5,1),s)
        self.assertAlmostEqual(m.ordered_profile(2,.5,.5).peak_deg,7.05218670277)
        self.assertEqual(m.ordered_profile(2,.5,.8).peak_deg,0.)
        self.assertAlmostEqual(s.threshold/.5,.79827184176)
        for mem in [0.,.1,.3,.5,.8,1.]:
            # Sum the series by number of returns, not the closed-form ratio.
            correct=m.ordered_profile(2,.5,mem)
            B=.5*mem*(math.pi/2-s.first)
            expected=sum(B*(.5*mem*(1-s.capacity))**j for j in range(100))
            self.assertAlmostEqual(correct.extra,expected)
            self.assertLessEqual(correct.output,s.output)

    def test_orientation_rule(self):
        for error in [0.,.01,.09,.15,.2,.24,.31,.5]:
            for start in [-1.,-.01,0.,.01,1.]:
                x=start
                for _ in range(2000):
                    x=m.step(x,error)
                self.assertAlmostEqual(x,m.direction_limit(start,error),places=10)
        self.assertEqual(m.direction_limit(.2,.25),0)
        self.assertLess(m.step(.2,.25),.2)
        self.assertEqual(m.step(0,0),0.)

    def test_motion(self):
        self.assertEqual(m.shift(50,50),0)
        self.assertEqual(m.shift(60,40),.2)
        self.assertEqual(m.shift(600,400),.2)
        for n in range(1,8):
            self.assertEqual(m.shell(n),sum(max(abs(i),abs(j),abs(k))==n
              for i in range(-n,n+1) for j in range(-n,n+1) for k in range(-n,n+1)))
        a,b=m.pair_shift(10,20,10,20,5,.4)
        c,d=m.pair_shift(100,20,100,20,5,.4)
        e,f=m.pair_shift(100,20,50,20,5,.4)
        self.assertAlmostEqual(a,c)
        self.assertAlmostEqual(e,.5*c)
        self.assertAlmostEqual(10*a+20*b,0)
        self.assertAlmostEqual(100*c+20*d,0)
        self.assertAlmostEqual(100*e+20*f,0)

    def test_offset(self):
        for u in (0.,.5,-.2,.99,1.,1.2):
            sites, low=m.min_sites(1,(u,.25))
            self.assertEqual(len(sites),2 if abs(u)<1 else 1)
            for x,y,z in sites:
                self.assertAlmostEqual(math.hypot(x,y,z),1.)
                self.assertAlmostEqual(math.hypot(u-y,x,.25),low)
        a,b=m.min_sites(1,(.5,0))[0]
        angle=math.degrees(math.acos(sum(i*j for i,j in zip(a,b))))
        self.assertAlmostEqual(angle,120)
        self.assertEqual(m.min_sites(0,(1,0)),((),1.))

    def test_null_case_and_inputs(self):
        s=m.solve(0.,1.)
        self.assertEqual((s.area,s.output,s.loss),(1.,0.,0.))
        self.assertTrue(math.isnan(s.peak_deg))
        for fn,args in [(m.solve,(-1,.5)),(m.solve,(1,1.1)),(m.solve,(1,.5,"oops")),
                        (m.step,(.9,.6)),(m.sample,(0.,.5)),(m.shift,(0,0)),
                        (m.min_sites,(1,(math.inf,.3))), (m.pair_shift,(1,2,3,4,1,.1))]:
            self.assertRaises(ValueError,fn,*args)

    def test_data(self):
        path=Path(__file__).with_name("profiles.csv")
        data=list(csv.reader(path.read_text(encoding='utf-8').splitlines()))
        ref=list(csv.reader(io.StringIO(m.table())))
        self.assertEqual(len(data),85)
        self.assertEqual(data[0],ref[0])
        for a,b in zip(data[1:],ref[1:]):
            self.assertEqual(len(a),len(b))
            for u,v in zip(a,b):
                self.assertTrue(u==v or math.isclose(float(u),float(v),rel_tol=2e-9))


if __name__=="__main__":
    unittest.main(verbosity=2)
