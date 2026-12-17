# SPDX-License-Identifier: Apache-2.0
"""Offline checks. No private files, network access or third-party packages."""
from collections import Counter
from decimal import Decimal
from fractions import Fraction as F
from itertools import combinations
from cmath import exp as cexp
from math import cos, fsum, log, pi, sin
import csv
import io
import re
import unittest
import xml.etree.ElementTree as ET

from bounds import gap_peaks, joint_interval, marginal, order_interval, ordered_bands, slip, strength_ratio
from build import atlas, csv_table, periodic, records
from compare import MODES, peak, saved, unrestricted
from contact import GAS, gains, energies, open_bands, scan, threshold, winner
from contact_proof import certificate
from formation import cold_choice, histogram, minimize, text_probability
from dimer import levels, midpoint_check, mixing_window, solve
from model import (MAX_Z, SHIFT, STIFF, TAU, anisotropy, capacity, closures, cost, distance,
                   indices, initial, key, label, occupancy, pair_cost, relax, sectors, winding)
from readout import estimate, fit, features, period
from reference import Atom, ROOT, clean, expand, names, number, read, records as source_records
from signals import linear_with_flips, readout_limits, threshold as flip_threshold
from turning import excess, parse, predict


class Formation(unittest.TestCase):
    def test_every_interval_and_tie(self):
        for z in range(1,119):
            for dx in (F(-49,100), F(0), F(49,100)):
                self.assertEqual(cold_choice(z+dx),(z,))
                self.assertEqual(cold_choice(-z-dx),(-z,))
            self.assertEqual(cold_choice(z-F(1,2)),(z-1,z))
        self.assertEqual(cold_choice("118.5",239),(118,119))
        self.assertEqual(cold_choice("0.3"),(0,))
        self.assertRaises(ValueError,cold_choice,"118.5",237)
        self.assertEqual(cold_choice("8.5"),(8,9))
        self.assertEqual(cold_choice("78.8"),(79,))

    def test_nonuniform(self):
        a=[F(1,5),F(3,20),F(1,8),F(1,4),F(2,9)]
        k=[1,2,3,4,5]
        x,y=minimize(a,k,1)
        self.assertEqual(sum(x),1)
        self.assertEqual(len({(u-v)*h for u,v,h in zip(x,a,k)}),1)
        def energy(v):
            return sum(h*(d-r)**2 for d,r,h in zip(v,a,k))/2
        self.assertEqual(energy(x),y)
        for i,j in combinations(range(5),2):
            e=list(x)
            e[i]+=F(1,100)
            e[j]-=F(1,100)
            self.assertGreater(energy(e),y)
        self.assertRaises(ValueError,minimize,[0]*4,[1]*4,2)
        self.assertRaises(ValueError,minimize,[0]*3,[1,-1,1],0)

    def test_oxygen_and_fluorine(self):
        a=[F(41,5*237)]*237
        x,e8=minimize(a,[1]*237,8)
        y,e9=minimize(a,[1]*237,9)
        self.assertEqual(e8/e9,F(1,16))
        self.assertEqual(set(x),{F(8,237)})
        self.assertEqual(set(y),{F(9,237)})

    def test_random_domains(self):
        self.assertEqual(histogram(3),(F(3,4),F(1,4)))
        self.assertEqual(histogram(4),(F(2,3),F(1,3)))
        for m in (*range(3,22),237,475):
            p=histogram(m)
            self.assertEqual(sum(p),1)
            self.assertTrue(all(t>0 for t in p))
            self.assertEqual(sum(z*z*t for z,t in enumerate(p)),F(m,12))
            self.assertEqual(tuple(sorted(p[1:],reverse=True)),p[1:])
        self.assertEqual(text_probability(histogram(237)[118]),"1.440512E-530")
        self.assertEqual(text_probability(histogram(475)[79]),"4.895391E-37")
        self.assertLess(histogram(237)[8],histogram(237)[3])


class Identity(unittest.TestCase):
    def test_winding_all(self):
        for z in range(1, 119):
            theta = [2*pi*i/237 for i in range(237)]
            phase = [z*x+0.1*sin(x)+3.4 for x in theta]
            self.assertEqual(winding(phase), z)
            self.assertEqual(winding(phase[::-1]), -z)
            far = [p-z*x for p, x in zip(phase, theta)]
            self.assertEqual(winding(far), 0)

    def test_ambiguous_and_alias(self):
        for bad in ([0, 1], [0, pi, 1], [2*pi*118*i/236 for i in range(236)]):
            self.assertRaises(ValueError, winding, bad)
        self.assertEqual(winding([2*pi*118*i/235 for i in range(235)]), -117)

    def test_slip(self):
        for z in range(1, 119):
            m = 237
            low = F(4*z*z, m)
            edge = 1+F((2*z-1)**2, m-1)
            self.assertEqual(edge-low, slip(m,z))
            self.assertGreater(slip(m,z), 0)
        self.assertEqual(slip(237,118), F(1,55932))
        self.assertRaises(ValueError, slip, 236, 118)

    def test_restoring_charge(self):
        costs = [marginal(i) for i in range(1,119)]
        self.assertEqual(max(costs), F(27,4))
        for z in range(1,119):
            for gamma in (F(7), costs[z-1]):
                # first difference on both sides of N=Z
                self.assertEqual(costs[z-1]-gamma < 0, gamma == 7)
                self.assertGreater(gamma + cost("8s"), 0)

    def test_linear_energy_failure(self):
        self.assertEqual(marginal(11)-marginal(10), F(1,4))
        self.assertEqual(marginal(13)-marginal(12), F(3,4))
        for tau in (F(167,100), F(7,4), F(199,100)):
            self.assertGreater(cost("3p", tau)-cost("3s", tau),
                               cost("3s",tau)-cost("2p",tau))


class Spectrum(unittest.TestCase):
    def test_sphere_eigenvalues(self):
        # Zonal input P_l(x), recorded on the axis. Independent quadrature.
        a, count = .42, 4096
        def value(x, ell):
            v, w = 1., x
            for j in range(ell):
                v, w = w, ((2*j+3)*x*w-(j+1)*v)/(j+2)
            return v*(1-a*a)/(2*(1-2*a*x+a*a)**1.5)

        for ell in range(6):
            y = [value(-1+2*i/count,ell) for i in range(count+1)]
            integral = 2*(y[0]+y[-1]+4*fsum(y[1:-1:2])+2*fsum(y[2:-1:2]))/(3*count)
            self.assertAlmostEqual(integral, a**ell, places=10)

    def test_circle_eigenvalues(self):
        b = .63
        for r in range(9):
            theta = [2*pi*i/512 for i in range(512)]
            v = fsum((1-b*b)*cos(r*t)/(1-2*b*cos(t)+b*b) for t in theta)/len(theta)
            self.assertAlmostEqual(v, b**r, places=12)
            a = b**(7/8)
            for ell in range(5):
                loss = -log(a**(2*ell)*b**r)/abs(log(b))
                self.assertAlmostEqual(loss, float(cost(label(r,ell))), places=12)

    def test_count_by_n(self):
        for n in range(1,8):
            self.assertEqual(sum(capacity(label(n-1-l,l)) for l in range(n)), 2*n*n)
        self.assertEqual([capacity(label(0,l)) for l in range(5)], [2,6,10,14,18])
        self.assertRaises(ValueError, indices,"2d")

    def test_interval(self):
        self.assertEqual(order_interval(),((F(5,3),F(2)),
                         [(-5,3),(-3,2),(-1,1),(1,0),(2,-1)]))
        self.assertEqual(cost("6s",F(5,3)), cost("4f",F(5,3)))
        self.assertEqual(cost("2p",F(2)), cost("3s",F(2)))
        self.assertEqual(cost("8s"), cost("5g"))
        self.assertEqual(capacity("8s")+capacity("5g"),20)
        interval, lines = order_interval()
        self.assertEqual(min(r+TAU*l for r,l in lines),F(1,4))

    def test_periods(self):
        self.assertEqual(closures(), ((2,2),(10,8),(18,8),(36,18),(54,18),(86,32),(118,32)))
        # Compare the first 118 positions to a distinct (n+ell,n) construction.
        bands = [label(n-l-1,l) for n in range(1,10) for l in range(n)]
        bands.sort(key=lambda b:(sum(key(b)),key(b)[0]))
        self.assertEqual(ordered_bands(),bands[:19])
        self.assertEqual(sum(map(capacity,bands[:19])),118)
        self.assertEqual(sectors(initial(118)), (2,8,18,32,32,18,8))

    def test_unseen_bands_and_copies(self):
        for q in (0,1,2):
            # Deliberately include many more lags and angular orders.
            slots = sorted((F(8*r+14*l+5*int(l==0 and s<q),8), label(r,l))
                           for r in range(21) for l in range(10) for s in (0,1)
                           for _ in range(2*l+1))
            for n in range(1,119):
                self.assertEqual(initial(n,q),Counter(b for _,b in slots[:n]))
                a,b = slots[n-1:n+1]
                self.assertTrue(a[0]<b[0] or a[1]==b[1])

    def test_ablation(self):
        self.assertEqual(len(set(ordered_bands())),19)
        self.assertLess(cost("4s"),cost("3d"))
        self.assertLess(cost("3d"),cost("4s")+SHIFT)
        self.assertLess(cost("4s")+SHIFT,cost("4p"))
        self.assertLess(cost("3s",F(21,10)),cost("2p",F(21,10)))
        self.assertLess(cost("4f",F(3,2)),cost("6s",F(3,2)))


class Readout(unittest.TestCase):
    def test_orientation_classes(self):
        # Shearing and rotating an ordered pair leave the sign unchanged.
        for u,v in ((1+2j,3+1j),(1j,-1),(3j,2-1j)):
            a=(u.conjugate()*v).imag
            self.assertNotEqual(a,0)
            for i in range(20):
                w=cexp(.37j*i)
                p,q=w*u,w*(v-i*u)
                self.assertAlmostEqual((p.conjugate()*q).imag,a)

    def test_area_and_product(self):
        # Two unit records in the first three modes. The first two are lossless.
        first,second,third=1,1,.5
        for i in range(17):
            u=(cos(i),sin(i),0.)
            v=(0.,cos(2*i),sin(2*i))
            def sqarea(x,y):
                return sum((x[r]*y[s]-x[s]*y[r])**2 for r,s in combinations(range(3),2))
            lam=(first,second,third)
            p=[x*y for x,y in zip(u,lam)]
            q=[x*y for x,y in zip(v,lam)]
            self.assertAlmostEqual(sqarea(u,v),1-sum(x*y for x,y in zip(u,v))**2)
            self.assertLessEqual(sqarea(p,q),sqarea(u,v)+1.e-13)
        self.assertEqual(sqarea(u,u),0)
        self.assertEqual(sqarea((1,0,0),(0,1,0)),1)

    def test_equal_amplitude(self):
        for z in range(1,119):
            worst,s=readout_limits(z)
            self.assertGreaterEqual(s,worst)
            self.assertLessEqual(s,1)
        self.assertAlmostEqual(readout_limits(118)[1],.01939312)
        for n in (2,8,19):
            _,s=readout_limits(n)
            lam=[.5**float(marginal(i+1)) for i in range(n)]
            columns=[[cexp(2j*pi*i*k/n)/n**.5 for i in range(n)] for k in range(n)]
            for j,col in enumerate(columns):
                v=[s*x/y for x,y in zip(col,lam)]
                self.assertAlmostEqual(sum(abs(x)**2 for x in v),1)
                for k,decoder in enumerate(columns):
                    out=sum(x*t*y.conjugate() for x,t,y in zip(v,lam,decoder))
                    self.assertAlmostEqual(out,s if j==k else 0)

    def test_order_flips(self):
        p0=flip_threshold()
        self.assertAlmostEqual(p0,.07955179)
        self.assertLess(flip_threshold(repetitions=2),p0)
        for z in range(1,119):
            for p in (0,F(1,20),F(7955,100000)):
                self.assertEqual(linear_with_flips(z,p),initial(z))
        self.assertEqual(linear_with_flips(8,F(1,10)),
                         {"1s":2,"2s":2,"2p":3,"3s":1})
        self.assertEqual(linear_with_flips(8,F(7956,100000)),linear_with_flips(8,F(1,10)))
        # Exact tie when (1-2p)^4=b.
        self.assertRaises(ValueError,linear_with_flips,8,F(1,10),F(4,5)**4)
        self.assertRaises(ValueError,linear_with_flips,8,F(1,2))
        self.assertRaises(ValueError,readout_limits,0)


class Occupation(unittest.TestCase):
    def test_conservation(self):
        for z in range(MAX_Z+1):
            for q in range(min(z,8)+1):
                for mode in MODES:
                    m = occupancy(z,q,mode)
                    self.assertEqual(sum(m.values()),z-q)
                    self.assertTrue(all(0<k<=capacity(b) for b,k in m.items()))
                    self.assertEqual(sum(sectors(m)),z-q)
                self.assertEqual(occupancy(z,z),{})

    def test_bad_inputs(self):
        for z,q in [(2.0,0),(-1,0),(119,0),(3,4),(1,-1),(1,True)]:
            self.assertRaises(ValueError,occupancy,z,q)
        self.assertRaises(ValueError,occupancy,3,0,"exception")
        self.assertRaises(ValueError,distance,{"1s":1},{"1s":2})
        self.assertRaises(ValueError,initial,119)
        self.assertRaises(ValueError,anisotropy,7,1)

    def test_two_copies(self):
        for ell in range(5):
            g = 2*ell+1
            for n in range(2*g+1):
                def part(h):
                    return F(h*(g-h),g)
                candidates=range(max(0,n-g),min(n,g)+1)
                scores=[part(h)+part(n-h) for h in candidates]
                self.assertEqual(min(scores),anisotropy(n,ell))
                self.assertEqual(scores[0],min(scores))
                self.assertEqual(scores[-1],min(scores))

    def test_transfer_costs(self):
        self.assertEqual(pair_cost(6,4,"s",0)-pair_cost(6,5,"s",0),F(1,10))
        self.assertEqual(pair_cost(10,8,"s",0)-pair_cost(10,10,"s",0),F(-1,10))
        self.assertEqual(pair_cost(8,0,"f",0)-pair_cost(8,1,"f",0),F(1,28))
        self.assertEqual(strength_ratio("s"),(5,F(20,3)))
        self.assertEqual(strength_ratio("f"),(F(21,2),F(63,5)))
        self.assertEqual(joint_interval(),(F(246,143),F(201,113)))
        self.assertEqual(STIFF,3)

    def test_two_identical_tables_different_119(self):
        for t in (F(26,15), F(44,25)):
            for z in range(1,119):
                self.assertEqual(relax(initial(z,tau=t),tau=t), occupancy(z))
        self.assertLess(cost("5g",F(26,15)),cost("8s"))
        self.assertGreater(cost("5g",F(44,25)),cost("8s"))

    def test_relocating(self):
        changed=[z for z in range(1,119) if initial(z)!=occupancy(z)]
        self.assertEqual(changed,[24,29,42,47,57,64,74,79,89,96,106,111])
        self.assertTrue(all(distance(initial(z),occupancy(z))==1 for z in changed))
        self.assertEqual(occupancy(79)-occupancy(54),{"4f":14,"5d":10,"6s":1})
        self.assertEqual(occupancy(8),{"1s":2,"2s":2,"2p":4})

    def test_iso(self):
        self.assertEqual(occupancy(11,1),occupancy(10))
        self.assertEqual(occupancy(19),occupancy(20,1))
        self.assertEqual(occupancy(21,2)-occupancy(18),{"3d":1})
        for i in range(3,110):
            self.assertEqual(occupancy(i,2),occupancy(i+6,8))


class TurningAndContacts(unittest.TestCase):
    def test_maximum_projection(self):
        for l in range(5):
            modes=range(-l,l+1)
            for k in range(len(modes)+1):
                self.assertEqual(max(sum(choice) for choice in combinations(modes,k)),
                                 k*(2*l+1-k)//2)
        for z in range(1,119):
            term=predict(occupancy(z))
            self.assertEqual(term.multiplicity-1,gains(z)[0])
            self.assertEqual(term.two_j%2,z%2)

    def test_labels(self):
        for z,expected in [(1,"2S 1/2"),(6,"3P 0"),(7,"4S° 3/2"),(8,"3P 2"),
                           (26,"5D 4"),(79,"2S 1/2"),(94,"7F 0"),(118,"1S 0")]:
            self.assertEqual(predict(occupancy(z)).label(),expected)
        self.assertEqual(parse("4S*<3/2>")[0],predict(occupancy(7)))
        self.assertEqual(parse("3P0")[0],predict(occupancy(6)))
        self.assertEqual(parse("(1/2,1/2)0"),(None,0))
        self.assertEqual(parse("<5/2>"),(None,5))
        self.assertEqual(parse("*"),(None,None))
        self.assertRaises(ValueError,parse,"4?")
        self.assertRaises(ValueError,excess,"2p",7)

    def test_centre(self):
        self.assertEqual(cost("2p")-cost("2s"), F(3,4))
        for n in range(2,5):
            self.assertEqual(F(1,n)+F(n-1,n)*F(-1,n-1),0)
        for v in range(9):
            self.assertEqual(max(min(v-k,6-v+k)+min(k,2-k)
                                 for k in range(3) if 0<=v-k<=6), min(v,8-v))

    def test_axial(self):
        self.assertEqual(mixing_window(),(F(7,64),F(1,4)))
        for x in (F(1,3),F(3,8),F(49,100)):
            for b in levels(x):
                if b.name.startswith("pi"):
                    continue
                a=b.energy+float(b.bonding)/4
                self.assertAlmostEqual(a*(a-.75),float(x*x),places=13)
            out=[solve(z,x) for z in range(5,10)]
            self.assertEqual([r.order for r in out],[1,2,3,2,1])
            self.assertEqual([r.unpaired for r in out],[2,0,0,2,0])
            self.assertEqual(sorted(range(5),key=lambda i:out[i].gain),[4,0,3,1,2])
            self.assertAlmostEqual(out[2].gain+out[4].gain,2*out[3].gain,places=13)
        self.assertEqual([solve(z,0).unpaired for z in (5,6)],[0,2])
        self.assertEqual(midpoint_check(),(F("547.939"),F("493.686"),F("54.253")))
        self.assertRaises(ValueError,solve,4)
        self.assertRaises(ValueError,solve,8,0,transverse=F(1,4))

    def test_pair_and_chain_limit(self):
        # Independent counting of +/-t and a large finite Fourier spectrum.
        for l in range(4):
            g=2*l+1
            n=4096
            ring=sorted(-2*cos(2*pi*i/n) for i in range(n))
            for k in range(2*g+1):
                levels_two=[-1]*(2*g)+[1]*(2*g)
                self.assertEqual(-sum(levels_two[:2*k])//2,min(k,2*g-k))
                full,extra=divmod(n*k,2*g)
                discrete=-(2*g*fsum(ring[:full])+(extra*ring[full] if extra else 0))/n
                self.assertAlmostEqual(discrete,4*g*sin(pi*k/(2*g))/pi,delta=4.e-6)

    def test_connections(self):
        self.assertEqual(Counter(winner(energies(z)) for z in range(1,119)),
                         {"single":19,"pair":14,"chain":85})
        for z,kind in [(1,"pair"),(3,"chain"),(6,"pair"),(8,"pair"),(16,"chain"),
                       (26,"pair"),(79,"chain"),(80,"single")]:
            self.assertEqual(winner(energies(z)),kind)
        self.assertAlmostEqual(threshold(8),3.77933511)
        self.assertAlmostEqual(threshold(16),7.80294977)
        for z in (6,7,8,9,16,17,23,42,63):
            self.assertAlmostEqual(energies(z,threshold(z))[1],energies(z,threshold(z))[2])
        self.assertEqual(open_bands(6),open_bands(8))
        self.assertEqual(open_bands(5),open_bands(9))
        self.assertEqual(open_bands(13),open_bands(17))

    def test_sharp_bound(self):
        forced, pairs, cap, scores = certificate()
        self.assertEqual((len(forced),len(pairs),cap),(9,3,74))
        self.assertEqual(max(row["correct"] for b,row in scan()),74)
        self.assertEqual(scores["example"],{"tp":10,"fp":19,"fn":1,"tn":56,"correct":66})
        self.assertEqual(86-len(GAS),75)


class Sources(unittest.TestCase):
    def test_parser(self):
        self.assertEqual(clean('="3d5"'),"3d5")
        self.assertEqual(expand("[K].2p",{"K":"1s2.2s2"}),{"1s":2,"2s":2,"2p":1})
        for bad in ("2p7","2s.2s","1p2","1s0","unsafe()"):
            self.assertRaises(ValueError,expand,bad,{})
        self.assertRaises(ValueError,number,"NaN")
        self.assertRaises(ValueError,number,"-1")
        self.assertRaises(ValueError,read)
        self.assertRaises(ValueError,read,".",fetch=True)

    def test_synthetic_csv(self):
        head="Z,Name,Ion Charge,element,Ground Shells (a),configuration,Ground Level,X,P,Ionization Energy (eV),S,Error\n"
        row="2,He I,0,X,1s2,1s2,1S0,X,[,8.50,],0.3\n"
        atom=source_records((head+row).encode(),[0],names())[2,0]
        self.assertEqual((atom.energy,atom.source),(Decimal("8.5"),"estimate"))
        self.assertRaises(ValueError,source_records,(head+row+row).encode(),[0],names())
        self.assertRaises(ValueError,source_records,(head+row.replace("He","H")).encode(),[0],names())
        self.assertRaises(ValueError,source_records,(head+row.replace("1s2","1s")).encode(),[0],names())

    def test_chain_upper_bound(self):
        def atom(state):
            return Atom(Counter(state),None,"plain",None,"")
        pop={(1,0):atom({"1s":1}), (2,1):atom({"1s":1}),
             (2,0):atom({"1s":2}), (3,1):atom({"2s":2}),
             (3,0):atom({"2s":2,"2p":1})}
        self.assertEqual(unrestricted(pop,range(2)),{"count_only":4,"nested":3})

    def test_peak_edge_cases(self):
        def atom(val,unc):
            return Atom(Counter(),Decimal(val),"plain",Decimal(unc),"")
        a={(z,q):atom(2+q,1) for z in [3,4] for q in range(2)}
        def get():
            return peak(a,1,range(3,5),3,4)
        self.assertEqual(get()["default_result"],"tie")
        a[4,1]=atom(5,1)
        self.assertEqual(get()["one_unit"],"overlap")
        a[4,1]=atom(10,1)
        self.assertEqual(get()["one_unit"],"separate")
        del a[4,1]
        self.assertEqual(get()["proposed_result"],"incomplete")

    def test_frozen_benchmarks(self):
        report, text=saved()
        scores=report["scores"]
        self.assertEqual([scores["0"][m]["exact"] for m in MODES],[88,88,95])
        for keys,expected in [("012",[185,258,267]),("345678",[222,547,533]),
                              ("012345678",[407,805,800])]:
            self.assertEqual([sum(scores[q][m]["exact"] for q in keys) for m in MODES],
                             expected)
        self.assertEqual(report["neutral_pair_limit"]["max_exact"],96)
        self.assertEqual(report["limits"]["all"]["nested"],746)
        self.assertEqual(report["limits"]["test"]["count_only"],549)
        self.assertEqual(report["peaks"]["first"]["default_hits"],21)
        self.assertEqual(report["peaks"]["different"]["proposed_hits"],21)
        self.assertEqual(report["peaks"]["different"]["windows"],24)
        self.assertEqual(gap_peaks(csv.DictReader(io.StringIO(text))),
                         {"explore":{"hit":2,"miss":6,"tie":4},
                          "first":{"hit":6,"miss":28,"tie":2},
                          "later":{"hit":8,"miss":32}})

    def test_fit(self):
        weights=list(map(F,range(1,10)))
        for t in range(1,8):
            y={z:sum(w*x for w,x in zip(weights,features(z))) for z in range(1,109)
               if period(z)!=t}
            self.assertEqual(fit(y),weights)
        report,_=saved()
        self.assertEqual([round(estimate(z,report),2) for z in [3,8,79]],[8.70,14.05,6.86])
        self.assertEqual(report["readout"]["metrics"]["relaxed_9"]["count"],98)

    def test_full_atlas(self):
        report,_=saved()
        data=list(records(report))
        self.assertEqual([r["z"] for r in data],list(range(1,119)))
        for k in ("english","symbol","chinese","reading","limit","rsc","relaxed"):
            self.assertEqual(len({e[k] for e in data}),118)
        self.assertEqual(len({(e["column"],e["row"]) for e in data}),118)
        self.assertEqual(sum(bool(e["term_match"]) for e in data),93)
        self.assertEqual(sum(bool(e["term_match"] and e["configuration_match"]) for e in data),92)
        self.assertEqual(sum(e["configuration_match"] is None for e in data),10)
        self.assertEqual(sum(e["standard_state"]=="气" for e in data),11)
        self.assertEqual(sum(e["standard_state"]=="液" for e in data),2)
        page=atlas(data)
        self.assertEqual(len(re.findall(r"^\| \d+ \[",page,re.M)),118)
        self.assertTrue(all(s.count("|")==8 for s in page.splitlines() if s.startswith("|")))
        self.assertEqual(len(list(csv.DictReader(io.StringIO(csv_table(data))))),118)
        svg=ET.fromstring(periodic(data))
        labels=[node.text for node in svg.iter("{http://www.w3.org/2000/svg}text")]
        for e in data:
            self.assertEqual(labels.count(e["symbol"]),1)
        self.assertTrue((ROOT/"index.html").exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
