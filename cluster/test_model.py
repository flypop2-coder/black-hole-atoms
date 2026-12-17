# SPDX-License-Identifier: Apache-2.0
"""Independent checks of the path, continuum and feedback calculations."""
from __future__ import annotations

import csv
from fractions import Fraction as Q
from itertools import product
from math import dist, exp, hypot, sqrt
from pathlib import Path
import random
import sys
import unittest

import coexist
import coupled
import exact
import experiment
import hurwitz
import noise
import simplex as sm
import trajectory
import walk
from enclose import Box, SCALE, val

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"relics"))
try:
    from lattice import DIRS, receptivity
    import recoil
finally:
    sys.path.pop(0)


def jacobian(function, state, h=1.e-5):
    x = list(state)
    columns = []
    for i in range(len(x)):
        xp, xm = x.copy(), x.copy()
        xp[i] += h
        xm[i] -= h
        columns.append([(a-b)/(2*h) for a, b in zip(function(xp), function(xm))])
    return list(zip(*columns))


def enumerate_survival(points, probs, survival, start, steps):
    """Propagate probability and three first-direction sums, with finite time.
    The uncounted probability is at most survival**(steps+1).
    """
    active = {points[start]: (1., 0., 0., 0.)}
    sites = {p: i for i, p in enumerate(points)}
    hits = [[0.]*4 for _ in points]
    s = survival/6
    for t in range(steps):
        nxt = {}
        for (x, y, z), v in active.items():
            for i, j, k in DIRS:
                p = (x+i, y+j, z+k)
                mass = v if t else (1., i, j, k)
                keep = s
                if p in sites:
                    dest = sites[p]
                    for c in range(4):
                        hits[dest][c] += s*mass[c]*probs[dest]
                    keep *= 1-probs[dest]
                w = nxt.setdefault(p, [0., 0., 0., 0.])
                for c in range(4):
                    w[c] += keep*mass[c]
        active = nxt
    return hits


class Paths(unittest.TestCase):
    def test_five_receivers_and_self(self):
        p = [(0, 0, 0), (1, 0, 0), (-1, 1, 0), (0, 0, -1), (0, 2, 0)]
        b = [.42, .87, .53, .73, 1.]
        s = .125
        data = walk.moments(p, [receptivity(x, s) for x in b], s)
        for i in range(5):
            counts = enumerate_survival(p, b, s, i, 13)
            for j, v in enumerate(counts):
                self.assertAlmostEqual(v[0], data.hits[i][j], delta=3.e-13)
                self.assertLess(dist(v[1:], data.directions[i][j]), 3.e-13)

    def test_two_body_reduction(self):
        x = (1, -2, 3)
        m = [.65, 1.25]
        for s, q in product((.5, 1.), (.0, .47, 1.)):
            cap = [.52, .98]
            coeff = [receptivity(b, s) for b in cap]
            data = walk.moments([sm.ZERO, x], coeff, s)
            a = walk.response(data, m, q)
            pair = recoil.recoil(x, q, *m, *cap, s)
            for k in range(2):
                self.assertLess(dist([v*m[k] for v in a[k]], pair[k]), 1.e-14)

    def test_balance_and_first_direction(self):
        for n in (2, 3, 4):
            p = walk.arrangement(n, 7)
            m = [.5]+[1.]*n
            data = walk.moments(p, [.25*x for x in m])
            h = walk.green(sm.sub(p[2], p[1]))
            for j in range(1, n+1):
                d = [.25*t/(1-.25*h) for t in walk.kernel(p[j])]
                self.assertLess(dist(d, data.directions[0][j]), 1.e-14)
                self.assertAlmostEqual(data.hits[0][1], data.hits[0][j])
            a = walk.response(data, m, .61)
            for k in range(3):
                net = sum(v[k]*mass for v, mass in zip(a, m))
                field = -sum(mass*sum(t[k] for t in row)
                             for mass, row in zip(m, data.directions))
                self.assertAlmostEqual(net+field, 0., delta=1.e-15)

    def test_arbitrary_geometry_scaling(self):
        p = [(0, 0, 0), (1, -1, 0), (0, 1, 1), (0, 0, -2), (1, 2, 2)]
        m = [1., .6, 1.1, 1.6, .45]
        k = .25
        from math import pi
        for loss in (0., .8):
            ref = sm.acceleration(p, m, loss)
            errors = []
            for d in (12, 36, 108):
                eps = k*3/(2*pi*d)
                u = [tuple(d*y for y in x) for x in p]
                s = exp(-(loss/d)**2/6)
                data = walk.moments(u, walk.receptors(m, k, s, 96), s, 96)
                a = walk.response(data, m, (1-eps)/2)
                errors.append(max(abs(b-2*pi*d*d*y/(k*eps))
                                  for b, y in zip(sm.flat(ref), sm.flat(a))))
            self.assertLess(errors[-1], .001)
            self.assertLess(errors[-1], .2*errors[0])

    def test_finite_lattice_derivative(self):
        for n in (2, 3, 4):
            start = walk.compare(n, .5, 4)
            last = walk.compare(n, .5, 108, order=96)
            self.assertLess(last.max_matrix_error, .001)
            self.assertLess(last.max_matrix_error, start.max_matrix_error*.01)
            self.assertAlmostEqual(last.scaled_radius, last.limiting_radius, delta=.001)
            self.assertLess(last.max_balance_error, 1.e-9)

    def test_survival_quadrature(self):
        for loss in (0., .5, .8):
            a, b = [walk.compare(4, .5, 108, order=o, loss=loss) for o in (96, 128)]
            self.assertLess(max(abs(v-w) for v, w in zip(a, b)), 5.e-9)
            self.assertLess(abs(a.scaled_radius-a.limiting_radius), .001)

    def test_poisson_budget(self):
        # Compute second moment from all four first return / transfer events.
        events = walk.moments([sm.ZERO, (1, 0, 0)], [.25, .2])
        a, b = events.hits
        q = .48
        ref = (4*(1-sum(a)) + .5*(1-sum(b)) + (a[1]+.5*b[0])*9*q**2)
        self.assertAlmostEqual(noise.variance(events, [1., .5], q, [-2., 1.]), ref)
        x, y = noise.measure(4, .5, 36, order=96), noise.measure(4, .5, 108, order=96)
        self.assertGreater(y.inward, 0.)
        self.assertAlmostEqual(y.launches/x.launches/3**6, 1., delta=.01)

    def test_invalid_inputs(self):
        p = [sm.ZERO, (1, 0, 0)]
        for points, k in [(p, [1., 1.]), (p*2, [.1]*4), (p, [.1, -.1])]:
            with self.assertRaises(ValueError):
                walk.moments(points, k)
        with self.assertRaises(ValueError):
            walk.receptors([3., 1.], .25, .5, 64)
        with self.assertRaises(ValueError):
            sm.acceleration([sm.ZERO]*2, [1.]*2)


class Shapes(unittest.TestCase):
    def test_exact(self):
        result = exact.certificate()
        self.assertEqual(result["tetra_det"], [1]*3)
        for n in (2, 3, 4):
            for mu in (Q(2, 5), Q(5, 8), Q(5, 3)):
                polys = exact.blocks(n)
                w = {2: Q(1, 2), 3: exact.Root(3, Q(0), Q(1, 3)), 4: coupled.W}[n]
                direct = sm.reduced(n, sm.linearization(n, mu, w)[2], True)
                for name, rows in polys.items():
                    self.assertEqual(direct[name], tuple(tuple(exact.at(p, mu)
                                     for p in row) for row in rows))

    def test_distance_law(self):
        for r in (.8, 1., 2.5):
            a, b = sm.acceleration([(0, 0, 0), (r, 0, 0)], [1., 1.])
            self.assertAlmostEqual(a[0], (1-1/r)/r**2)
            self.assertEqual(a[0], -b[0])

    def test_derivatives_including_moving_center(self):
        for n, mu, loss in product((2, 3, 4), (.5, 1., 5/3), (0., .5, .8)):
            w = sqrt((n-1)/(2*n))
            u, v, k = sm.linearization(n, mu, w, loss)
            r = u/v
            x = sm.regular(n, mu, loss)[1:]

            def force(y):
                return sm.flat(sm.relative([y[i:i+3] for i in range(0, 3*n, 3)],
                                           mu, loss/r))
            self.assertLess(max(map(abs, force(sm.flat(x)))), 1.e-12)
            d = jacobian(force, sm.flat(x), r*1.e-5)
            self.assertLess(max(abs(t/u-a*r**3) for t, a in zip(sm.flat(k), sm.flat(d))),
                            1.e-8)
            for name, columns in sm.basis(n):
                for col in columns:
                    y = [sm.dot(row, col) for row in d]
                    if name == "rotation":
                        self.assertLess(max(map(abs, y)), 1.e-7)

    def test_line_triangle_tetra_modes(self):
        for n, count in ((2, 4), (3, 6), (4, 9)):
            for mu in (.397, .5, .682):
                modes = [s for s in sm.modes(n, mu) if s.kind != "rotation"]
                self.assertEqual(sum(t.count for t in modes), count)
                self.assertTrue(all(t.value.real < 0 and not t.value.imag for t in modes))
        for mu, pos in ((.5, 0), (1., 3), (5/3, 0)):
            self.assertEqual(sum(v.count for v in sm.modes(4, mu)
                                 if v.kind != "rotation" and v.value.real > 0), pos)

    def test_disphenoid_formula(self):
        rnd = random.Random(42)
        for _ in range(80):
            x = [rnd.uniform(.1, 2.) for _ in range(3)]
            r = hypot(*x)
            mu = rnd.uniform(.05, 5.)
            p = [tuple(a*u for a, u in zip(q, x)) for q in sm.POINTS[4]]
            a = sm.relative(p, mu)
            axes = trajectory.box_axes([y/r for y in x], mu)
            for v, acc in zip(p, a):
                expected = [s*c*(d-r)/r**4 for s, (c, d) in zip(v, axes)]
                self.assertLess(dist(acc, expected), 3.e-11)
            for i, j in ((0, 1), (1, 2), (2, 0)):
                self.assertLess((x[i]-x[j])*(axes[i][1]-axes[j][1]), 0.)

    def test_square_buckle(self):
        for mu in (.1, .5, 1., 2., 4.):
            r, z = trajectory.square(mu)
            eps = 1.e-6
            p = [(a*r/sqrt(2), b*r/sqrt(2), c*eps) for a, b, c in sm.POINTS[4]]
            self.assertGreater(z, 0.)
            self.assertAlmostEqual(sm.relative(p, mu)[0][2]*r**3/eps, z, delta=1.e-9)

    def test_angle_readout(self):
        for n, points in sm.POINTS.items():
            rows = [(1/sqrt(n),)+tuple(t*sqrt((n-1)/n)/hypot(*p) for t in p)
                    for p in points]
            for i in range(n):
                for j in range(n):
                    self.assertAlmostEqual(sm.dot(rows[i], rows[j]), i == j)

    def test_motion(self):
        flat = list(trajectory.simulate("flat", .5, 20))[-1]
        tilted = list(trajectory.simulate("raised", .5, 40))[-1]
        unstable = list(trajectory.simulate("offset", 1.))[-1]
        self.assertAlmostEqual(flat.min_angle, 90.)
        self.assertLess(tilted.max_angle-tilted.min_angle, .12)
        self.assertGreater(unstable.max_angle-unstable.min_angle, 30.)


class Joint(unittest.TestCase):
    def test_hurwitz(self):
        c = hurwitz.certificate()
        p = c["size_H3"]
        self.assertLess(exact.sign(exact.at(p, Q(1))), 0)
        self.assertGreater(exact.sign(exact.at(p, Q(1, 4))), 0)

    def test_joint_derivative(self):
        x = coupled.state()
        self.assertLess(max(map(abs, coupled.derivative(x, 1))), 1.e-14)
        for rate in (Q(1, 4), Q(1), Q(3, 2)):
            exact_matrix = coupled.jacobian(rate)
            d = jacobian(lambda z: coupled.derivative(z, float(rate)), x)
            self.assertLess(max(abs(float(t)-a) for t, a in zip(sm.flat(exact_matrix),
                            sm.flat(d))), 2.e-9)

    def test_interval_arithmetic(self):
        rnd = random.Random(36)
        for _ in range(100):
            a, b, c, d = [rnd.randint(-999, 999) or 1 for i in range(4)]
            l, r = val(a)/b, val(c)/d
            u, v = Q(a, b), Q(c, d)
            for x, y in ((l+r, u+v), (l*r, u*v), (l/r, u/v), (l-r, u-v)):
                self.assertLessEqual(x.lo, y*SCALE)
                self.assertGreaterEqual(x.hi, y*SCALE)
            root = (r*r).sqrt()
            self.assertLessEqual(root.lo, abs(v)*SCALE)
            self.assertGreaterEqual(root.hi, abs(v)*SCALE)
        with self.assertRaises(ZeroDivisionError):
            Box(-1, 1).reciprocal()

    def test_two_shapes(self):
        x, signs = coexist.certificate()
        self.assertEqual(len(signs), 27)
        self.assertTrue(all(t.lo > 0 for t in signs))
        self.assertLess(dist(list(map(float, x)), [.86404, .778914, 1.133427, 1.228999]), 1.e-6)

    def test_direct_parameters(self):
        # No target ratio. Check each point in the original length and time units.
        for problem in (coexist.DIRECT_TETRA, coexist.DIRECT_BIPYRAMID):
            x, signs = coexist.verify(problem)
            self.assertTrue(all(t.lo > 0 for t in signs))
            p, masses = coexist.symmetric(x)
            p = [tuple(map(float, q)) for q in p]
            m = list(map(float, masses))
            self.assertLess(max(map(abs, sm.flat(sm.acceleration(p, m)))), 2.e-14)
            for i, u in enumerate(m):
                contacts = sum(u*v*(2-.1*(u+v))/dist(p[i], p[j])
                               for j, v in enumerate(m) if j != i)
                self.assertAlmostEqual(.25-u+.25*contacts, 0., delta=2.e-14)
            if len(x) == 3:
                self.assertAlmostEqual(m[0]/m[1], 1.57658, delta=.00001)
                self.assertAlmostEqual(float(x[0]), m[1]*sm.radius(4, m[0]/m[1]))

    def test_angular_signal_conditioning(self):
        # Singular values of rows (p,D) via the row Gram matrix.
        for side, reference in [(4, 33.), (108, 908.)]:
            data = walk.moments(walk.arrangement(4, side), [.125]+[.25]*4, order=96)
            rows = [(data.hits[0][j],)+data.directions[0][j] for j in range(1, 5)]
            gram = [[sm.dot(u, v) for v in rows] for u in rows]
            ratio = sqrt(sum(gram[0])/(gram[0][0]-gram[0][1]))
            self.assertAlmostEqual(ratio, reference, delta=.5)
            self.assertAlmostEqual(ratio, sqrt(3)*rows[0][0]/hypot(*rows[0][1:]), places=6)

    def test_bipyramid_matrix(self):
        x = coexist.locate()
        p, m = coexist.symmetric(x)
        state = sm.flat(sm.sub(q, p[0]) for q in p[1:])+(val(0),)*12+tuple(m)
        a = coexist.linearization(x)
        factors = [sqrt(3)]*24+[1.]*5
        y = [float(v)*f for v, f in zip(state, factors)]
        self.assertLess(max(map(abs, coupled.derivative(y, .25))), 1.e-14)
        b = jacobian(lambda z: coupled.derivative(z, .25), y)
        for i, row in enumerate(a):
            self.assertLess(max(abs(float(v)*factors[i]/factors[j]-b[i][j])
                                for j, v in enumerate(row)), 1.e-9)

    def test_path_step_halving(self):
        with (HERE/"joint.csv").open(encoding="utf8") as file:
            original = list(csv.DictReader(file))
        for height in (.3, .01):
            rows = [r for r in original if float(r["height"]) == height]
            fine = list(experiment.evolve(height, per_unit=20))
            self.assertEqual(len(rows), len(fine))
            for x, y in zip(fine, rows):
                for name in ("m0", "m1", "m2", "m3", "m4", "tetra_error", "bipyramid_error"):
                    self.assertLess(abs(getattr(x, name)-float(y[name])), 1.e-4)
            if height == .3:
                self.assertLess(fine[-1].tetra_error, 5.e-5)
                self.assertEqual(fine[-1].center, "0")
            else:
                self.assertLess(fine[-1].bipyramid_error, 1.e-10)
                self.assertEqual(fine[-1].poles, "2-3")


if __name__ == "__main__":
    unittest.main()
