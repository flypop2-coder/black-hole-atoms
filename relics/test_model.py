# SPDX-License-Identifier: Apache-2.0
"""Independent path counts, balance identities, limits and counterexamples."""
from __future__ import annotations

from fractions import Fraction as F
from functools import lru_cache
import itertools
import math
from pathlib import Path
import unittest

import lattice as l
import joint
import model as m
import recoil
import stability as st
import storage


@lru_cache(None)
def visits(x, n):
    """Count ordered n-step paths ending at x by multinomial coefficients."""
    gap = n-sum(map(abs, x))
    if gap < 0 or gap % 2:
        return 0
    pairs = gap//2
    ways = 0
    for i in range(pairs+1):
        for j in range(pairs-i+1):
            partition = (i, j, pairs-i-j)
            denom = math.prod(math.factorial(p)*math.factorial(p+abs(u))
                              for p, u in zip(partition, x))
            ways += math.factorial(n)//denom
    return ways


def renewal_series(targets, steps, s=F(1)):
    """Exact sums of first successful visits. This uses no quadrature and
    no recursion on space. Remove paths that were already marked earlier.
    """
    rows = []
    for n in range(1, steps+1):
        now = []
        for x, b in targets:
            v = b*F(visits(x, n), 6**n)
            totals = [v, *(v*F(z, n) for z in x)]
            for t, old in enumerate(rows, 1):
                for (y, _), mark in zip(targets, old):
                    after = b*F(visits(l.sub(x, y), n-t), 6**(n-t))
                    if after:
                        totals = [a-after*u for a, u in zip(totals, mark)]
            now.append(totals)
        rows.append(now)
    return [[sum(s**(t+1)*row[i][j] for t, row in enumerate(rows))
             for j in range(4)] for i in range(len(targets))]


class Routes(unittest.TestCase):
    def test_exact_third_step(self):
        first = [0]*6
        for route in itertools.product(range(6), repeat=3):
            pos = [0, 0, 0]
            for i, k in enumerate(route):
                pos = [x+y for x, y in zip(pos, l.DIRS[k])]
                if pos == [1, 0, 0]:
                    if i == 2:
                        first[route[0]] += 1
                    break
        self.assertEqual(first, [0, 1, 2, 2, 2, 2])
        hit, direction = l.finite((1, 0, 0), 3)
        self.assertEqual(hit, F(45, 216))
        self.assertEqual(direction, (F(35, 216), 0, 0))
        self.assertEqual(direction[0]-l.finite((1, 0, 0), 1).first[0], -F(1, 216))

    def test_exact_recursion_against_multinomials(self):
        for target in ((1, 0, 0), (1, -2, 0), (-1, -1, 2), (3, 2, -1)):
            for s, b in ((F(1), F(1)), (F(4, 5), F(1, 3))):
                h, d = l.finite(target, 16, s, b)
                self.assertEqual([h, *d], renewal_series([(target, b)], 16, s)[0])
                if h:
                    self.assertEqual(d[0]*target[1], d[1]*target[0])

    def test_finite_sign_and_horizon(self):
        for x in itertools.product(range(-2, 3), repeat=3):
            if x == l.ORIGIN:
                continue
            n = sum(map(abs, x))
            self.assertEqual(l.finite(x, n-1).hit, 0)
            for s, b in ((1, 1), (F(2, 3), F(2, 5))):
                h, d = l.finite(x, n+4, s, b)
                self.assertGreater(h, 0)
                self.assertLessEqual(sum(map(abs, d)), h)
                for a, z in zip(d, x):
                    self.assertTrue(a*z > 0 if z else a == 0)
                self.assertEqual(tuple(d[j]*x[0] for j in range(3)),
                                 tuple(d[0]*x[j] for j in range(3)))

    def test_origin_value_from_gamma_product(self):
        # Guttmann, arXiv:1004.1435, simple cubic Watson integral.
        ref = ((math.sqrt(3)-1)/(32*math.pi**3)
               * (math.gamma(1/24)*math.gamma(11/24))**2)
        self.assertAlmostEqual(l.green(l.ORIGIN), ref, places=12)
        self.assertAlmostEqual(l.contact((1, 0, 0)).hit, 1-1/ref, places=12)

    def test_grid_convergence(self):
        for s in (.9, .99, 1.):
            for x in [(0, 0, 0), (2, 3, -1), (8, 0, 8), (64, 0, 0), (128, 0, 0)]:
                a, b = l.green(x, s), l.green(x, s, 96)
                self.assertTrue(math.isclose(a, b, rel_tol=3e-11), (s, x, a, b))

    def test_signed_bias_at_an_angle(self):
        for x in ((1, -2, 3), (6, 5, 4), (0, -2, 1)):
            for s in (1., .98, .6):
                d = l.kernel(x, s)
                j = x.index(1) if 1 in x else 0
                self.assertGreater(d[j]*x[j], 0)
                self.assertLessEqual(math.dist(d, l.ORIGIN), l.green(x, s))
                for a, b in zip(x, d):
                    self.assertAlmostEqual(b*x[j], a*d[j], places=13)

    def test_flux_balance(self):
        for s in (1., .99, .6):
            for radius in (0, 1, 2, 3):
                enclosed, flux, bonds = 0., 0., 0
                for x in itertools.product(range(-radius, radius+1), repeat=3):
                    g = l.green(x, s)
                    enclosed += g
                    for e in l.DIRS:
                        y = l.sub(x, e)
                        if max(map(abs, y)) > radius:
                            flux += s/6*(g-l.green(y, s))
                            bonds += 1
                self.assertEqual(bonds, 6*(2*radius+1)**2)
                self.assertAlmostEqual(flux, 1-(1-s)*enclosed, places=12)

    def test_competition_with_independent_series_tail_bound(self):
        s, steps = F(3, 5), 58
        targets = [((1, 0, 0), F(1)), ((2, 0, 0), F(2, 3)), ((0, -1, 1), F(1, 4))]
        direct = renewal_series(targets, steps, s)
        estimate = l.competitors(targets, s)
        for row, (h, d) in zip(direct, estimate):
            for expected, actual in zip(row, (h, *d)):
                # All omitted successful packets have to survive steps+1 hops.
                self.assertLess(abs(float(expected)-actual), float(s**(steps+1))+2e-15)
        self.assertLessEqual(sum(y.hit for y in estimate), 1.)

    def test_blocker_and_cancellation(self):
        far = (2, 0, 0)
        self.assertGreater(l.contact(far).first[0], 0)
        outer, inner = l.competitors([(far, 1), ((1, 0, 0), 1)])
        self.assertLess(outer.first[0], 0)
        self.assertGreater(inner.first[0]+outer.first[0], 0)
        arms = l.competitors([(far, 1), ((-2, 0, 0), 1)])
        self.assertAlmostEqual(arms[0].first[0]+arms[1].first[0], 0.)
        self.assertAlmostEqual(arms[0].hit+arms[1].hit, .31418455676267)
        self.assertLess(arms[0].hit, l.contact(far).hit)
        many = l.competitors([(x, 1) for x in l.DIRS])
        self.assertGreater(6*l.contact((1, 0, 0)).hit, 2.)
        for (h, d), e in zip(many, l.DIRS):
            self.assertAlmostEqual(h, 1/6)
            for a, b in zip(d, e):
                self.assertAlmostEqual(a, b/6)

    def test_direction_and_count_identity(self):
        a, b = m.Body(20, 5, .3), m.Body(10, 2, .8)
        x, tau, step = (4, -2, 1), 7, .02
        for s in (.75, .99, 1.):
            p = m.pair(x, a, b, tau, step, s)
            self.assertAlmostEqual(p.complete+p.unmatched, a.launch+b.launch)
            self.assertAlmostEqual(p.records_a-a.base, p.records_b-b.base)
            self.assertLessEqual(math.dist(p.impulse_a, l.ORIGIN), step*p.complete)
            for j in range(3):
                near, far = [m.pair(l.sub(x, e), a, b, tau, step, s)
                             for e in l.DIRS[2*j:2*j+2]]
                self.assertAlmostEqual(p.impulse_a[j], -p.impulse_b[j])
                self.assertAlmostEqual(p.impulse_a[j], step*s*(near.added-far.added)/(6*tau))
                self.assertAlmostEqual(p.impulse_a[j], step*s*(far.unmatched-near.unmatched)/6)
            control = m.pair(x, a, b, tau, -step, s)
            self.assertEqual(control.added, p.added)
            self.assertEqual(control.impulse_a, p.impulse_b)

    def test_asymptotic_powers_and_screening(self):
        for r in (32, 64, 128):
            x = (r, 0, 0)
            g = l.green(x)
            d = l.kernel(x)[0]
            self.assertLess(abs(g*r*2*math.pi/3-1), .4/r**2)
            self.assertLess(abs(d*r*r*2*math.pi-1), 2/r**2)
            self.assertLess(abs(3*r*d/g-1), 2/r**2)
            self.assertLess(l.contact(x, .99).hit, .99**r)
        self.assertLess(l.contact((64, 0, 0), .99).hit, 1e-8)

    def test_pole_order(self):
        for r in (16, 32, 64, 128):
            a, b = l.pole_pair(r)
            self.assertGreater(a, 0)
            self.assertLess(b, 0)
            self.assertLess(abs(a/b+2), 20/r**2)
            self.assertLess(abs(math.pi*a*r**4/12-1), 16/r**2)
            self.assertLess(abs(math.pi*b*r**4/6+1), 5/r**2)
            for x, y in zip((a, b), l.pole_pair(r, order=96)):
                self.assertTrue(math.isclose(x, y, rel_tol=2e-8))


class Joint(unittest.TestCase):
    def test_conditional_rates_and_credits(self):
        for r in (1, 3, 8, 11):
            x = (r, 0, 0)
            g, h, f = l.green(l.ORIGIN), l.green(x), l.kernel(x)[0]
            for m, row in enumerate(joint.states(r)):
                k = .5*row.mass/100
                den = 1-(k*h)**2
                self.assertAlmostEqual(row.returned+row.contacts+row.outside,
                                       row.attempts, delta=1e-10)
                self.assertAlmostEqual(row.contacts, 200*row.mass*h*k*(1-(g-1)*k)/den,
                                       delta=1e-10)
                for eta in (0., .45, 1.):
                    dv = 100*k*f*(1-2*eta-k*h)/den
                    self.assertAlmostEqual((row.outward_kick-eta*row.retained_kick)/row.mass, dv)
                self.assertAlmostEqual(row.births, row.contacts*(1-m/100))
                self.assertAlmostEqual(row.outward_kick/row.retained_kick,
                                       row.outside/(2*(row.outside+row.contacts)))

    def test_averages_and_counterexample(self):
        for r in (1, 2, 3, 7, 8, 12):
            result = joint.solve(r)
            self.assertAlmostEqual(result.mean_mass-1, result.mean_updates, places=10)
            self.assertAlmostEqual(joint.solve(r, result.sign_threshold).response, 0)
            self.assertEqual(result.response < 0, r in (1, 2))
        result = joint.solve(8)
        self.assertGreater(result.response_ratio_of_means/result.response, 15)
        self.assertLess(result.response_ratio_of_means/result.response, 16)
        self.assertRaises(ValueError, joint.states, 2, 100, 1, 100, 1.)
        m.compare(Path(__file__).with_name("joint.csv").read_text(encoding="utf-8"),
                  joint.table())
        m.compare(Path(__file__).with_name("survival.csv").read_text(encoding="utf-8"),
                  joint.survival_table())
        self.assertGreater(joint.solve(7).mean_mass, 76)
        self.assertLess(joint.solve(7, s=.9999).mean_mass, 1.21)
        for r in range(13):
            x = (r, 0, 0)
            self.assertTrue(math.isclose(l.green(x, .9999), l.green(x, .9999, 96),
                                         rel_tol=1e-11))

    def test_expected_transition_times_by_first_step(self):
        for r in (1, 3, 7, 8, 12, 32):
            rows = joint.states(r)
            up = down = 0.
            for k in range(50):
                up = (1+k*up)/rows[k].births
                down += up
            back = total = 0.
            for k in range(100, 0, -1):
                back = (1+rows[k].births*back)/k
                if k <= 50:
                    total += back
            result = joint.solve(r)
            self.assertAlmostEqual(math.log10(down), result.log10_reach_half)
            self.assertAlmostEqual(math.log10(total), result.log10_half_to_zero)


class Recoil(unittest.TestCase):
    def test_all_paths_up_to_four(self):
        # Exhaustion independently tracks movement of each mark at both ends.
        for steps, expected in enumerate([F(1, 30), F(1, 180), F(1, 180), -F(1, 720)], 1):
            net = 0
            for seq in itertools.product(range(6), repeat=steps):
                pos = (0, 0, 0)
                mark = l.DIRS[seq[0]][0]
                delta = -mark
                for index in seq:
                    pos = tuple(x+y for x, y in zip(pos, l.DIRS[index]))
                    if pos == l.ORIGIN:
                        delta += mark
                        break
                    if pos == (1, 0, 0):
                        # Three fifths are returned. The mirror launch from
                        # the other end gives us minus two fifths.
                        delta += F(3, 5)*mark-F(2, 5)*mark
                        break
                net += delta
            self.assertEqual(net/6**steps, expected)

    def test_delayed_returns_against_unrestricted_counts(self):
        x, steps, s = (1, 1, 0), 58, F(3, 5)
        for a, b in ((F(1), F(1)), (F(3, 5), F(1, 4))):
            records = renewal_series([(l.ORIGIN, a), (x, b)], steps, s)
            f = recoil.fates(x, a, b, s)
            for exact, prob, direction in zip(records, f[:2], f[3:5]):
                for p, v in zip(exact, (prob, *direction)):
                    self.assertLess(abs(float(p)-v), float(s**(steps+1))+2e-15)

    def test_three_fates_and_signed_balance(self):
        for x in ((1, 0, 0), (-2, 1, 2), (5, 0, 0)):
            for a, b, s in ((1., 1., 1.), (.4, .2, .8), (0., 1., .99),
                            (1., 0., 1.), (.7, .5, 0.)):
                f = recoil.fates(x, a, b, s)
                self.assertAlmostEqual(sum(f[:3]), 1.)
                for prob, vec in zip(f[:3], f[3:]):
                    self.assertGreaterEqual(prob, 0.)
                    self.assertLessEqual(math.dist(vec, l.ORIGIN), prob+1e-14)
                for parts in zip(*f[3:]):
                    self.assertAlmostEqual(sum(parts), 0)
                for kept in (0., .35, .5, 1.):
                    result = recoil.recoil(x, kept, 5, 3, a, b, s)
                    for terms in zip(result.a, result.b, result.field):
                        self.assertAlmostEqual(sum(terms), 0.)
                    back = recoil.recoil(recoil.scaled(-1, x), kept, 3, 5, b, a, s)
                    self.assertEqual(result.a, back.b)
                    self.assertEqual(result.b, back.a)

    def test_threshold_measurement_and_sign(self):
        for r in (1, 2, 4, 10, 32):
            x = (r, 0, 0)
            for b in (1., .2, .7):
                c = recoil.fates(x, b, b)
                k = c.open/(2*(c.open+c.caught))
                self.assertAlmostEqual(k, (1-l.contact(x, 1, b).hit)/2)
                self.assertAlmostEqual(recoil.recoil(x, k, 1, 1, b, b).a[0], 0.)
                self.assertGreater(recoil.recoil(x, k-.01, 1, 1, b, b).a[0], 0.)
                self.assertLess(recoil.recoil(x, k+.01, 1, 1, b, b).a[0], 0.)
            if r > 1:
                u1 = recoil.fates((r-1, 0, 0)).open
                u2 = recoil.fates((r+1, 0, 0)).open
                u = recoil.fates(x).open
                self.assertAlmostEqual(recoil.recoil(x, 0).a[0]/u, (1/u1-1/u2)/6)
        self.assertLess(recoil.recoil((3, 0, 0), .45).a[0], 0)
        self.assertGreater(recoil.recoil((4, 0, 0), .45).a[0], 0)

    def test_mass_scaling_and_cancellation(self):
        for r in (2, 4, 16, 64):
            x = (r, 0, 0)
            g, h = l.green(l.ORIGIN), l.green(x)
            ma, mb, k, ell = 10., 30., .01, 2.
            def capture(q):
                return q/(1-q*(g-1))
            for eta in (0., .3, .5, .85):
                pair = recoil.recoil(x, eta, ma*ell, mb*ell, capture(ma*k), capture(mb*k))
                unit = ell*k*ma*mb*l.kernel(x)[0]/(1-k*k*ma*mb*h*h)
                self.assertAlmostEqual(pair.a[0], unit*(1-2*eta-k*ma*h))
                self.assertAlmostEqual(pair.b[0], -unit*(1-2*eta-k*mb*h))
        for eta, power in ((0, 2), (.5, 3), (1, 2)):
            ratio = recoil.recoil((64, 0, 0), eta).a[0]/recoil.recoil((128, 0, 0), eta).a[0]
            self.assertAlmostEqual(ratio, 2**power, delta=.015)
        m.compare(Path(__file__).with_name("recoil.csv").read_text(encoding="utf-8"),
                  recoil.table())


class FiniteStorage(unittest.TestCase):
    def test_one_contact_survives_multiple_messages(self):
        # Nine tenths of records come from pairing. The birth rate
        # and loss rate at this population match; the slope is negative.
        a, z, y = .1, 9, .9
        b, d = storage.rates(100, 90, a, z)
        self.assertAlmostEqual(b, d)
        drift = lambda x: z*(a+x)**2*(1-x)-x
        derivative = (drift(y+1e-5)-drift(y-1e-5))/2e-5
        self.assertAlmostEqual(derivative, -8.2, places=7)
        self.assertAlmostEqual(y/(a+y), .9)
        # Match the effective receiver strength to mass for the whole interval.
        g0 = l.green(l.ORIGIN)
        for x in (0, .1, .5, 1., 1.1):
            desired = .75*x/g0
            b = desired/(1-desired*(g0-1))
            self.assertTrue(0 <= b <= 1)
            self.assertAlmostEqual(l.receptivity(b), desired)

    def test_stationary_law_with_combinatorics(self):
        for n in (1, 4, 10, 20):
            a = F(1, 10)
            weights = [math.comb(n, k)*F(9, n*n)**k
                       * math.prod(a*n+i for i in range(k))**2 for k in range(n+1)]
            p = storage.stationary(n, .1, 9)
            self.assertAlmostEqual(sum(p), 1)
            for i, prob in enumerate(p):
                self.assertAlmostEqual(prob, float(weights[i]/sum(weights)), places=13)
                if i < n:
                    self.assertAlmostEqual(storage.rates(n, i, .1, 9)[0]*prob,
                                           p[i+1]*(i+1), places=12)
        self.assertEqual(storage.stationary(2, 0, 9), [1., 0., 0.])

    def test_lifetime_backward_equations(self):
        for n in (1, 2, 4, 8, 12):
            for z in (0., 2., 4., 9.):
                t = [math.exp(storage.log_lifetime(n, k, z)) for k in range(n+1)]
                self.assertEqual(t[0], 0.)
                for k in range(1, n+1):
                    up, down = storage.rates(n, k, 0, z)
                    wait = 1/(up+down)
                    after = (up*t[min(n, k+1)]+down*t[k-1])/(up+down)
                    self.assertAlmostEqual(t[k], wait+after, places=10)
                if z == 0:
                    self.assertAlmostEqual(t[n], sum(1/k for k in range(1, n+1)))
        self.assertAlmostEqual(math.exp(storage.log_lifetime(10, 9, 9)), 97.34363509285)
        for fn in (storage.log_lifetime, storage.rates):
            args = (5, 6, 9) if fn is storage.log_lifetime else (5, 6, .1, 9)
            self.assertRaises(ValueError, fn, *args)

    def test_large_capacity_without_overflow(self):
        for z in (5., 9., 20.):
            n = 20000
            k = round(n*(1+math.sqrt(1-4/z))/2)
            self.assertAlmostEqual(storage.log_lifetime(n, k, z)/n, storage.exponent(z),
                                   delta=1e-4)
        self.assertAlmostEqual(storage.exponent(9.), .434135315238554)
        self.assertEqual(storage.exponent(4.), 0.)
        self.assertGreater(storage.exponent(4+1e-8), 0.)
        self.assertAlmostEqual(sum(storage.stationary(10000, .1, 9)), 1.)
        m.compare(Path(__file__).with_name("storage.csv").read_text(encoding="utf-8"),
                  storage.table())

    def test_one_seed_stationary_and_threshold(self):
        for n in (5, 10, 30):
            for z in (5, 9):
                p = storage.stationary(n, 1/n, z)
                coeff = [F(z, n*n)**k*math.factorial(k)*math.perm(n, k)
                         for k in range(n+1)]
                for v, c in zip(p, coeff):
                    self.assertAlmostEqual(v, float(c/sum(coeff)), places=13)
        self.assertAlmostEqual(storage.critical_gain(), 6.17655460948348, places=12)
        for z in (5, 9):
            high = (1+math.sqrt(1-4/z))/2
            n = 20000
            k = round(n*high)
            up = storage.log_startup(n, k, z, 1/n)/n
            down = storage.log_lifetime(n, k, z, 1/n)/n
            self.assertAlmostEqual(up, math.log(high)+2*(1-high), delta=.0005)
            self.assertAlmostEqual(down, storage.exponent(z), delta=.0005)
            self.assertEqual(down > up, z > storage.critical_gain())
        m.compare(Path(__file__).with_name("one-seed.csv").read_text(encoding="utf-8"),
                  storage.one_seed())

    def test_startup_and_first_return_balance(self):
        self.assertEqual(storage.log_startup(7, 2, 5, 0), math.inf)
        self.assertEqual(storage.log_startup(7, 0, 5, 0), -math.inf)
        for n in (1, 2, 5, 25, 100):
            for z in (5, 9):
                a = 1/n
                # Up from 0 to n plus down from n to 0 equals the sum
                # of the reciprocals of the equilibrium edge flows.
                p = storage.stationary(n, a, z)
                commute = math.fsum(1/(p[i]*storage.rates(n, i, a, z)[0])
                                    for i in range(n))
                up = math.exp(storage.log_startup(n, n, z, a))
                down = math.exp(storage.log_lifetime(n, n, z, a))
                self.assertTrue(math.isclose(commute, up+down, rel_tol=3e-12))


class FeedbackBound(unittest.TestCase):
    def test_two_body_criterion_is_exact(self):
        for a in range(1, 10):
            for b in range(1, 10):
                for k in range(4*min(a, b)+1):
                    w = F(k, 4)
                    result = st.analyse([a, b], [(0, 1, w)])
                    self.assertEqual(result.stable, w*(1/F(a)+1/F(b)) < 1)
                    self.assertEqual(result.share, 2*w/(a+b))
        self.assertTrue(st.analyse([1, 9], [(0, 1, F(4, 5))]).stable)
        self.assertFalse(st.analyse([2, 2], [(0, 1, 1)]).stable)

    def test_below_half_is_not_sufficient(self):
        result = st.analyse([1, 1, 100], [(0, 1, F(3, 4)), (1, 2, F(1, 10))])
        self.assertEqual(result.share, F(1, 60))
        self.assertFalse(result.stable)
        self.assertRaises(ValueError, st.analyse, [1, 2], [(0, 1, 2)])
        self.assertRaises(ValueError, st.analyse, [1, 2], [(1, 0, 1)])

    def test_exact_graph_survey(self):
        self.assertEqual(st.survey((4, 4, 4, 4)), (431, 34, 44, 0))
        self.assertEqual(st.survey((2, 3, 4, 5)), (193, 23, 48, 3))
        self.assertEqual(st.survey((3, 5, 7, 9)), (450, 132, 135, 76))

    def test_linear_variations_and_delays(self):
        # Independent differentiation of the nonlinear update by centered steps.
        mass, w = [F(3), F(5), F(6)], [(0, 1, F(1)), (1, 2, F(2))]
        base, _, _, _ = st.analyse(mass, w)
        direction = [F(1, 5), F(-1, 3), F(1, 2)]
        def updated(h):
            v = list(base)
            for i, j, c in w:
                extra = c*(1+h*direction[i])*(1+h*direction[j])
                v[i] += extra
                v[j] += extra
            return v
        self.assertEqual(updated(0), mass)
        actual = sum(d*(a-b)/2 for d, a, b in zip(direction, updated(1), updated(-1)))
        self.assertEqual(actual, sum(c*(direction[i]+direction[j])**2 for i, j, c in w))
        for gain in (.7, 1., 1.3):
            for delay in range(8):
                self.assertAlmostEqual(st.delayed_growth(gain, [0]*delay+[1]),
                                       gain**(1/(delay+1)))
            for refresh in (.01, .8, 1):
                growth = st.delayed_growth(gain, [.4, 0., .2, .4], refresh)
                self.assertEqual(growth > 1, gain > 1)
                self.assertEqual(growth < 1, gain < 1)


class Matter(unittest.TestCase):
    def test_field_follows_translation_and_part_of_rotation(self):
        c, e, k, mix = 8, 6, 2, 3
        # Along one Cartesian axis a rigid rotation gives this linear profile.
        for drift in (-10., 0., .75, 9.):
            rates = [drift+x for x in (-2, -1, 0, 1, 2)]
            w, kick, delta = m.sustained_rotation(rates, k, mix)
            self.assertAlmostEqual(math.fsum(w)/5, drift)
            self.assertAlmostEqual(math.fsum(kick), 0)
            self.assertAlmostEqual(sum(u*t for u, t in zip(rates, kick)), 12)
            self.assertEqual(delta, [-1.2, -.6, 0., .6, 1.2])
            u1, w1 = m.coupled_step(rates, w, c, e, k, mix, kick)
            self.assertLess(math.dist(rates, u1)+math.dist(w, w1), 1e-13)
        self.assertEqual(m.sustained_rotation(rates, 2, 0)[2], [0.]*5)

    def test_without_sustaining_impulse_rotation_decays(self):
        c, e, k, mix = 8, 6, 2, 3
        u, w = [1., 3., 5.], [0., 0., 0.]
        total = c*sum(u)+e*sum(w)
        for _ in range(400):
            u, w = m.coupled_step(u, w, c, e, k, mix)
            self.assertAlmostEqual(c*sum(u)+e*sum(w), total)
        self.assertLess(math.dist(u+w, [total/(3*(c+e))]*6), 1e-12)

    def test_pulse_entry_and_translation(self):
        for origin in ("core", "outer"):
            rows = m.layer_trace(20, 80, 8, 1, origin, 65)
            delta = rows[0][1]-rows[0][2]
            for k, u, v, mean in rows:
                self.assertAlmostEqual(mean, .01)
                self.assertAlmostEqual(u-v, delta/2**k)
            self.assertAlmostEqual(rows[-1][1], .01)
        self.assertEqual(m.layer_trace(20, 80, 0, 1, "outer", 80)[-1][2], 0.)
        self.assertAlmostEqual(m.renewal(.5, 100, 20, .5, 20, .5, 0), .5)
        self.assertAlmostEqual(m.renewal(.5, 100, 20, 0, 20, .5, 0), .4)

    def test_internal_rotation_independence(self):
        for turns in (.01, .2, .45):
            for drift in (-.3, .2, .65):
                def point(j, time):
                    phase = 2*math.pi*(j/6+turns*time)
                    return (math.cos(phase), math.sin(phase), time*drift)
                moves = [[b-a for a, b in zip(point(j, 0), point(j, 1))] for j in range(6)]
                center = [math.fsum(v)/6 for v in zip(*moves)]
                self.assertLess(math.dist(center, (0, 0, drift)), 1e-14)
                total = math.fsum(x*x for v in moves for x in v)/6
                self.assertAlmostEqual(total, drift**2+4*math.sin(math.pi*turns)**2)

    def test_feedback_and_thresholds(self):
        for a in (.001, .05, .1, .124, .125):
            low, high = m.folds(a)
            if a < .125:
                for z, count in ((low*.99, 1), (low, 2), ((low+high)/2, 3),
                                 (high, 2), (high*1.01, 1)):
                    roots = m.equilibria(a, z)
                    self.assertEqual(len(roots), count, (a, z, roots))
                    for x, slope in roots:
                        self.assertAlmostEqual(x, m.next_mass(x, a, z), places=11)
                    if count == 3:
                        self.assertEqual([v < 1 for _, v in roots], [True, False, True])
            else:
                self.assertEqual(low, high)
                self.assertEqual(m.equilibria(a, low), ((.5, 1.),))
        self.assertEqual(m.folds(.2), ())
        for z in (0, 3.9, 4., 4.1, 7.):
            self.assertEqual(m.next_mass(0., 0., z), 0.)
        for z, count in ((0, 1), (3, 1), (4, 2), (5, 3)):
            self.assertEqual(len(m.equilibria(0, z)), count)

    def test_mass_history(self):
        roots = m.equilibria(.05, 5)
        self.assertAlmostEqual(roots[1][0], .25)
        for start, end in ((0, 0), (.249, 0), (.251, 2), (5, 2)):
            x = start
            for _ in range(200):
                x = m.next_mass(x, .05, 5)
            self.assertAlmostEqual(x, roots[end][0])
        # Activation applied equally to launch and effective capture.
        for s in (1., .9):
            g = l.green(l.ORIGIN, s)
            for x in (0., .05, 5., 1000.):
                self.assertAlmostEqual(g*l.receptivity(x/(g+x), s), x/(1+x))

    def test_cross_generation_survival(self):
        for n in (1, 10, 100, 1000):
            self.assertEqual(math.prod(1-F(1, j+1) for j in range(1, n+1)), F(1, n+1))
            self.assertEqual(math.prod(1-F(1, (j+1)**2) for j in range(1, n+1)),
                             F(n+2, 2*n+2))

    def test_alloy_comparison(self):
        for components in m.ALLOYS.values():
            self.assertAlmostEqual(sum(row[1] for row in components), 1.)
        ti, pt, eta = m.electron_comparison()
        self.assertAlmostEqual(ti, .46061406, places=8)
        self.assertAlmostEqual(pt, .40357990, places=8)
        self.assertAlmostEqual(eta, .13199389, places=8)
        self.assertAlmostEqual(eta, 2*(ti/pt-1)/(ti/pt+1))
        self.assertLess(1e-14/eta, 8e-14)

    def test_tables(self):
        for name, data in m.TABLES.items():
            m.compare(Path(__file__).with_name(name).read_text(encoding="utf-8"),
                      m.csv_text(data()))
        self.assertRaises(ValueError, m.compare, "a,b\n1,2\n", "a,b\n1,3\n")

    def test_invalid_and_zero_inputs(self):
        self.assertEqual(l.contact((1, 0, 0), s=0).hit, 0)
        self.assertEqual(l.contact((1, 0, 0), b=0).hit, 0)
        for fn, args in ((l.green, ((.1, 0, 0),)), (l.green, ((1, 0, 0), -1)),
                         (l.finite, ((1, 1, 1), -1)), (l.pole_pair, (2, 2)),
                         (l.competitors, ([(l.ORIGIN, 1)],)),
                         (l.competitors, ([(l.DIRS[0], 1)]*2,)),
                         (m.layer_trace, (2, 5, 4, 1, "core", 3)),
                         (m.renewal, (1, 2, 1, 1, 3, 1, 0)),
                         (m.next_mass, (0, -2, 3))):
            self.assertRaises(ValueError, fn, *args)


if __name__ == "__main__":
    unittest.main(verbosity=2)
