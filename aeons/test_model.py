# SPDX-License-Identifier: Apache-2.0
"""Reproduce the mathematical checks with 'python3 aeons/test_model.py'."""
import math
import random
import unittest
import model as m


class CrossoverTests(unittest.TestCase):
    def same(self, a, b, rel=3e-12, abs_tol=0.):
        self.assertTrue(math.isclose(a,b,rel_tol=rel,abs_tol=abs_tol), (a,b))

    def test_time_orientation(self):
        for u in (1.,1e-6,1e-12):
            old,new = m.background_pair(u,.7,1.4)
            self.same(old*new,1.4)
            self.same(new/(2*(1.4*.7*u*u/2)),1/u)
            near,early = m.background_pair(u/2,.7,1.4)
            self.assertTrue(near > old and early < new)
            self.same(near/early,4*old/new)

    def test_units_and_hierarchy(self):
        rng=random.Random(10)
        for _ in range(200):
            T,E,omega = (10**rng.uniform(-20,20) for _ in range(3))
            self.same((T/omega)/(E/omega),T/E)
        self.same(m.thermal_ratios(1e-6)[0],1e-6)
        self.same(m.thermal_ratios(1e-6)[1],1e6)
        self.same(m.thermal_ratios(1e-4,2,0,2)[1],1)
        self.same(m.thermal_ratios(1e-4,1,0,4)[1],1e12)

    def test_friedmann_reciprocity(self):
        rng=random.Random(23)
        for _ in range(500):
            a,K=(10**rng.uniform(-5,5) for _ in range(2))
            f=[10**rng.uniform(-8,8) for _ in range(5)]
            def val(coef,x):
                return sum(v*x**j for j,v in enumerate(coef))
            g=m.dual_coefficients(f,K)
            self.same(val(g,K/a),K**2/a**4*val(f,a))
            for x,y in zip(f,m.dual_coefficients(g,K)):
                self.same(x,y)
        self.same(m.dual_w(-1),1/3)
        self.same(m.dual_w(0),-2/3)
        self.same(m.dual_w(1/3),-1)

    def test_matter_transfer(self):
        # Compare independent integration with the closed-form budget.
        for r in (.01,1.,5.5):
            R=1+2*r/3
            h=1/1000
            for i in range(1000):
                z=i*h
                # dR/dz = -r z dm/dz, m=z^2. Simpson on each interval.
                R-=2*r*h*(z*z+4*(z+h/2)**2+(z+h)**2)/6
                b=m.matched_budget((i+1)*h,r)
                self.same(R,b.radiation)
                self.same(b.total, 1+2*r/3+r/3*((i+1)*h)**3)
            self.same(R,1.)
            for z in (.03,.7,1.,1.5,8.):
                h=1.e-6
                slope=(m.matched_budget(z+h,r).total-m.matched_budget(z-h,r).total)/(2*h)
                self.same(slope,r*m.matched_budget(z,r).mass,abs_tol=4e-6)
            self.same(m.matched_budget(1.5,r).total,1+1.5*r)

    def test_smooth_exit(self):
        for z in [0.,.001,.1,1.,2.,1.e3]:
            b=m.smooth_budget(z,2.,1.)
            self.same(b.total,2+z-math.atan(z))
            self.assertGreater(b.radiation,2-math.pi/2)
        q=m.smooth_budget(.01,2.,1.)
        self.same((q.total-2)/.01**3,1/3,rel=1.e-4)
        self.assertRaises(ValueError,m.smooth_budget,1.,1.,1.)

    def test_old_side_causal_bound(self):
        limit=m.min_depth()
        f=m.fraction(limit)
        vac=m.required_vacuum(m.M_SUN,f=f)
        q=m.endpoint(rho_vac=vac,f=f)
        h=math.sqrt(8*math.pi*m.G*vac/(3*m.C**2))
        area=27*math.pi*(m.G*m.M_SUN/m.C**2)**2
        bound=m.future_depth_bound(m.M_SUN,h,q.old_dust_over_vacuum)
        self.same(bound,area*m.C/(3*h*q.spacing_old**3))
        self.assertLess(bound,2.e-69)

    def test_trace_and_vacuum(self):
        random_source=random.Random(113)
        for _ in range(300):
            T=10**random_source.uniform(5,19)*m.EV
            rho=10**random_source.uniform(-80,4)
            nu=random_source.uniform(.1,100)
            g=random_source.uniform(10.75,106.75)
            f=random_source.uniform(.05,1)
            kw=dict(nu=nu,f=f,g_rho=g,g_s=g)
            q=m.endpoint(energy=T,rho_vac=rho,**kw)
            self.same(m.required_vacuum(q.mass_old,T,**kw),rho)
            self.same(q.spacing_new/q.spacing_old, q.omega)
            self.same(3*q.mass_old*q.omega,m.M_PROTON)
            self.same(q.old_dust_over_vacuum,1/(3*q.radiation/q.matter+2))
            self.same(q.separation_over_turnaround**3,4*math.pi*(q.radiation/q.matter+2/3))
            self.assertGreater(q.separation_over_turnaround,2)
            self.same(m.KB*m.bath_at_separation(q.spacing_new,m.required_alpha(nu,g_rho=g,g_s=g),g),T)

    def test_conversion_independent_integration(self):
        # Comoving X+R remains fixed. Here Gamma/H changes with N=ln a.
        def rate(N,x):
            return -(1+2*N)*x
        x,visible=1.,0.
        h=1/2000
        for i in range(4000):
            n=i*h
            k1=rate(n,x)
            k2=rate(n+h/2,x+h*k1/2)
            k3=rate(n+h/2,x+h*k2/2)
            k4=rate(n+h,x+h*k3)
            dx=(k1+2*k2+2*k3+k4)*h/6
            x+=dx
            visible-=dx
        self.same(x+visible,1.)
        self.same(visible,m.fraction(6.))
        self.same(43/7*x/visible,m.delta_neff(6.))

    def test_extra_radiation_limit(self):
        for limit in (1.e-6,.107,.3,1.,10.):
            D=m.min_depth(limit)
            self.same(m.delta_neff(D),limit)
            self.same(m.fraction(D),43/(43+7*limit))
        self.assertLess(m.delta_neff(math.log(100)),m.NEFF_BOUND)
        self.assertGreater(m.delta_neff(math.log(10)),m.NEFF_BOUND)
        self.assertEqual(m.delta_neff(0),math.inf)
        self.same(m.fraction(1.e-16),1.e-16)

    def test_entropy_inversion(self):
        for nu in (1.,1.23,4.,197.):
            for g,h in ((10.75,10.75),(3.36,3.91),(106.75,106.75)):
                alpha=m.required_alpha(nu,g_rho=g,g_s=h)
                self.same(m.entropy_per_label(alpha,g,h),m.entropy_target(nu))
        for M in [m.M_PL,.07,1.e10,m.M_SUN]:
            self.same(m.horizon_entropy(M)*m.KB*m.hawking_temperature(M),M*m.C**2/2)
            self.same(.9*m.required_xi(M,.9)*(M/m.M_PL)**2,m.required_alpha())
        end=m.endpoint()
        self.same(end.mass_old/m.M_PL,.959813282035,rel=2e-9)
        self.same(m.required_xi(m.M_SUN),1.3929438691e-63,rel=1e-9)

    def test_distortion_identity(self):
        # Direct comparison of independent cells, not a linearized fluctuation.
        def yield_ratio(n,alpha,f,nu,p):
            radiation=f*n*alpha*n**(p/3)
            return n*nu/radiation**.75
        for p in [0.,.3,1.,1.5,2.]:
            a=yield_ratio(1,1,1,1,p)
            b=yield_ratio(4,3,.75,2,p)
            self.same(math.log(b/a),m.isocurvature(p,math.log(4),math.log(3),math.log(.75),math.log(2)))
            q,power=m.exponents(p)
            self.same(3*q-3,power)
        self.same(m.isocurvature(1,20),0)

    def test_local_binding_obstruction(self):
        for xi in [1.,.35,1e-15]:
            mass=m.M_PL*math.sqrt(m.required_alpha()/xi)
            for d in [1.,1e7,1e14]:
                ratio=m.KB*m.bath_at_separation(d,m.required_alpha())/(m.G*mass**2/(2*.4*d))
                self.same(ratio,m.heat_to_binding(xi,.4))
        self.assertLess(m.heat_to_binding(1.,1.),2.32e-10)

    def test_saddle_node(self):
        self.assertEqual(m.pair_roots(0),(1.,))
        self.assertEqual(m.pair_roots(m.LAMBDA_CRIT),(4/3,))
        self.assertEqual(m.pair_roots(.106),())
        for lam in (1.e-9,.001,.05,.1,m.LAMBDA_CRIT-1.e-8):
            x,y=m.pair_roots(lam)
            self.assertTrue(1<x<4/3<y)
            self.assertLess(m.pair_potential(x,lam),m.pair_potential(y,lam))
            for z in (x,y):
                self.same(lam*z**4+1,z)
        R=m.critical_radius(m.M_SUN,m.M_SUN)
        self.same(m.H_LAMBDA**2*R**3/(2*m.G*m.M_SUN),m.LAMBDA_CRIT)

    def test_invalid_settings(self):
        for f,args in [(m.fraction,(-1,)),(m.required_alpha,(0,)),(m.entropy_per_label,(math.nan,)),
                       (m.pair_roots,(-.1,)),(m.thermal_ratios,(0,)),(m.matched_budget,(-1,1)),
                       (m.required_xi,(8,2)),(m.dual_coefficients,([1],1)),(m.min_depth,(0,))]:
            self.assertRaises(ValueError,f,*args)
        self.assertRaises(ValueError,m.endpoint,f=1.5)


if __name__=="__main__":
    unittest.main(verbosity=2)
