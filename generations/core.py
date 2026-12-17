# SPDX-License-Identifier: Apache-2.0
"""Conditional calculations for adjacent generations. SI in a chosen common frame.

No empirical prior for the existence, masses, constants or transfer law of
other universes is assumed. Decimal precision controls numerical roundoff,
never the physical precision of the inputs. See README.md and scales.md.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from decimal import Decimal as D, localcontext
from functools import wraps

PREC = 76
PI = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628")
C = D(299792458)
KB = D("1.380649e-23")
H = D("6.62607015e-34")
EV = D("1.602176634e-19")
GEV = EV*10**9
AU = D(149597870700)
YEAR = D(31557600)
G = D("6.67430e-11")
MP = D("1.67262192595e-27")
ME = D("9.1093837139e-31")
U = D("1.66053906892e-27")
BOHR = D("5.29177210544e-11")
ALPHA = D("7.2973525643e-3")
MU = D("1836.152673426")
GF = D("1.1663787e-5")
GMSUN = D("1.3271244e20")
M_H_U = D("1.00782503191")
M_HE_U = D("4.00260325465")
ETA = D("6.115e-10")
Y = D(".245")
S_GAMMA = D("7.04")
T0 = D("2.72548")
H0_KM = D("67.4")
OM = D(".315")
GRE = D("106.75")
GMEV = D("10.75")
MREF = D("1e26")
ZERO, ONE = D(0), D(1)

with localcontext() as _ctx:
    _ctx.prec = PREC
    HBAR = H/(2*PI)
    MPC = 648000*10**6*AU/PI
    MSUN = GMSUN/G
    MH = M_H_U*U
    MHE = M_HE_U*U
    H0 = H0_KM*1000/MPC
    HL = H0*(1-OM).sqrt()
    RHO_L = 3*C**2*HL**2/(8*PI*G)


def precise(function):
    @wraps(function)
    def wrapped(*args,**kwargs):
        with localcontext() as ctx:
            ctx.prec = PREC
            return function(*args,**kwargs)
    return wrapped


def positive(*xs):
    if any(not isinstance(x,D) or not x.is_finite() or x<=0 for x in xs):
        raise ValueError("finite positive Decimal inputs required")


@dataclass(frozen=True)
class World:
    """Reference constants for one side, with a fixed c, h, k_B, e convention."""
    g: D = G
    h_vac: D = HL
    proton: D = MP
    electron: D = ME
    m_h: D = MH
    m_he: D = MHE
    alpha: D = ALPHA
    cmb: D = T0

    def __post_init__(self):
        positive(self.g,self.h_vac,self.proton,self.electron,self.m_h,
                 self.m_he,self.alpha,self.cmb)

    @property
    @precise
    def vacuum(self):
        return 3*C**2*self.h_vac**2/(8*PI*self.g)

    @property
    @precise
    def planck_mass(self):
        return (HBAR*C/self.g).sqrt()

    @property
    @precise
    def planck_time(self):
        return (HBAR*self.g/C**5).sqrt()

    @property
    @precise
    def bohr(self):
        return HBAR/(self.alpha*self.electron*C)

    @property
    @precise
    def alpha_gravity(self):
        return self.g*self.proton**2/(HBAR*C)

    @property
    @precise
    def horizon_temperature(self):
        return HBAR*self.h_vac/(2*PI*KB)

    @precise
    def scaled(self,s):
        """A common length and time factor. Dimensionless couplings unchanged."""
        positive(s)
        return replace(self,g=self.g*s*s,h_vac=self.h_vac/s,proton=self.proton/s,
                       electron=self.electron/s,m_h=self.m_h/s,m_he=self.m_he/s,
                       cmb=self.cmb/s)


HERE = World()


@dataclass(frozen=True)
class Unit:
    mass: D       # Assigned rest mass after exit, not a bound atom at the hot epoch.
    baryons: D    # Net baryons per unit.

    def __post_init__(self):
        positive(self.mass,self.baryons)


@precise
def mixture(world=HERE,y=Y):
    """Ideal H-1/He-4 example. y is the fraction of baryons residing in helium."""
    if not y.is_finite() or not ZERO<=y<=ONE:
        raise ValueError("invalid composition")
    nu = 1/(1-3*y/4)
    return Unit(nu*((1-y)*world.m_h+y*world.m_he/4),nu)


@precise
def elapsed_flat(a,*,matter=OM,hl=HL):
    """Dust plus positive vacuum; age from the formal a=0 endpoint, in s."""
    positive(a,matter,hl)
    if matter>=1:
        raise ValueError("vacuum fraction must be positive")
    x = ((1-matter)*a**3/matter).sqrt()
    # asinh, stable when x is very small as well as when x is large.
    if x<D("1e-22"):
        return 2*x*(1-x*x/6)/(3*hl)
    return 2*(x+(1+x*x).sqrt()).ln()/(3*hl)


@precise
def late_times(world=HERE):
    t_now = elapsed_flat(ONE,hl=world.h_vac)
    equal = world.cmb/world.horizon_temperature
    return {
        "age_dust_vacuum_yr":t_now/YEAR,
        "vacuum_efold_yr":1/(world.h_vac*YEAR),
        "cmb_equals_horizon_after_yr":(elapsed_flat(equal,hl=world.h_vac)-t_now)/YEAR,
        "cmb_equals_horizon_a":equal,
        "vacuum_T_K":world.horizon_temperature,
        "vacuum_radius_m":C/world.h_vac,
        "vacuum_J_m3":world.vacuum,
        "Lambda_per_m2":3*(world.h_vac/C)**2,
    }


@dataclass(frozen=True)
class Hole:
    mass: D = MREF
    spin: D = ZERO
    world: World = HERE

    def __post_init__(self):
        positive(self.mass)
        if not self.spin.is_finite() or not -ONE<=self.spin<=ONE:
            raise ValueError("Kerr spin outside [-1,1]")

    @precise
    def scales(self):
        """Isolated uncharged Kerr. The lifetime column always denotes chi=0."""
        g = self.world.g
        rg = g*self.mass/C**2
        s = ((1-self.spin)*(1+self.spin)).sqrt()
        rp = rg*(1+s)
        ra = rg*(2*(1+s)).sqrt()
        t0 = HBAR*C/(8*PI*KB*rg)
        th = t0*(2*s/(1+s))
        tau = 5120*PI*(g*self.mass)**2*self.mass/(HBAR*C**4)
        ent = PI*ra**2*C**3/(HBAR*g)
        return dict(radius_bl_m=rp,radius_area_m=ra,diameter_area_m=2*ra,
                    hawking_K=th,crossing_radius_s=ra/C,
                    angular_frequency_rad_s=C*self.spin/(2*rp),
                    entropy_kB=ent,schwarz_evap_ref_s=tau,
                    schwarz_evap_ref_yr=tau/YEAR,
                    de_sitter_small_parameter=rg*self.world.h_vac/C,
                    mass_in_planck_units=self.mass/self.world.planck_mass)


@precise
def size_projection(mass,spin=ZERO,load=ONE,world=HERE):
    """Map an area radius using the same conformal ratio as the number cells."""
    positive(mass,load)
    if load<1:
        raise ValueError("the primary alone contributes one unit")
    if not spin.is_finite() or abs(spin)>1:
        raise ValueError("invalid spin")
    f = ((1+((1-spin)*(1+spin)).sqrt())/2).sqrt()
    return 2*world.g*mass*f/(3*C**2*load)


@precise
def thermal_root(a,b,d):
    """Unique positive root of a*t^4 + b*t^3 = d. Normalize before iteration."""
    positive(a,d)
    if not b.is_finite() or b<0:
        raise ValueError("invalid matter coefficient")
    scale = (d/a).sqrt().sqrt()
    p = b/(a*scale)
    if p>100:
        raise ValueError("outside the intended high-temperature regime")
    x = ONE
    for _ in range(32):
        delta = ((x+p)*x**3-1)/((4*x+3*p)*x*x)
        x -= delta
        if abs(delta)<D("1e-70"):
            return scale*x
    raise ArithmeticError("thermal root not converged")


@precise
def age_integral(r):
    """Integral of z / sqrt(1 + r*(2+z^3)/3) on [0,1], r <= 0.01.

    Integrate the exact Taylor polynomials. The first omitted term controls
    truncation, before Decimal roundoff. Vacuum on the exit side is subtracted.
    """
    if not r.is_finite() or not ZERO<=r<=D(".01"):
        raise ValueError("radiation-dominated branch required")
    from math import comb
    total,coeff = ZERO,ONE
    for n in range(50):
        moment = sum(D(comb(n,j)*2**(n-j))/(3*j+2) for j in range(n+1))/3**n
        total += coeff*moment
        coeff *= -r*(2*n+1)/(2*n+2)
        if abs(coeff)<D("1e-73"):
            return total
    raise ArithmeticError("age series did not converge")


@dataclass(frozen=True)
class Transfer:
    """Inverse-scale match at exit. load counts disjoint old pressureless mass."""
    hole: Hole = Hole()
    new: World = HERE
    unit: Unit | None = None
    load: D = ONE
    extra: D = ZERO          # Decoupled radiation / ordinary bath at exit.
    gr: D = GRE
    gs: D = GRE
    eta: D = ETA

    def __post_init__(self):
        positive(self.load,self.gr,self.gs,self.eta)
        if not self.extra.is_finite() or self.extra<0 or self.load<1:
            raise ValueError("load >= 1 and extra >= 0 required")

    @property
    def marker(self):
        return self.unit if self.unit is not None else mixture(self.new)

    @property
    @precise
    def sigma(self):
        return S_GAMMA*self.marker.baryons/self.eta

    @property
    @precise
    def omega(self):
        return self.marker.mass*self.new.g/(3*self.hole.world.g*self.hole.mass*self.load)

    @precise
    def terms(self):
        a = PI**2*self.gr*(1+self.extra)/30
        count = 2*PI**2*self.gs/(45*self.sigma)
        b = 2*count*self.marker.mass*C**2/3
        old = self.hole.world
        d = old.g/self.new.g*old.vacuum*(HBAR*C)**3/self.omega**2
        return a,b,d,count

    @precise
    def mass_for_energy(self,theta):
        positive(theta)
        a,b,d,_ = self.terms()
        return self.hole.mass*(((a*theta+b)*theta**3)/d).sqrt()

    @precise
    def evaluate(self):
        a,b,d,norm = self.terms()
        theta = thermal_root(a,b,d)
        radiation = a*theta**4/(HBAR*C)**3
        n_new = norm*(theta/(HBAR*C))**3
        matter = self.marker.mass*n_new*C**2
        r = matter/radiation
        h_rad = (8*PI*self.new.g*radiation/(3*C**2)).sqrt()
        age = age_integral(r)/h_rad
        h_c = h_rad*(1+r).sqrt()
        om = self.omega
        n_old = n_new*om**3
        old = self.hole.world
        old_dust = self.hole.mass*self.load*n_old*C**2
        h_minus = (old.h_vac**2+8*PI*old.g*old_dust/(3*C**2)).sqrt()
        n_patch = 4*PI*n_new*(C/h_c)**3/3
        hole = self.hole.scales()
        return dict(omega=om,primary_kg=self.hole.mass,load=self.load,
                    marker_mass_kg=self.marker.mass,baryons_per_unit=self.marker.baryons,
                    entropy_per_unit_kB=self.sigma,extra_to_visible=self.extra,
                    exit_K=theta/KB,exit_GeV=theta/GEV,
                    old_matched_wave_K=om*theta/KB,exit_age_s=age,exit_H_per_s=h_c,
                    exit_free_time_s=1/h_c,exit_T_over_planck=theta/(self.new.planck_mass*C*C),
                    radiation_J_m3=radiation,matter_J_m3=matter,rho_m_over_r=r,
                    old_dust_J_m3=old_dust,old_H_per_s=h_minus,
                    n_new_per_m3=n_new,n_old_per_m3=n_old,
                    old_spacing_m=ONE/(n_old**(ONE/3)),new_spacing_m=ONE/(n_new**(ONE/3)),
                    units_per_hubble_ball=n_patch,
                    radius_projected_m=om*hole["radius_area_m"],
                    projected_over_planck=om*hole["radius_area_m"]/(C*self.new.planck_time),
                    entropy_shortfall_factor=hole["entropy_kB"]/self.sigma,
                    evaporation_over_old_efold=hole["schwarz_evap_ref_s"]*old.h_vac)


if __name__=="__main__":
    for k,v in {**Hole().scales(),**late_times(),**Transfer().evaluate()}.items():
        print(k,format(v,".11E"))
