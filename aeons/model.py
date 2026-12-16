# SPDX-License-Identifier: Apache-2.0
"""旧宇宙的冷末期与新宇宙的热初期。仅检验文中指定的有效模型。
All energies in J, masses in kg, lengths in m, temperatures in K.
No measured transition between aeons is assumed. Python standard library.
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path
from typing import NamedTuple

G = 6.67430e-11
C = 299792458.
HBAR = 6.62607015e-34 / math.tau
KB = 1.380649e-23
EV = 1.602176634e-19
MPC = 3.085677581491367e22
M_SUN = 1.3271244e20 / G  # nominal solar GM divided by adopted G
M_PL = math.sqrt(HBAR*C/G)  # non-reduced Planck mass
M_PROTON = 1.67262192595e-27
ETA_B = 6.115e-10
S_PER_PHOTON = 7.04
G_RHO = 10.75
G_S = 10.75
NEFF_BOUND = .107  # conditional benchmark from arXiv:2603.13226
H_LAMBDA = 67.4e3/MPC * math.sqrt(.685)
RHO_LAMBDA = 3*C*C*H_LAMBDA**2/(8*math.pi*G)  # energy density, J/m^3
LAMBDA_CRIT = 27/256


def _positive(*xs: float) -> None:
    if not all(math.isfinite(x) and x > 0 for x in xs):
        raise ValueError("expected finite positive inputs")


def dual_coefficients(coefficients, K):
    """Return ascending coefficients of (b')² for b(u) = K/a(-u)."""
    _positive(K)
    if len(coefficients) != 5:
        raise ValueError("need five coefficients, powers 0 through 4")
    return tuple(coefficients[4-j] * K**(2-j) for j in range(5))


def dual_w(w):
    return -2/3 - w


def background_pair(u, H, K):
    """Positive distance u in conformal time, expanding branches at -u and +u."""
    _positive(u,H,K)
    return 1/(H*u), K*H*u


def exponents(p):
    """For n~s³, deposited heat per label Q~s^p and constant effective g."""
    return (3+p)/4, 3*(p-1)/4


def thermal_ratios(s, q=1., p_old=0., p_new=2.):
    """Normalize both ratios at s=1. s=1/a_old, not a global clock."""
    _positive(s)
    return s**(q-p_old), s**(q-p_new)


def fraction(depth):
    """Conversion depth int Gamma dt >= 0, no inverse reactions."""
    if not (math.isfinite(depth) and depth >= 0):
        raise ValueError("expected finite nonnegative depth")
    return -math.expm1(-depth)


def delta_neff(depth, g_rho=G_RHO):
    """Instantaneous neutrino decoupling, same g between conversion and decoupling."""
    _positive(g_rho)
    f = fraction(depth)
    if f == 0:
        return math.inf  # no visible bath, normalized ratio undefined
    return g_rho/(7/4)*math.exp(-depth)/f


def min_depth(limit=NEFF_BOUND, g_rho=G_RHO):
    _positive(limit,g_rho)
    return math.log1p(g_rho/((7/4)*limit))


def entropy_target(nu=1., eta=ETA_B):
    """Required ordinary thermal entropy in k_B per label, nu net baryons per label."""
    _positive(nu,eta)
    return S_PER_PHOTON*nu/eta


def entropy_per_label(alpha_visible, g_rho=G_RHO, g_s=G_S):
    """Heat Q_vis = alpha_visible*hbar*c/d, n_label = d^-3."""
    _positive(alpha_visible,g_rho,g_s)
    A, B = math.pi**2*g_rho/30, 2*math.pi**2*g_s/45
    return B*(alpha_visible/A)**.75


def required_alpha(nu=1., eta=ETA_B, g_rho=G_RHO, g_s=G_S):
    _positive(g_rho,g_s)
    A, B = math.pi**2*g_rho/30, 2*math.pi**2*g_s/45
    return A*(entropy_target(nu,eta)/B)**(4/3)


def bath_at_separation(d, alpha_visible, g_rho=G_RHO):
    """Temperature inferred after local equilibration, with no dust rest energy."""
    _positive(d,alpha_visible,g_rho)
    return HBAR*C/(KB*d)*(30*alpha_visible/(math.pi**2*g_rho))**.25


def horizon_entropy(mass):
    _positive(mass)
    return 4*math.pi*(mass/M_PL)**2


def hawking_temperature(mass):
    _positive(mass)
    return HBAR*C**3/(8*math.pi*G*mass*KB)


def required_xi(mass, visible_fraction=1., nu=1.):
    """If alpha=xi*(M/m_Pl)^2, infer xi from the calibration."""
    _positive(mass,visible_fraction)
    if visible_fraction > 1:
        raise ValueError("fraction may not exceed 1")
    return required_alpha(nu)/visible_fraction*(M_PL/mass)**2


def heat_to_binding(xi, radius_ratio, strength=1., visible_fraction=1., nu=1.,
                    g_rho=G_RHO, g_s=G_S):
    """For a calibrated bath, equal masses and pair energy strength*GM²/(2R).
    radius_ratio=R/d, strength=(G_new M_new²)/(G_old M_old²) in consistent units.
    """
    _positive(xi,radius_ratio,strength,visible_fraction,g_rho,g_s)
    if visible_fraction > 1:
        raise ValueError("fraction may not exceed 1")
    return (8/3)*(g_s/g_rho)*xi*visible_fraction*radius_ratio/(strength*entropy_target(nu))


def isocurvature(p, delta_ln_n, delta_ln_alpha=0., delta_ln_f=0., delta_ln_nu=0.):
    """Log change of the baryon-to-entropy ratio on the matching surface.
    alpha here is the density-independent amplitude of Q per label.
    """
    return (1-p)*delta_ln_n/4 - .75*(delta_ln_alpha+delta_ln_f) + delta_ln_nu


def critical_radius(M, m, h=H_LAMBDA):
    """Critical length parameter R of the two-body potential (not the saddle radius)."""
    _positive(M,m,h)
    return (LAMBDA_CRIT*G*(M+m)/h**2)**(1/3)


def pair_potential(x, lam):
    _positive(x)
    if not (math.isfinite(lam) and lam >= 0):
        raise ValueError("expected nonnegative finite cosmological term")
    return -1/x + .5/x**2 - .5*lam*x**2


def pair_roots(lam):
    """Stationary radii in units of R. A double root is marginal, not a minimum."""
    if not (math.isfinite(lam) and lam >= 0):
        raise ValueError("expected nonnegative finite cosmological term")
    if lam > LAMBDA_CRIT:
        return ()
    if lam == LAMBDA_CRIT:
        return (4/3,)
    if lam == 0:
        return (1.,)

    def root(a, b, rising):
        for _ in range(130):
            x = a + (b-a)/2
            # Equivalently (x-1)/x**4 - lam. Avoid large fourth powers.
            value = ((x-1)/x)/x/x/x - lam
            if (value < 0) == rising:
                a = x
            else:
                b = x
        return (a+b)/2
    return root(1.,4/3,True), root(4/3,lam**(-1/3),False)


class Budget(NamedTuple):
    mass: float
    radiation: float
    matter: float
    total: float


def matched_budget(z, r):
    """z=a/a_c. Comoving energies a^4 rho in units of a_c^4 rho_rad,c.
    r=rho_m,c/rho_rad,c. Mass is in units of the final effective mass.
    The constant vacuum term on the new side is omitted here.
    """
    _positive(r)
    if not (math.isfinite(z) and z >= 0):
        raise ValueError("z must be finite and nonnegative")
    mass = min(z,1.)**2
    radiation = 1+(2*r/3)*(1-z**3) if z < 1 else 1.
    matter = r*z*mass
    return Budget(mass,radiation,matter,radiation+matter)


def smooth_budget(z, initial, amplitude):
    """Asymptotic alternative, not exact duality at every finite z.
    Units are fixed so the mass term tends to amplitude*z at large z.
    """
    _positive(initial,amplitude)
    if not math.isfinite(z) or z<0 or initial<=amplitude*math.pi/2:
        raise ValueError("need z >= 0 and positive residual radiation")
    mass=(z/math.hypot(1,z))**2
    debit=math.atan(z)-z/(1+z*z)
    radiation=initial-amplitude*debit
    matter=amplitude*z*mass
    return Budget(mass,radiation,matter,radiation+matter)


def future_depth_bound(mass, h_vacuum, dust_over_vacuum, area_factor=27.):
    """Model-specific ceiling for old-side processing with a fixed area cap.
    Assumes n~a^-3, H>=h_vacuum, speed<=c and area<=factor*pi*(GM/c^2)^2.
    """
    _positive(mass,h_vacuum,dust_over_vacuum,area_factor)
    return area_factor/8*(G*mass*h_vacuum/C**3)*dust_over_vacuum


class Endpoint(NamedTuple):
    mass_old: float
    omega: float
    radiation: float
    matter: float
    spacing_new: float
    spacing_old: float
    old_dust_over_vacuum: float
    separation_over_turnaround: float
    separation_over_horizon: float


def endpoint(energy=10e6*EV, rho_vac=RHO_LAMBDA, mass_final=M_PROTON,
             nu=1., f=1., g_rho=G_RHO, g_s=G_S):
    """Infer one predecessor for a fixed final trace mass and k_B T at z=1.
    rho_rad includes hidden radiation. f is the ordinary fraction just after
    the mass budget has been debited. Same G, shared comoving coordinates.
    """
    _positive(energy,rho_vac,mass_final,nu,f,g_rho,g_s)
    if f > 1:
        raise ValueError("fraction may not exceed 1")
    radiation = math.pi**2/30*g_rho*energy**4/(HBAR*C)**3/f
    n = 2*math.pi**2/45*g_s*(energy/(HBAR*C))**3/entropy_target(nu)
    matter = n*mass_final*C**2
    omega = math.sqrt(rho_vac/(radiation+2*matter/3))
    old_mass = mass_final/(3*omega)
    h_vac = math.sqrt(8*math.pi*G*rho_vac/(3*C*C))
    spacing = n**(-1/3)
    old_spacing = spacing/omega
    old_dust = old_mass*C**2/old_spacing**3
    turn = (G*2*old_mass/h_vac**2)**(1/3)
    return Endpoint(old_mass,omega,radiation,matter,spacing,old_spacing,
                    old_dust/rho_vac,old_spacing/turn,h_vac*old_spacing/C)


def required_vacuum(mass_old, energy=10e6*EV, mass_final=M_PROTON, **settings):
    """Energy density of the old vacuum for a specified predecessor mass."""
    _positive(mass_old)
    end = endpoint(energy=energy,mass_final=mass_final,**settings)
    return (mass_final/(3*mass_old))**2*(end.radiation+2*end.matter/3)


class Row(NamedTuple):
    name: str
    value: float
    unit: str


def benchmarks():
    """Named, versioned examples, not independent fits to observations."""
    sigma = entropy_target()
    alpha = required_alpha()
    depth = min_depth()
    eps = 10e6*EV
    d10 = bath_at_separation(1.,alpha)*KB/eps
    m_eff = M_PL*math.sqrt(alpha)
    rcrit = critical_radius(M_SUN,M_SUN)
    K = math.sqrt(9.2e-5/.685)
    end = endpoint()
    high = endpoint(1e12*1e9*EV,g_rho=106.75,g_s=106.75)
    return [
        Row("entropy_per_identity",sigma,"kB"),
        Row("alpha_visible",alpha,"1"),
        Row("heat_per_kBT",.75*sigma,"1"),
        Row("separation_at_10MeV",d10,"m"),
        Row("heat_per_identity_at_10MeV",alpha*HBAR*C/d10,"J"),
        Row("mass_if_xi_f_one",m_eff,"kg"),
        Row("hawking_T_if_xi_f_one",hawking_temperature(m_eff),"K"),
        Row("xi_times_f_at_solar_mass",required_xi(M_SUN),"1"),
        Row("solar_horizon_entropy",horizon_entropy(M_SUN),"kB"),
        Row("visible_to_solar_horizon",sigma/horizon_entropy(M_SUN),"1"),
        Row("mass_if_all_horizon_entropy_visible",M_PL*math.sqrt(sigma/(4*math.pi)),"kg"),
        Row("maximum_same_strength_heat_to_binding",heat_to_binding(1.,1.),"1"),
        Row("delta_neff_max_example",NEFF_BOUND,"1"),
        Row("conversion_depth_at_bound",depth,"1"),
        Row("converted_fraction_at_bound",fraction(depth),"1"),
        Row("delta_neff_at_90pct",delta_neff(-math.log(.10)),"1"),
        Row("delta_neff_at_99pct",delta_neff(-math.log(.01)),"1"),
        Row("dual_K_example",K,"1"),
        Row("self_dual_wall_coefficient",.315/K,"1"),
        Row("critical_R_two_solar_masses",rcrit,"m"),
        Row("critical_Estar_over_kB",G*M_SUN**2/(rcrit*KB),"K"),
        Row("de_Sitter_T_example",HBAR*H_LAMBDA/(2*math.pi*KB),"K"),
        Row("old_vacuum_example",RHO_LAMBDA,"J/m^3"),
        Row("trace_end_omega",end.omega,"1"),
        Row("trace_end_mass",end.mass_old,"kg"),
        Row("trace_end_mass_in_planck_units",end.mass_old/M_PL,"1"),
        Row("trace_end_dust_to_radiation",end.matter/end.radiation,"1"),
        Row("trace_end_spacing_old",end.spacing_old,"m"),
        Row("trace_end_spacing_over_turnaround",end.separation_over_turnaround,"1"),
        Row("trace_end_old_vacuum_for_one_sun",required_vacuum(M_SUN),"J/m^3"),
        Row("high_scale_mass_old",high.mass_old,"kg"),
        Row("high_scale_spacing_over_turnaround",high.separation_over_turnaround,"1"),
        Row("high_scale_spacing_over_horizon",high.separation_over_horizon,"1"),
    ]


def csv_text():
    import io
    out = io.StringIO()
    w = csv.writer(out,lineterminator="\n")
    w.writerow(Row._fields)
    w.writerows((k,format(x,'.11g'),u) for k,x,u in benchmarks())
    return out.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    opts = parser.add_mutually_exclusive_group()
    opts.add_argument("--write",action="store_true",help="显式更新同目录的 benchmarks.csv")
    opts.add_argument("--check",action="store_true",help="验证表中所有数值与程序一致")
    args = parser.parse_args()
    path = Path(__file__).with_name("benchmarks.csv")
    if args.write:
        path.write_text(csv_text(),encoding="utf-8")
    elif args.check:
        with path.open(encoding="utf-8",newline="") as f:
            got = list(csv.DictReader(f))
        ref = benchmarks()
        if len(got) != len(ref) or any(
            a["name"] != r.name or a["unit"] != r.unit or
            not math.isclose(float(a["value"]),r.value,rel_tol=1e-10)
            for a,r in zip(got,ref)
        ):
            sys.exit("数值表与当前模型不符")
        print(f"{len(got)} 项基准值复算一致")
    else:
        print(csv_text(), end="")
