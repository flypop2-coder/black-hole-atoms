# SPDX-License-Identifier: Apache-2.0
"""Conditional tests of size, radiation, counts, late clocks and early expansion.

Every bound is conditional on the channel specified, see closure.md. In
particular visible entropy does not include the entropy of a horizon.
"""
from __future__ import annotations

from dataclasses import replace
from decimal import Decimal as D

from core import (PI, C, HBAR, YEAR, KB, EV, GEV, HERE, BOHR, ZERO, ONE, S_GAMMA,
                  OM, MSUN, Hole, Transfer, Unit, elapsed_flat, positive, precise)

ZETA3 = D("1.202056903159594285399738161511449990764986292340498881792271555341838205786313")
AS_LOG = D("3.044")
R_TENSOR = D(".036")


@precise
def horizon_to_hydrogen(t=Transfer()):
    """Single 1H marker, not a rescaled cosmic *average* masquerading as H."""
    w = t.new
    h = replace(t,unit=Unit(w.m_h,ONE))
    # Direct geometric proxy and separate trial 1/r binding calculation.
    proj = h.omega*t.hole.scales()["radius_area_m"]
    grav = w.g*w.m_h*w.electron/(HBAR*C)
    required = w.alpha*HBAR*C/(w.g*w.electron)
    return dict(projection_m=proj,bohr_m=w.bohr,
                bohr_over_projection=w.bohr/proj,
                gravitational_coupling=grav,trial_gravity_radius_m=HBAR/(grav*w.electron*C),
                trial_gravity_mass_required_kg=required,
                coulomb_ground_state_eV=w.electron*C**2*w.alpha**2/(2*EV),
                projection_over_lpl=proj/(C*w.planck_time),
                bohr_ratio_to_tabulated=w.bohr/BOHR)


@precise
def thermal_transfer(t=Transfer()):
    """Direct frequency scaling of Hawking temperature; no thermalization implied."""
    b = t.hole
    spin0 = replace(b,spin=ZERO).scales()
    sc = b.scales()
    out = t.evaluate()
    t_hot = out["exit_K"]
    om = t.omega
    ratio = spin0["hawking_K"]/(t_hot*om)
    result = dict(direct_rescaled_hawking_K=sc["hawking_K"]/om,
                  hawking_over_target=sc["hawking_K"]/(om*t_hot),
                  schwarz_over_target=ratio,
                  schwarz_efolds=ratio.ln(),
                  schwarz_redshift_only_yr=ratio.ln()/(YEAR*b.world.h_vac),
                  schwarz_fraction_of_energy_density=ratio**-4)
    if ratio>=1:
        # Solving 2s/(1+s)=1/ratio. Avoid losing all digits in 1-chi.
        s = ONE/(2*ratio-1)
        result.update(spin_gap_for_equality=s*s/(1+((1-s)*(1+s)).sqrt()))
    return result


@precise
def old_inventory(world=HERE,matter=OM):
    """Reference epoch, matter + vacuum background, photons as a small test fluid."""
    photons = 2*ZETA3/PI**2*(KB*world.cmb/(HBAR*C))**3
    energy = PI**2*(KB*world.cmb)**4/(15*(HBAR*C)**3)
    if not matter.is_finite() or not ZERO<matter<ONE:
        raise ValueError("positive matter and vacuum fractions required")
    mass = world.vacuum*matter/((1-matter)*C**2)
    return mass,photons,energy


@precise
def entropy_tests(t=Transfer()):
    old = t.hole.world
    mass_density,n_gamma,_ = old_inventory(old)
    max_mass = mass_density*t.sigma/(S_GAMMA*n_gamma)
    f = Hole(ONE,t.hole.spin,old).scales()["entropy_kB"]
    matched = (t.sigma/f).sqrt()
    return dict(visible_entropy_equal_max_kg=max_mass,
                visible_entropy_fraction_max=max_mass/(t.hole.mass*t.load),
                bh_equal_thermal_kg=matched,
                bh_equal_in_planck=matched/old.planck_mass,
                primary_horizon_over_visible=(t.hole.mass/matched)**2)


@precise
def overlap(t=Transfer(),matter=OM):
    """A trial conserved comoving inventory and the resulting photon floor.

    All dust is assigned to the cohort. Old photons are free-streaming. The
    returned time is a matching slice, never the time to the infinite boundary.
    The denominator vacuum is specified independently, so a large ratio is
    evidence *against* the joint inputs.
    """
    old,new = t.hole.world,t.new
    out = t.evaluate()
    gamma = old.g/new.g
    x = t.hole.mass*t.load
    rho0,n_gamma,u0 = old_inventory(old,matter)
    n0 = rho0/x
    a = (n0/out["n_old_per_m3"])**(ONE/3)
    photon = u0/a**4
    omega = t.omega
    predicted = gamma*photon/omega**2
    conflict = predicted/new.vacuum
    start = elapsed_flat(ONE,hl=old.h_vac,matter=matter)
    sample = elapsed_flat(a,hl=old.h_vac,matter=matter)
    # R = (X/X0)^(4/3) / (1+2r/3). X0 removes the small matter correction.
    coef,_,_,norm = t.terms()
    x0 = rho0/norm*(coef*HBAR*C*new.vacuum/(u0*gamma**2*old.vacuum))**(D(3)/4)
    upper = x0*(1+D(".02")/3)**(D(3)/4)
    # Needed to match the target vacuum without any photon loss, keeping the
    # observed reference epoch fixed. The two implied scale factors must agree.
    a_radiation = (gamma*u0/(new.vacuum*omega**2)).sqrt().sqrt()
    return dict(reference_density_kg_m3=rho0,reference_photons_per_m3=n_gamma,
                reference_photon_J_m3=u0,reference_primaries_per_m3=n0,
                sample_expansion=a,sample_age_yr=sample/YEAR,from_reference_yr=(sample-start)/YEAR,
                sample_photon_K=old.cmb/a,sample_photon_J_m3=photon,
                sample_photon_over_vacuum=photon/old.vacuum,
                required_expansion_from_photons=a_radiation,
                required_age_from_photons_yr=elapsed_flat(a_radiation,hl=old.h_vac,matter=matter)/YEAR,
                assigned_vacuum_J_m3=predicted,vacuum_ratio=conflict,
                photon_survival_upper=ONE/conflict,
                mass_factor_required=conflict**(D(3)/4),
                photon_reference_kg=x0,photon_upper_kg=upper,
                photon_upper_over_pl=upper/old.planck_mass)


@precise
def opacity(t=Transfer(),capture_factor=D(27)):
    """Optical depth needed vs. a trial upper cap on a uniform capture cross section."""
    positive(capture_factor)
    late = overlap(t)
    a = late["sample_expansion"]
    if a<1:
        raise ValueError("sample precedes reference")
    hole = t.hole
    old = hole.world
    cross = capture_factor*PI*(old.g*hole.mass/C**2)**2
    upper = late["reference_primaries_per_m3"]*cross*C*(1-a**-3)/(3*old.h_vac)
    return dict(optical_required=max(ZERO,late["vacuum_ratio"].ln()),
                optical_trial_upper=upper,
                all_mass_trial_ceiling=capture_factor*OM/(24*(1-OM)*D(3).sqrt()*t.load))


@precise
def common_survival_bound(t=Transfer()):
    """Necessary bound if positive photon survival = dust retention q.

    For either finite or infinite depth C>=1, and 0<=r<=.01. This is an
    analytic inequality. It avoids seeking q at a numerically unresolved 1-q.
    """
    upper_mass = overlap(t)["photon_upper_kg"]
    q_max = min(ONE,(upper_mass/t.hole.mass)**(D(4)/3))
    return dict(q_upper=q_max,third_and_older_upper=q_max**2,
                older_than_third_upper=q_max**3)


@precise
def vacuum_step(t=Transfer()):
    """Dimensionless vacuum recurrence, before any survival factor is applied."""
    old,new = t.hole.world,t.new
    link = overlap(t)
    before = HBAR*old.g**2*old.vacuum/C**7
    after = HBAR*new.g**2*new.vacuum/C**7
    multiplier = link["vacuum_ratio"]*after/before
    return dict(before=before,target=after,factor=multiplier,photon_floor=before*multiplier)


@precise
def hawking_source(t=Transfer()):
    """Illustrative old-side continuous Schwarzschild blackbody source.

    In the constant-M, constant-H approximation and zero initial wave energy
    per primary, the exact per-primary answer is P/H * (1-exp(-H dt)).
    The steady value here is a scale, not an indefinitely sustainable flux.
    """
    sc = t.hole.scales()
    out = t.evaluate()
    old = t.hole.world
    power = t.hole.mass*C**2/(3*sc["schwarz_evap_ref_s"])
    q_eq = power/old.h_vac
    q_goal = D(3)/4*t.gr/t.gs*t.sigma*KB*out["old_matched_wave_K"]
    q_vac = t.new.vacuum*t.omega**2*t.new.g/old.g/out["n_old_per_m3"]
    age = overlap(t)["from_reference_yr"]*YEAR
    if age<0:
        raise ValueError("sample is before the reference epoch")
    return dict(schwarz_power_W=power,steady_J=q_eq,
                sample_de_sitter_J=q_eq*(1-(-old.h_vac*age).exp()),
                trial_wave_needed_J=q_goal,steady_over_trial_wave=q_eq/q_goal,
                allowed_by_vacuum_J=q_vac,steady_over_vacuum=q_eq/q_vac)


@precise
def hole_thresholds(w=HERE):
    test = Hole(ONE,ZERO,w).scales()
    return dict(cmb_equal_kg=test["hawking_K"]/w.cmb,
                lifetime_one_efold_kg=(1/(test["schwarz_evap_ref_s"]*w.h_vac))**(ONE/3),
                planck_kg=w.planck_mass,
                nariai_kg=C**3/(3*D(3).sqrt()*w.g*w.h_vac))


@precise
def expansion_limits(t=Transfer(),r_limit=R_TENSOR,ln_as=AS_LOG):
    """Counting test and *optional* post-inflation tensor comparison."""
    positive(r_limit)
    a,_,_,b = t.terms()
    beta = 8*PI*t.new.g*a/(3*C**2*(HBAR*C)**3)
    p = b*t.marker.mass*C**2/a
    k = (4*PI/3)*b/HBAR**3/(beta*beta.sqrt())
    # N = k/[theta*(theta+p)]^(3/2). Stable form of the positive root.
    power = k**(D(2)/3)
    e1 = 2*power/((p*p+4*power).sqrt()+p)
    hmax = PI*(r_limit*ln_as.exp()*D("1e-10")/(16*PI)).sqrt()*t.new.planck_mass*C**2/HBAR
    from core import thermal_root
    e_h = thermal_root(beta,beta*p,hmax**2)
    return dict(one_per_hubble_GeV=e1/GEV,one_per_hubble_primary_kg=t.mass_for_energy(e1),
                tensor_H_per_s=hmax,tensor_exit_GeV=e_h/GEV,
                tensor_primary_upper_kg=t.mass_for_energy(e_h))


@precise
def spread(masses,weights):
    """Mean mass and entropy multiplier, for a common spin and nonnegative weights."""
    if len(masses)!=len(weights) or not masses:
        raise ValueError("masses and weights must be paired")
    positive(*masses)
    if any(not w.is_finite() or w<0 for w in weights) or sum(weights)==0:
        raise ValueError("invalid weights")
    mean = sum(w*m for w,m in zip(weights,masses))/sum(weights)
    factor = sum(w*m*m for w,m in zip(weights,masses))/sum(weights)/mean**2
    return mean,factor


if __name__=="__main__":
    for fn in (horizon_to_hydrogen,thermal_transfer,entropy_tests,overlap,vacuum_step,
               hawking_source,hole_thresholds,expansion_limits,opacity,common_survival_bound):
        print(fn.__name__)
        for key,value in fn().items():
            print(" ",key,format(value,".10E"))
    print("solar count",Transfer(Hole(MSUN)).evaluate()["units_per_hubble_ball"])
