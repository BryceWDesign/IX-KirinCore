"""Independent challenges to nominal 0D 'stable' D-T thermal equilibria.

No inferred plasma confinement, coil-plasma equilibrium, or experimental ignition.
The high-temperature operating points are *mathematical roots conditioned on
explicit* alpha deposition and energy confinement assumptions.

This module tests whether roots survive finite perturbations, a closed fuel
inventory, alpha retention changes, magnetic-pressure checks, and an empirical
stellarator scaling sensitivity. It never uses a 0D root to assert confinement.
"""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np
from scipy.integrate import solve_ivp

from .geometry import candidates
from .magnetics import on_axis_field, filament_field
from .circuits import copper_coil_screen
from .model_credibility import bosch_hale_dt_m3_s, burn_terms_bosch_hale, temperature_balance_roots
from .fusion import BREMS_COEFF_SI_EV
from .units import KEV_J, MEV_J, MU0


@dataclass(frozen=True)
class OperatingCase:
    """No-fueling 0D D-T case; explicitly does not represent Kirin hardware."""
    density_ions_m3: float = 1e20
    initial_temperature_kev: float = 10.0
    tau_reference_s: float = 5.0
    alpha_deposition: float = 0.8
    power_scaling_exponent: float = 0.0
    duration_s: float = 10.0
    fuel_depletion: bool = False
    initial_helium_fraction: float = 0.0

    def __post_init__(self):
        vals=(self.density_ions_m3,self.initial_temperature_kev,
              self.tau_reference_s,self.alpha_deposition,self.power_scaling_exponent,
              self.duration_s,self.initial_helium_fraction)
        if any(isinstance(x, bool) or not math.isfinite(float(x)) for x in vals):
            raise ValueError('all inputs must be finite numbers')
        if self.density_ions_m3<=0 or self.tau_reference_s<=0 or self.duration_s<=0:
            raise ValueError('density, confinement and duration must be positive')
        if not .2 < self.initial_temperature_kev < 100.0:
            raise ValueError('starting temperature must lie strictly inside Bosch-Hale authority')
        if not 0<=self.alpha_deposition<=1 or not 0<=self.power_scaling_exponent<=1:
            raise ValueError('alpha deposition and power exponent outside [0,1]')
        if self.power_scaling_exponent and self.alpha_deposition==0:
            raise ValueError('alpha-power-normalized scaling undefined at zero deposition')
        if not 0<=self.initial_helium_fraction<1:
            raise ValueError('initial_helium_fraction outside [0,1)')
        if self.initial_helium_fraction and not self.fuel_depletion:
            raise ValueError('pre-existing ash requires fuel_depletion=True')


def _terms(t: float, h: float, case: OperatingCase) -> dict:
    """Sealed D-T/He plasma at equal ion and electron temperatures.

    Initial n_D=n_T=n_ions/2, depleted equally. h is He4 ash created or
    initially present; initial He replaces D/T at equal total charge, so the
    available fuel starts with (1-initial_helium_fraction)*n_ions.
    Electron density is preserved by D + T -> He4, e.g. n_e=nd+nt+2*nHe.
    """
    n0=case.density_ions_m3
    f=case.initial_helium_fraction
    nf=n0*(1.-f)
    h0=n0*f/2  # initial helium replaces two singly charged fuel ions at fixed ne
    maxh=h0+nf/2
    if not .2<=t<=100 or not h0-1e-7*n0<=h<=maxh+1e-7*n0:
        raise ValueError('outside Bosch-Hale authority or nuclear inventory')
    h=min(max(h,h0),maxh)
    reacted=h-h0
    nd=nt=max(0.,nf/2-reacted)
    ne=nd+nt+2*h
    total_ions=nd+nt+h
    sv=bosch_hale_dt_m3_s(t)
    rate=nd*nt*sv
    deposited=rate*3.5*MEV_J*case.alpha_deposition
    reference=burn_terms_bosch_hale(10.,density_ions_m3=case.density_ions_m3,
                tau_reference_s=case.tau_reference_s,
                alpha_deposition=case.alpha_deposition)['deposited_alpha_w_m3']
    # Retains original alpha-power-only scaling convention as a separate,
    # deliberately non-predictive *sensitivity* rather than calling it ISS04.
    if case.power_scaling_exponent:
        if deposited <= 0:
            # Equivalent limiting tau_E -> infinity, demonstrably unphysical;
            # stop this idealized model instead of allowing a false success.
            raise ValueError('power-scaling singular at exhausted fusion fuel')
        tau=case.tau_reference_s*(deposited/reference)**(-case.power_scaling_exponent)
    else:
        tau=case.tau_reference_s
    stored=1.5*(ne+total_ions)*t*KEV_J
    rad=BREMS_COEFF_SI_EV*ne*(nd+nt+4*h)*math.sqrt(t*1000)
    transport=stored/tau
    return {'rate_m3_s':rate,'alpha_deposited_w_m3':deposited,'radiation_w_m3':rad,
            'transport_w_m3':transport,'net_w_m3':deposited-rad-transport,
            'tau_s':tau,'energy_j_m3':stored,'thermal_heat_capacity_j_m3_per_kev':1.5*(ne+total_ions)*KEV_J,
            'nD_m3':nd,'nT_m3':nt,'nHe_m3':h,'nE_m3':ne,'nI_m3':total_ions}


def integrate_operating_point(case: OperatingCase, *, samples: int=101) -> dict:
    """Integrate nonnegative closed-box fusion; fail outside temperature fit.

    State y=[T_kev, helium4 number density]. dU/dt accounts for changing
    thermal particle inventory. Background alpha particles, tritium breeding,
    fueling, recycling, ash removal and kinetic losses are NOT modeled.
    """
    if type(samples) is not int or not 3<=samples<=1001:
        raise ValueError('samples must be 3..1001')
    h0=case.density_ions_m3*case.initial_helium_fraction/2
    maxh=h0+case.density_ions_m3*(1-case.initial_helium_fraction)/2
    def rhs(_,y):
        t=float(np.clip(y[0],.2,100.))
        h=float(np.clip(y[1],h0,maxh))
        tm=_terms(t,h,case)
        reaction=tm['rate_m3_s'] if case.fuel_depletion else 0.
        # net energy = (dU/dT) Tdot + (dU/dh) hdot,
        # one D + one T -> one He, so (dU/dh)=-1.5*T*KEV_J.
        return [(tm['net_w_m3']+1.5*t*KEV_J*reaction)/tm['thermal_heat_capacity_j_m3_per_kev'],reaction]
    def minimum(_,y):return y[0]-.2
    def maximum(_,y):return 100.-y[0]
    def fuel_empty(_,y):return maxh-y[1]
    for e in (minimum,maximum,fuel_empty):e.terminal=True;e.direction=-1
    start=[case.initial_temperature_kev,h0]
    solve=solve_ivp(rhs,(0.,case.duration_s),start,events=[minimum,maximum,fuel_empty],
                    rtol=1e-8,atol=[1e-8,max(1e5,case.density_ions_m3*1e-10)],
                    max_step=min(.1,case.duration_s/100),dense_output=True)
    if not solve.success: raise ArithmeticError(solve.message)
    labels=['left_reactivity_authority_low','left_reactivity_authority_high','exhausted_DT_fuel']
    reason=next((labels[i] for i,v in enumerate(solve.t_events) if len(v)), 'duration_reached')
    t= np.linspace(0.,float(solve.t[-1]),samples)
    y=solve.sol(t)
    finaltemp=float(y[0,-1]);finalh=float(y[1,-1])
    end=_terms(float(np.clip(finaltemp,.2,100.)),float(np.clip(finalh,h0,maxh)),case)
    # Independently integrate power over the sampled numerical trajectory and
    # verify nuclear charge/baryon accounting, including emitted neutrons.
    sample_terms=[_terms(float(np.clip(tt,.2,100.)),float(np.clip(hh,h0,maxh)),case)
                  for tt,hh in zip(y[0],y[1])]
    power=np.asarray([z['net_w_m3'] for z in sample_terms])
    # Explicit trapezoid rule works with both supported NumPy 1.26 and 2.x.
    numerical_energy_integral=float(np.sum(.5*(power[1:]+power[:-1])*np.diff(t)))
    initial_energy=_terms(case.initial_temperature_kev,h0,case)['energy_j_m3']
    energy_residual=numerical_energy_integral-(end['energy_j_m3']-initial_energy)
    initial_nuclear=2*(case.density_ions_m3*(1-case.initial_helium_fraction)/2)+3*(case.density_ions_m3*(1-case.initial_helium_fraction)/2)+4*h0
    charge_error=max(abs(z['nE_m3']-case.density_ions_m3) for z in sample_terms)
    neutron_inventory=[float(hh-h0) for hh in y[1]]
    nucleon_error=max(abs(2*z['nD_m3']+3*z['nT_m3']+4*z['nHe_m3']+n-initial_nuclear)
                      for z,n in zip(sample_terms,neutron_inventory))
    return {'numerical_energy_integral_j_m3':numerical_energy_integral,
            'energy_balance_residual_j_m3':energy_residual,
            'max_charge_density_error_m3':charge_error,
            'max_nucleon_density_error_m3':nucleon_error,
            'assumptions':{'density_ions_m3':case.density_ions_m3,
               'initial_temperature_kev':case.initial_temperature_kev,
               'tau_reference_s':case.tau_reference_s,'alpha_deposition':case.alpha_deposition,
               'power_scaling_exponent':case.power_scaling_exponent,
               'fuel_depletion':case.fuel_depletion,'initial_helium_fraction':case.initial_helium_fraction,
               'duration_s':case.duration_s},
            'elapsed_s':float(solve.t[-1]),'stop_reason':reason,
            'final_temperature_kev':finaltemp,'end_helium_density_m3':finalh,
            'fraction_of_original_D_consumed':(finalh-h0)/(case.density_ions_m3*(1-case.initial_helium_fraction)/2),
            'end_net_w_m3':end['net_w_m3'], 'end_tau_assumed_s':end['tau_s'],
            'samples':{'time_s':t.tolist(),'temperature_kev':y[0].tolist()},
            'actual_coil_achieves_confinement':False,'nuclear_fusion_measured':False}


def magnetic_pressure_hardware_screen(t_kev: float, *, density_ions_m3: float=1e20,
                                      beta: float=.5, current_bound_a: float=600.,
                                      conductor_radius_m: float=.003) -> dict:
    """Compare hypothetical pressure with axis center field of bounded Kirin coils.

    This is a *necessary magnitude proxy only*, neither sufficient nor a
    universal requirement for a stellarator. It is not a reactor BOM.
    """
    nums=[t_kev,density_ions_m3,beta,current_bound_a,conductor_radius_m]
    if any(isinstance(x,bool) or not math.isfinite(float(x)) for x in nums):
        raise ValueError('all values must be finite')
    if not .2<=t_kev<=100 or density_ions_m3<=0 or not 0<beta<=1 or current_bound_a<=0 or conductor_radius_m<=0:
        raise ValueError('physical screen inputs outside bounds')
    coils=next(c for name,c in candidates() if name=='nine-coil-staggered')
    field_t=sum(abs(on_axis_field(c.radius_m, -c.center_m[2],turns=c.turns,current_a=current_bound_a)) for c in coils)
    # The physical plasma force balance remains unsolved. No proof a uniform
    # pressure screen captures local beta or confining surface geometry.
    p=2.*density_ions_m3*t_kev*KEV_J
    b=math.sqrt(2.*MU0*p/beta)
    ratio=b/field_t
    nominal_power=sum(copper_coil_screen(radius_m=c.radius_m,turns=c.turns,
                wire_radius_m=conductor_radius_m,current_a=current_bound_a)['resistive_power_w'] for c in coils)
    return {'temperature_kev':float(t_kev),'assumed_beta':float(beta),'assumed_pressure_pa':p,
            'required_magnitude_t':b,'axis_field_at_all_current_bounds_t':field_t,
            'field_ratio_required_to_axis':ratio,'coil_current_bound_a':current_bound_a,
            'illustrative_dc_copper_power_w_at_bound':nominal_power,
            'unqualified_linear_current_extrapolation_a':current_bound_a*ratio,
            'unqualified_copper_extrapolation_w':nominal_power*ratio**2,
            'external_coil_for_thermally_stable_DT_operating_point_qualified':False,
            'self_consistent_plasma_equilibrium_solved':False}


def iss04_empirical_s(*,minor_radius_m:float,major_radius_m:float,heating_mw:float,
                      density_1e19_m3:float,field_t:float,rotational_transform_2thirds:float,
                      renormalization:float=1.) -> float:
    """ISS04 empirical stellarator confinement, not a machine-independent law.

    tau_E(s)=0.134 * a(m)^2.28 * R(m)^0.64 * P(MW)^-0.61 *
       ne(10^19 m^-3)^0.54 * B(T)^0.84 * iota_2/3^0.41 * f_ren.
    Only valid as an empirical comparative sensitivity at measured/calibrated
    stellarator geometry; the original Kirin coil design lacks iota and an H factor.
    """
    args=(minor_radius_m,major_radius_m,heating_mw,density_1e19_m3,field_t,
          rotational_transform_2thirds,renormalization)
    if any(isinstance(x,bool) or not math.isfinite(float(x)) or x<=0 for x in args):
        raise ValueError('ISS04 inputs must be finite positive numbers')
    a,r,p,n,b,i,h=map(float,args)
    return .134*a**2.28*r**.64*p**(-.61)*n**.54*b**.84*i**.41*h


def root_robustness_campaign() -> dict:
    """Frozen assumptions, separate numerical/engineering vetoes; no tuning to succeed."""
    roots_fixed=temperature_balance_roots()
    roots_scaled=temperature_balance_roots(power_scaling_exponent=.6)
    upper_fixed=next(r for r in roots_fixed if r['classification']=='locally_stable_in_0D_model')
    upper_scaled=next(r for r in roots_scaled if r['classification']=='locally_stable_in_0D_model')
    cases=[]
    for name,root,exponent in [('fixed_tau',upper_fixed,0.),('alpha_power_scaled_tau',upper_scaled,.6)]:
        t=root['temperature_kev']
        magnetic=magnetic_pressure_hardware_screen(t)
        trajectories={}
        for variation in (-.02,.02):
            key=('below' if variation<0 else 'above')+'_2pct'
            trajectories[key]=integrate_operating_point(OperatingCase(
                initial_temperature_kev=t*(1+variation),duration_s=20.,
                power_scaling_exponent=exponent),samples=401)
        for depleted in (False,True):
            key='closed_fuel_20s' if depleted else 'fixed_fuel_20s'
            trajectories[key]=integrate_operating_point(OperatingCase(
                initial_temperature_kev=t,duration_s=20.,fuel_depletion=depleted,
                power_scaling_exponent=exponent),samples=401)
        cases.append({'name':name,'model_root_keV':t,
          'fixed_0d_local_stability':root['classification'],'magnetic_screen':magnetic,
          'trajectories':trajectories,
          'root_proven_as_achievable_physical_plasma':False})
    # Structured sensitivity rather than an arbitrary percentage of success.
    grid=[]
    for tau in (.5,1.,2.,5.,10.):
        for alpha in (.2,.5,.8,1.):
            roots=temperature_balance_roots(tau_reference_s=tau,alpha_deposition=alpha)
            grid.append({'tau_assumed_s':tau,'alpha_assumed':alpha,
                         'local_equilibria_in_fit_range':len(roots),
                         'locally_stable_roots_0D':[r['temperature_kev'] for r in roots if r['classification']=='locally_stable_in_0D_model']})
    iss=iss04_empirical_s(minor_radius_m=.5,major_radius_m=5.5,heating_mw=7.,
                    density_1e19_m3=7.,field_t=2.5,rotational_transform_2thirds=.9)
    coils=next(c for name,c in candidates() if name=='nine-coil-staggered')
    # Symmetry obstruction: coaxial axial rings cannot make Solov'ev's
    # nonzero toroidal component, even at their imposed current bound.
    offaxis=np.array([[1.2,0.,0.]])
    combined=sum((filament_field(c,offaxis,current_a=600.,segments=256)[0] for c in coils), np.zeros(3))
    toroidal_gate={'comparison_point_R_m':1.2,
                   'solovev_reference_Bphi_t':1.0,
                   'nine_coaxial_ring_Bphi_t':float(combined[1]),
                   'solovev_equilibrium_is_produced_by_Kirin_coils':False}
    return {'model':'conditional_Bosch_Hale_zeroD_and_separate_coil_pressure_screen',
            'pressure_screen_is_necessary_magnitude_proxy_only':True,
            'toroidal_component_gate':toroidal_gate,
            'upper_root_challenges':cases,'parameter_sensitivity_grid':grid,
            'illustrative_ISS04':{'assumed_geometry_a_m':.5,'assumed_major_radius_m':5.5,
             'assumed_heating_mw':7.,'assumed_density_1e19_m3':7.,
             'assumed_field_t':2.5,'assumed_iota_2thirds':.9,
             'empirical_tau_s':iss,
             'heating_doubled_tau_s':iss*2**(-.61),
             'not_a_Kirin_confinement_prediction':True},
            'physical_confinement_demonstrated':False,
            'fusion_ignition_measured':False,
            'all_five_physical_fusion_gates_open':True}
