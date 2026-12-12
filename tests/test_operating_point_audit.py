"""Falsification checks for mathematical roots and their unproven realizability."""
import math
from dataclasses import replace
import numpy as np
import pytest

from kirincore.operating_point_audit import (
    OperatingCase, integrate_operating_point, magnetic_pressure_hardware_screen,
    iss04_empirical_s, root_robustness_campaign, _terms)
from kirincore.model_credibility import temperature_balance_roots, bosch_hale_dt_m3_s
from kirincore.geometry import candidates
from kirincore.magnetics import filament_field,on_axis_field
from kirincore.units import MU0,KEV_J


@pytest.mark.parametrize('kwargs',[
 {'initial_temperature_kev':.1},{'initial_temperature_kev':100.},
 {'density_ions_m3':-1},{'tau_reference_s':0},{'alpha_deposition':1.1},
 {'alpha_deposition':0,'power_scaling_exponent':.6},
 {'initial_helium_fraction':1.},{'initial_helium_fraction':.2},
 {'duration_s':float('nan')},{'initial_temperature_kev':True}])
def test_cases_reject_invalid_assumptions(kwargs):
    with pytest.raises(ValueError):OperatingCase(**kwargs)


def test_root_recovery_without_depletion():
    root=next(r['temperature_kev'] for r in temperature_balance_roots()
              if r['classification']=='locally_stable_in_0D_model')
    assert 94 < root < 96
    trajectories=[]
    for shift in (-.02,.02):
        r=integrate_operating_point(OperatingCase(initial_temperature_kev=root*(1+shift),duration_s=20),samples=101)
        assert r['stop_reason']=='duration_reached'
        assert abs(r['final_temperature_kev']-root)<abs(root*shift)/50
        assert not r['actual_coil_achieves_confinement']
        trajectories.append(r)
    assert trajectories[0]['final_temperature_kev'] < root < trajectories[1]['final_temperature_kev']


def test_depletion_invalidates_constant_fuel_hold():
    root=temperature_balance_roots()[-1]['temperature_kev']
    fixed=integrate_operating_point(OperatingCase(initial_temperature_kev=root,duration_s=20))
    sealed=integrate_operating_point(OperatingCase(initial_temperature_kev=root,duration_s=20,fuel_depletion=True),samples=1001)
    assert fixed['final_temperature_kev']==pytest.approx(root,rel=1e-8)
    assert sealed['final_temperature_kev'] < root-30
    assert sealed['fraction_of_original_D_consumed']>.3
    assert abs(sealed['energy_balance_residual_j_m3']) < .0002*abs(sealed['numerical_energy_integral_j_m3'])
    assert sealed['max_charge_density_error_m3']<1e-12*1e20
    assert sealed['max_nucleon_density_error_m3']<1e-12*1e20
    assert not sealed['nuclear_fusion_measured']


def test_depletion_simulation_converges_with_sample_count():
    case=OperatingCase(initial_temperature_kev=23.4095189654,duration_s=20,fuel_depletion=True,power_scaling_exponent=.6)
    a=integrate_operating_point(case,samples=101)
    b=integrate_operating_point(case,samples=401)
    assert a['final_temperature_kev']==pytest.approx(b['final_temperature_kev'],abs=1e-6)
    assert abs(b['energy_balance_residual_j_m3'])<abs(a['energy_balance_residual_j_m3'])


def test_ash_impurity_and_alpha_sensitivity():
    base=OperatingCase(initial_temperature_kev=23.4095189654,duration_s=5,fuel_depletion=True,power_scaling_exponent=.6)
    pure=integrate_operating_point(base)
    ash=integrate_operating_point(replace(base,initial_helium_fraction=.1))
    no_alpha=integrate_operating_point(replace(base,alpha_deposition=.2))
    assert ash['final_temperature_kev'] < pure['final_temperature_kev']
    assert no_alpha['final_temperature_kev'] < pure['final_temperature_kev']


def test_field_pressure_screen_from_actual_coil_model():
    m=magnetic_pressure_hardware_screen(23.4095189654)
    coils=next(c for name,c in candidates() if name=='nine-coil-staggered')
    brute=sum(filament_field(c,np.array([[0.,0.,0.]]),current_a=600,segments=512)[0,2] for c in coils)
    assert m['axis_field_at_all_current_bounds_t']==pytest.approx(brute,rel=1e-10)
    assert m['field_ratio_required_to_axis']>300
    assert m['required_magnitude_t']==pytest.approx(math.sqrt(2*MU0*2*1e20*23.4095189654*KEV_J/.5))
    assert not m['external_coil_for_thermally_stable_DT_operating_point_qualified']


def test_lower_beta_needs_more_field():
    high=magnetic_pressure_hardware_screen(23.4,beta=.5)
    low=magnetic_pressure_hardware_screen(23.4,beta=.125)
    assert low['required_magnitude_t']/high['required_magnitude_t']==pytest.approx(2)
    assert low['unqualified_copper_extrapolation_w']/high['unqualified_copper_extrapolation_w']==pytest.approx(4)


def test_iss04_scaling_and_refusal_of_incomplete_inputs():
    params=dict(minor_radius_m=.5,major_radius_m=5.5,heating_mw=7.,
       density_1e19_m3=7.,field_t=2.5,rotational_transform_2thirds=.9)
    tau=iss04_empirical_s(**params)
    assert .1<tau<.2
    assert iss04_empirical_s(**(params|{'heating_mw':14.}))/tau==pytest.approx(2**(-.61))
    for key in params:
        with pytest.raises(ValueError):iss04_empirical_s(**(params|{key:float('nan')}))


def test_cannot_infer_a_Solovev_toroidal_field_from_coaxial_coils():
    """Axisymmetric z-normal rings cannot generate the needed toroidal B component."""
    cs=next(c for name,c in candidates() if name=='nine-coil-staggered')
    # At cylindrical phi=0 the toroidal component is Cartesian y.
    b=sum(filament_field(c,np.array([[1.2,0.,0.]]),current_a=600,segments=256)[0] for c in cs)
    assert abs(b[1])<1e-12 # target Solovev Bphi at R=R0 is 1 Tesla


def test_campaign_records_physical_gates_failed():
    report=root_robustness_campaign()
    assert len(report['upper_root_challenges'])==2
    assert len(report['parameter_sensitivity_grid'])==20
    assert report['all_five_physical_fusion_gates_open']
    for entry in report['upper_root_challenges']:
        assert not entry['root_proven_as_achievable_physical_plasma']
        assert entry['trajectories']['closed_fuel_20s']['final_temperature_kev']<entry['model_root_keV']
        assert entry['magnetic_screen']['field_ratio_required_to_axis']>300


def test_reactivity_boundaries_strict_and_documented():
    assert bosch_hale_dt_m3_s(.2)>0
    assert bosch_hale_dt_m3_s(100)>0
    with pytest.raises(ValueError):bosch_hale_dt_m3_s(100.001)
    with pytest.raises(ValueError):bosch_hale_dt_m3_s(.19999)

@pytest.mark.parametrize('temperature,power_exponent',[(94.5548377344,0.),(23.4095189654,.6)])
def test_closed_box_against_independent_rk4_integrator(temperature,power_exponent):
    """Cross-integrate the same model with a separate fixed-step RK4 method."""
    from kirincore.units import KEV_J
    c=OperatingCase(initial_temperature_kev=temperature,duration_s=20.,
                    fuel_depletion=True,power_scaling_exponent=power_exponent)
    def f(y):
        t,h=map(float,y)
        terms=_terms(t,h,c)
        rate=terms['rate_m3_s']
        return np.array([(terms['net_w_m3']+1.5*t*KEV_J*rate)/terms['thermal_heat_capacity_j_m3_per_kev'],rate])
    y=np.array([temperature,0.]);dt=.005
    for _ in range(round(20/dt)):
        k1=f(y);k2=f(y+dt*k1/2);k3=f(y+dt*k2/2);k4=f(y+dt*k3)
        y=y+(dt/6)*(k1+2*k2+2*k3+k4)
    ref=integrate_operating_point(c,samples=401)
    assert ref['final_temperature_kev']==pytest.approx(y[0],abs=.002)
    assert ref['end_helium_density_m3']==pytest.approx(y[1],rel=2e-5)
    assert ref['stop_reason']=='duration_reached'


def test_50kev_bosch_hale_positive_power_claim_and_nrl_nonuniform_error():
    from kirincore.model_credibility import burn_terms_bosch_hale
    from kirincore.fusion import dt_reactivity_m3_s
    hot=burn_terms_bosch_hale(50.,tau_reference_s=5,alpha_deposition=.8)
    assert 4.4e5 < hot['net_heating_w_m3'] < 4.7e5
    assert 100*(dt_reactivity_m3_s(3.)/bosch_hale_dt_m3_s(3.)-1)<-20
    assert 100*(dt_reactivity_m3_s(50.)/bosch_hale_dt_m3_s(50.)-1)>0
