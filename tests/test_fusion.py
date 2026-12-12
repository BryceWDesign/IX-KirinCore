import numpy as np
import pytest
from kirincore.fusion import PlasmaAssumptions,dt_reactivity_m3_s,uniform_dt_budget,transport_assumption_screen,electrical_gain_screen

@pytest.mark.parametrize('t,expected',[(1,5.5e-27),(2,2.6e-25),(5,1.3e-23),(10,1.1e-22),(20,4.2e-22),(50,8.7e-22)])
def test_published_nrl_table_points(t,expected):
    assert dt_reactivity_m3_s(t)==pytest.approx(expected,rel=1e-11)

def test_reactivity_monotonic_within_bracket():
    temperatures=np.geomspace(1,50,101)
    assert np.all(np.diff([dt_reactivity_m3_s(x) for x in temperatures])>0)

def test_DT_energy_partition():
    r=uniform_dt_budget(PlasmaAssumptions(),tau_e_s=1e-4)
    assert r['fusion_power_w']==pytest.approx(r['alpha_power_w']+r['neutron_power_w'])
    assert not r['physical_fusion_demonstrated']
    assert r['alpha_balance_margin_w']<0

def test_density_scalings():
    r1=uniform_dt_budget(PlasmaAssumptions(density_ions_m3=1e19))
    r2=uniform_dt_budget(PlasmaAssumptions(density_ions_m3=2e19))
    assert r2['fusion_power_w']==pytest.approx(4*r1['fusion_power_w'])
    assert r2['stored_thermal_energy_j']==pytest.approx(2*r1['stored_thermal_energy_j'])

def test_deuterium_fraction_zero_reacts_zero():
    r=uniform_dt_budget(PlasmaAssumptions(d_fraction=0))
    assert r['fusion_power_w']==0
    assert r['minimum_energy_confinement_s_MODEL_ONLY'] is None

def test_no_alpha_deposition_no_ignition_screen():
    r=uniform_dt_budget(PlasmaAssumptions(alpha_deposition=0))
    assert r['minimum_energy_confinement_s_MODEL_ONLY'] is None

def test_weak_field_pressure_flag():
    a=uniform_dt_budget(PlasmaAssumptions(),field_t=.03)
    assert a['beta_if_field']>1
    assert a['magnetic_pressure_screen_t']>.3

def test_radial_transport_sensitivity():
    p=PlasmaAssumptions()
    a=transport_assumption_screen(p,diffusivity_m2_s=1.)
    b=transport_assumption_screen(p,diffusivity_m2_s=10.)
    assert b['assumed_tau_e_s']<a['assumed_tau_e_s']
    assert not a['transport_parameters_measured']

def test_open_end_sensitivity():
    p=PlasmaAssumptions()
    a=transport_assumption_screen(p,open_area_fraction=.05)
    b=transport_assumption_screen(p,open_area_fraction=.005)
    assert b['assumed_tau_e_s']>a['assumed_tau_e_s']

def test_zero_losses_cannot_be_inferred():
    with pytest.raises(ValueError):transport_assumption_screen(PlasmaAssumptions(),open_area_fraction=0,diffusivity_m2_s=0)

def test_conditional_plant_ledger():
    a=electrical_gain_screen(neutron_power_w=1000,thermal_conversion_fraction=.35,electrical_load_w=450)
    assert a['conditional_net_w']==pytest.approx(-100)
    assert not a['net_electricity_proven']

@pytest.mark.parametrize('bad',[-2.,0.,51.,float('nan')])
def test_out_of_range_reactivity_rejected(bad):
    with pytest.raises(ValueError):dt_reactivity_m3_s(bad)
