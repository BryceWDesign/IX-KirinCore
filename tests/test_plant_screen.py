import pytest
from dataclasses import replace
from kirincore.burn_dynamics import BurnCase
from kirincore.plant_screen import FacilityAssumptions,facility_screen


def plant():
    return FacilityAssumptions(plasma_volume_m3=1.,neutron_capture_fraction=.4,
        alpha_heat_capture_fraction=.3,thermal_to_electric_fraction=.3,
        auxiliary_heating_electric_w=4e6,magnet_electric_w=2e6,cryogenic_electric_w=1e6,
        vacuum_electric_w=1e6,heat_removal_electric_w=1e6,diagnostics_electric_w=1e6)


def test_named_load_accounting_and_partition():
    out=facility_screen(BurnCase(),plant())
    assert abs(out['model_fusion_output_w']-(out['modeled_neutron_source_w']+out['modeled_alpha_source_w']))<1e-6
    assert out['total_declared_electrical_load_w']==1e7
    assert abs(out['conditional_net_electric_w']-(out['conditional_electric_generation_w']-1e7))<1e-9
    assert not out['actual_net_electricity_demonstrated']
    assert not out['fusion_reactor_physically_demonstrated']
    assert not out['fuel_cycle_power_accounted']


def test_doubling_aux_load_decreases_conditional_margin_exactly():
    a=facility_screen(BurnCase(),plant())
    b=facility_screen(BurnCase(),replace(plant(),magnet_electric_w=4e6))
    assert b['conditional_net_electric_w']-a['conditional_net_electric_w']==pytest.approx(-2e6)


def test_no_capture_has_no_credit():
    p=replace(plant(),neutron_capture_fraction=0.,alpha_heat_capture_fraction=0.)
    r=facility_screen(BurnCase(),p)
    assert r['conditional_electric_generation_w']==0
    assert r['conditional_net_electric_w']==-1e7


@pytest.mark.parametrize('field,bad',[
    ('plasma_volume_m3',0.),('plasma_volume_m3',-1.),('magnet_electric_w',-2.),
    ('cryogenic_electric_w',float('nan')),('neutron_capture_fraction',1.001),
    ('thermal_to_electric_fraction',-0.1),('alpha_heat_capture_fraction',float('inf'))])
def test_invalid_facility_assumptions(field,bad):
    with pytest.raises(ValueError):replace(plant(),**{field:bad})
