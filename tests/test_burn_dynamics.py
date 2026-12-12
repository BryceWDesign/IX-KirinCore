"""Independent hard negative controls and analytic conservation limits."""
import math
import pytest
from kirincore.burn_dynamics import BurnCase, evolve_burn, power_terms
from kirincore.units import KEV_J


def test_input_ranges_rejected():
    for kwargs in [dict(initial_temperature_keV=.5),dict(initial_temperature_keV=60),
                   dict(energy_confinement_s=0),dict(deuterium_fraction=1.1),
                   dict(alpha_deposition_fraction=-1),dict(transport_loss_multiplier=-1),
                   dict(duration_s=float('nan'))]:
        with pytest.raises(ValueError):BurnCase(**kwargs)


def test_zero_fuel_reaction_has_zero_alpha_and_neutron():
    p=power_terms(BurnCase(deuterium_fraction=0),10,external_on=False)
    assert p['alpha_source_w_m3']==0 and p['neutron_source_w_m3']==0


def test_DT_branching_3_5_to_14_1():
    p=power_terms(BurnCase(),10,external_on=False)
    assert p['neutron_source_w_m3']/p['alpha_source_w_m3']==pytest.approx(14.1/3.5)


def test_analytic_exponential_cooling_in_reactivity_range():
    case=BurnCase(initial_temperature_keV=10,alpha_deposition_fraction=0,
                  energy_confinement_s=5,transport_loss_multiplier=1,
                  density_ions_m3=1e16,duration_s=2)
    z=evolve_burn(case)
    # With tiny density, bremsstrahlung is negligible and thermal energy is U~T.
    assert z['end_temperature_keV']==pytest.approx(10*math.exp(-2/5),rel=0.0001)


def test_no_retained_alpha_cannot_self_heat_without_aux():
    case=BurnCase(alpha_deposition_fraction=0,auxiliary_heating_w_m3=0,duration_s=4)
    z=evolve_burn(case)
    assert z['end_temperature_keV']<case.initial_temperature_keV
    assert not z['physical_fusion_ignition_demonstrated']


def test_more_transport_loss_cools_faster():
    lo=evolve_burn(BurnCase(duration_s=1,transport_loss_multiplier=1))
    hi=evolve_burn(BurnCase(duration_s=1,transport_loss_multiplier=4))
    assert hi['end_temperature_keV']<lo['end_temperature_keV']


def test_external_heating_switch_off_reduces_temperature():
    base=BurnCase(alpha_deposition_fraction=0,duration_s=2,auxiliary_heating_w_m3=2e5)
    continuous=evolve_burn(BurnCase(**(vars(base)|{'heating_switch_off_s':2})))
    off=evolve_burn(BurnCase(**(vars(base)|{'heating_switch_off_s':.5})))
    assert off['end_temperature_keV']<continuous['end_temperature_keV']


def test_reactivity_authority_halts_instead_of_extrapolating():
    case=BurnCase(initial_temperature_keV=49.0,energy_confinement_s=1e8,
                  auxiliary_heating_w_m3=1e8,heating_switch_off_s=10,duration_s=10)
    out=evolve_burn(case)
    assert out['stop_reason']=='left_reactivity_range_high'
    assert out['end_temperature_keV']==pytest.approx(50,abs=1e-6)


def test_no_trick_from_zero_external_heat():
    z=evolve_burn(BurnCase(auxiliary_heating_w_m3=0,duration_s=1))
    assert z['end_power_terms_w_m3']['external_w_m3']==0
    assert not z['physical_fusion_ignition_demonstrated']


def test_continuous_heater_end_terms_correct():
    c=BurnCase(alpha_deposition_fraction=0,duration_s=1,auxiliary_heating_w_m3=10000,heating_switch_off_s=2)
    z=evolve_burn(c)
    assert z['end_power_terms_w_m3']['external_w_m3']==10000
