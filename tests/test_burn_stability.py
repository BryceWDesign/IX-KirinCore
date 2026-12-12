"""Independent consistency, feedback and negative-control tests."""
from dataclasses import replace
import math
import pytest
from kirincore.burn_dynamics import BurnCase, power_terms, evolve_burn
from kirincore.burn_stability import (
    thermal_balance, confinement_threshold_s,stationary_points,assumption_robustness, interpolation_sensitivity, same_instantaneous_heating_alternative)


def test_equilibrium_root_is_an_actual_net_power_zero():
    c=BurnCase(energy_confinement_s=5,alpha_deposition_fraction=.8)
    roots=stationary_points(c)["equilibria"]
    assert len(roots)==1
    r=roots[0]
    assert abs(thermal_balance(c,r["temperature_kev"]))<1e-7
    assert r["local_thermal_classification"]=="locally_unstable"
    assert r["derivative_w_m3_per_kev"]>0
    assert not r["physical_burn_stability_demonstrated"]


def test_unstable_root_perturbation_separates_real_time_trajectories():
    c=BurnCase(energy_confinement_s=5,alpha_deposition_fraction=.8,duration_s=.2)
    root=stationary_points(c)["equilibria"][0]["temperature_kev"]
    low=evolve_burn(replace(c,initial_temperature_keV=root-.1))
    high=evolve_burn(replace(c,initial_temperature_keV=root+.1))
    assert low["end_temperature_keV"]<root-.1
    assert high["end_temperature_keV"]>root+.1


def test_no_alpha_deposition_has_no_equilibrium_or_positive_alpha_margin():
    c=BurnCase(alpha_deposition_fraction=0,energy_confinement_s=100.)
    assert stationary_points(c)["equilibria"]==[]
    assert all(thermal_balance(c,t)<0 for t in [1,2,5,10,20,50])
    assert confinement_threshold_s(c,10.) is None


def test_assumption_grid_does_not_generalize_one_favorable_case():
    z=assumption_robustness(BurnCase())
    assert z["total_cases"]==20
    assert 0<z["positive_cases"]<20
    assert not z["robust_positive_across_stated_assumptions"]
    assert not z["fusion_ignition_demonstrated"]


def test_threshold_brackets_net_power_balance():
    c=BurnCase(energy_confinement_s=5,alpha_deposition_fraction=.8)
    tau=confinement_threshold_s(c,10.)
    assert tau>0
    below=replace(c,energy_confinement_s=.99*tau)
    above=replace(c,energy_confinement_s=1.01*tau)
    assert thermal_balance(below,10)<0
    assert thermal_balance(above,10)>0
    assert abs(thermal_balance(replace(c,energy_confinement_s=tau),10))<1e-8


def test_both_scan_resolutions_agree_on_root_and_sign():
    c=BurnCase(energy_confinement_s=5,alpha_deposition_fraction=.8)
    a=stationary_points(c,points_per_interval=8)["equilibria"]
    b=stationary_points(c,points_per_interval=256)["equilibria"]
    assert len(a)==len(b)==1
    assert a[0]["temperature_kev"]==pytest.approx(b[0]["temperature_kev"],abs=1e-8)
    assert a[0]["local_thermal_classification"]==b[0]["local_thermal_classification"]


def test_fuel_composition_zero_fusion_no_false_stationary_burn():
    c=BurnCase(deuterium_fraction=1.,energy_confinement_s=20,alpha_deposition_fraction=1.)
    assert stationary_points(c)["equilibria"]==[]
    assert confinement_threshold_s(c,10) is None


def test_reject_invalid_grid_and_outside_published_temperature():
    with pytest.raises(ValueError):stationary_points(BurnCase(),points_per_interval=4)
    with pytest.raises(ValueError):assumption_robustness(BurnCase(),tau_values=[])
    with pytest.raises(ValueError):confinement_threshold_s(BurnCase(),50.1)


def test_net_source_agrees_with_original_budget_ledger():
    for temp in (2.,5.,9.,20.,45.):
        c=BurnCase(initial_temperature_keV=temp,energy_confinement_s=5)
        ledger=power_terms(c,temp,external_on=False)
        assert thermal_balance(c,temp)==ledger['net_heating_w_m3']


def test_alternative_interpolation_keeps_local_positive_feedback():
    c=BurnCase(energy_confinement_s=5.,alpha_deposition_fraction=.8)
    loglin=stationary_points(c)['equilibria']
    pchip=interpolation_sensitivity(c)['roots']
    assert len(pchip)==len(loglin)==1
    assert 8. < pchip[0]['temperature_kev'] < 11.
    assert abs(pchip[0]['temperature_kev']-loglin[0]['temperature_kev']) < .5
    assert pchip[0]['slope_w_m3_per_kev']>0


def test_two_distinct_assumptions_fit_identical_snapshot():
    c=BurnCase(energy_confinement_s=5.,alpha_deposition_fraction=.8)
    r=same_instantaneous_heating_alternative(c,10.)
    assert r['matched_alternative_exists']
    assert r['alternative_assumed_tau_e_s']==10.
    assert 0<r['alternative_assumed_alpha_deposition']<.8
    assert abs(r['single_sample_heating_difference_w_m3'])<1e-8
    assert not r['physical_fusion_demonstrated']

def test_identifiability_does_not_forge_unphysical_retention():
    c=BurnCase(energy_confinement_s=5.,alpha_deposition_fraction=.8)
    r=same_instantaneous_heating_alternative(c,1.)
    assert not r['matched_alternative_exists']
