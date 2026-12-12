"""Independent reaction inventory, Z_eff, and limiting-case checks."""
from dataclasses import replace
import pytest
from kirincore.fuel_depletion import depleted_power_terms,evolve_closed_box
from kirincore.burn_dynamics import BurnCase,evolve_burn,power_terms


def test_undepleted_power_matches_original_zero_d_model():
    c=BurnCase()
    p=depleted_power_terms(c,10,0)
    q=power_terms(c,10,external_on=False)
    assert p['net_heating_w_m3']==pytest.approx(q['net_heating_w_m3'],rel=1e-13)
    assert p['reaction_rate_m3_s']*3.5*1e6*1.602176634e-19*c.alpha_deposition_fraction==pytest.approx(q['deposited_alpha_w_m3'],rel=1e-13)
    assert p['effective_charge_zeff']==1.


def test_full_burnup_has_no_further_fusion_source():
    c=BurnCase()
    z=depleted_power_terms(c,10,c.density_ions_m3*.5)
    assert z['reaction_rate_m3_s']==0
    assert z['alpha_deposited_w_m3']==0
    assert z['effective_charge_zeff']==2.
    assert z['charge_balance_proxy_m3']==pytest.approx(c.density_ions_m3)
    assert z['nucleon_inventory_including_neutrons_m3']==pytest.approx(z['initial_nucleon_inventory_proxy_m3'])


def test_monotonic_ash_and_fuel_conservation():
    c=BurnCase(duration_s=.5)
    r=evolve_closed_box(c)
    d=r['end_terms']
    assert 0<r['end_ash_density_m3']<c.density_ions_m3*.5
    assert d['charge_balance_proxy_m3']==pytest.approx(c.density_ions_m3)
    assert d['nucleon_inventory_including_neutrons_m3']==pytest.approx(d['initial_nucleon_inventory_proxy_m3'])
    assert d['electron_density_m3']==pytest.approx(c.density_ions_m3)
    assert d['effective_charge_zeff']>1.
    assert not r['physical_fusion_ignition_demonstrated']


def test_cold_box_heating_fails_without_alpha_deposition():
    c=BurnCase(duration_s=1,alpha_deposition_fraction=0)
    r=evolve_closed_box(c)
    assert r['end_temperature_keV']<c.initial_temperature_keV


def test_zero_tritium_means_zero_burnup():
    c=BurnCase(deuterium_fraction=1.,duration_s=1)
    r=evolve_closed_box(c)
    assert r['end_ash_density_m3']==0
    assert r['end_terms']['alpha_deposited_w_m3']==0


def test_output_is_sensitive_to_fuel_burnup():
    c=BurnCase(energy_confinement_s=10.,alpha_deposition_fraction=.8,duration_s=5)
    depleted=evolve_closed_box(c)
    unchanged=evolve_burn(c)
    assert depleted['end_ash_density_m3']>0
    # These models use different closures: they should not be called identical.
    assert abs(depleted['end_temperature_keV']-unchanged['end_temperature_keV'])>.01


def test_reject_nonphysical_ash_and_temperature():
    c=BurnCase()
    for h in (-1,1e20,float('nan')):
        with pytest.raises(ValueError):depleted_power_terms(c,10,h)
    with pytest.raises(ValueError):depleted_power_terms(c,51,0)


def test_external_heater_cannot_be_silently_ignored():
    with pytest.raises(ValueError,match='no auxiliary heating'):
        evolve_closed_box(BurnCase(auxiliary_heating_w_m3=100.,heating_switch_off_s=1.))


def test_trajectory_records_requested_samples_and_ash_monotonicity():
    r=evolve_closed_box(BurnCase(duration_s=.5),samples=32)
    t=r['trajectory']['time_s'];h=r['trajectory']['helium_ash_density_m3']
    assert len(t)==len(h)==32
    assert t[0]==0 and t[-1]==pytest.approx(.5)
    assert all(b>=a for a,b in zip(h[:-1],h[1:]))
    assert h[-1]==pytest.approx(r['end_ash_density_m3'])


def test_independent_integrated_source_matches_thermal_energy_change():
    c=BurnCase(duration_s=2,energy_confinement_s=5)
    r=evolve_closed_box(c,samples=1001)
    delta=r['thermal_energy_change_j_m3']
    assert abs(delta)>100
    assert abs(r['numerical_energy_balance_residual_j_m3'])/abs(delta) < 1e-5
