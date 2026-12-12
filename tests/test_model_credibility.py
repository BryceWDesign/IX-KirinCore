"""Independent physical identities and negative controls, NOT fusion tests."""
from math import isfinite, pi
import numpy as np
import pytest
from kirincore.model_credibility import (
    bosch_hale_dt_m3_s, burn_terms_bosch_hale, temperature_balance_roots,
    SolovevReference, manufactured_field_not_equilibrium, credibility_campaign,
)

@pytest.mark.parametrize('temp,expected',[ (1,6.85688424959328e-27),
    (2,2.977426340919893e-25),(5,1.3657833184867878e-23),
    (10,1.1361654705836232e-22),(20,4.330201895538215e-22),
    (50,8.64908494548689e-22),(100,8.447662458665835e-22)])
def test_reference_bosch_hale_table_vii(temp,expected):
    assert bosch_hale_dt_m3_s(temp)==pytest.approx(expected,rel=2e-11)

@pytest.mark.parametrize('temp',[float('nan'),float('inf'),-1.,0.,0.19,101.,True])
def test_no_fit_extrapolation(temp):
    with pytest.raises(ValueError):bosch_hale_dt_m3_s(temp)

def test_fit_nonnegative_and_continuous():
    vals=[bosch_hale_dt_m3_s(t) for t in np.geomspace(.2,100,501)]
    assert all(v>0 and isfinite(v) for v in vals)
    assert max(abs(np.diff(np.log(vals))))<1.1

def test_two_equilibria_fixed_tau_one_stable_one_unstable():
    roots=temperature_balance_roots()
    assert len(roots)==2
    assert roots[0]['temperature_kev']==pytest.approx(9.2998763648,rel=1e-7)
    assert roots[1]['temperature_kev']==pytest.approx(94.554837734,rel=1e-7)
    assert roots[0]['classification']=='locally_unstable_in_0D_model'
    assert roots[1]['classification']=='locally_stable_in_0D_model'
    assert all(not r['plasma_confined'] for r in roots)

def test_toy_power_sensitivity_upper_root():
    roots=temperature_balance_roots(power_scaling_exponent=.6)
    assert len(roots)==2
    assert roots[1]['temperature_kev']==pytest.approx(23.4095189654,rel=1e-7)
    assert roots[1]['classification']=='locally_stable_in_0D_model'
    assert roots[0]['temperature_kev']>7

def test_power_scaling_reference_tau_and_boundary_checks():
    assert burn_terms_bosch_hale(10.,power_scaling_exponent=.6)['assumed_tau_e_s']==pytest.approx(5)
    assert burn_terms_bosch_hale(30.,power_scaling_exponent=.6)['assumed_tau_e_s']<5
    assert burn_terms_bosch_hale(10.,power_scaling_exponent=0)['assumed_tau_e_s']==5
    for kwargs in (dict(power_scaling_exponent=2),dict(tau_reference_s=-1),dict(alpha_deposition=1.1),dict(alpha_deposition=0,power_scaling_exponent=.6)):
        with pytest.raises(ValueError):burn_terms_bosch_hale(10.,**kwargs)

def test_force_balanced_reference_exact_grad_shafranov():
    s=SolovevReference()
    for r,z in ((1.01,.10),(1.12,-.05),(1.31,.08)):
        assert abs(s.grad_shafranov_residual(r,z))<1e-14
        assert np.linalg.norm(s.lorentz_force_cylindrical(r,z)-s.pressure_force_cylindrical(r,z))<1e-9

def test_solovev_gradients_independently_finite_differenced():
    s=SolovevReference()
    r,z=1.22,.08
    h=1e-5
    grad=np.array([(s.psi(r+h,z)-s.psi(r-h,z))/(2*h),(s.psi(r,z+h)-s.psi(r,z-h))/(2*h)])
    assert np.allclose(grad,s.grad_psi(r,z),rtol=1e-8,atol=1e-10)
    # Finite difference the B-field's curl against Ampere's law, rather than
    # trusting the same analytic expression used in the reference test.
    def br(x,y):return s.field_cylindrical(x,y)[0]
    def bz(x,y):return s.field_cylindrical(x,y)[2]
    jphi=((br(r,z+h)-br(r,z-h))-(bz(r+h,z)-bz(r-h,z)))/(2*h)/1.25663706212e-6
    force=np.array([jphi*bz(r,z),-jphi*br(r,z)])
    assert np.allclose(force,s.pressure_force_cylindrical(r,z),rtol=1e-8,atol=1e-9)

def test_surface_topology_not_coils_or_stability():
    s=SolovevReference()
    c=s.closed_surface_bounds()
    assert c['inner_radius_m']>0
    assert c['inner_radius_m']<s.major_radius_m<c['outer_radius_m']
    assert c['closed_polodial_contour_mathematically']
    assert not c['coil_source_verified']
    assert not c['plasma_stability_demonstrated']
    with pytest.raises(ValueError):s.closed_surface_bounds(-1)

def test_manufactured_field_gs_cannot_be_rescued_by_single_pprime():
    data=manufactured_field_not_equilibrium()
    values=[s['inferred_pprime_pa_per_wb_if_F_constant'] for s in data['samples']]
    assert data['same_psi_requires_different_pressure_gradients']
    assert max(values)-min(values)>1000
    assert len(set(s['psi_wb_per_radian'] for s in data['samples']))==1

def test_invalid_reference_domain():
    with pytest.raises(ValueError):SolovevReference(major_radius_m=0)
    with pytest.raises(ValueError):SolovevReference().field_cylindrical(0,0)

def test_credibility_campaign_always_fails_physical_claims():
    r=credibility_campaign()
    assert len(r['reactivity_comparison'])==10
    assert not r['physical_fusion_ignition_demonstrated']
    assert not r['stable_physical_confinement_demonstrated']
    assert not r['validated_external_coils_for_Solovev']
