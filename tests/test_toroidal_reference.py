import math
import numpy as np
import pytest
from kirincore.toroidal_reference import ToroidalReference,numerical_cartesian_divergence,numerical_lorentz_force_without_pressure,reference_campaign


def test_field_toroidal_limit():
    x=ToroidalReference(toroidal_axis_t=2.,poloidal_edge_t=0.)
    b=x.field([x.major_radius_m,0,0])
    assert np.allclose(b,[0,2,0],atol=1e-13)
    assert x.exact_rotational_transform(0.1)==0


def test_analytical_flux_surface_conservation():
    x=ToroidalReference()
    out=x.trace(0.13,toroidal_turns=48)
    assert out['max_flux_drift_wb_per_radian']<1e-12
    assert abs(out['rotational_transform_trace']-out['rotational_transform_analytic']) < .002
    assert not out['self_consistent_plasma_equilibrium']
    assert not out['fusion_ignition_demonstrated']


def test_cartesian_divergence_zero_away_from_axis():
    x=ToroidalReference()
    for p in ([1.25,0.06,0.03],[1.08,0.25,-0.07],[-1.1,0.3,0.09]):
        assert abs(numerical_cartesian_divergence(x.field,p)) < 1e-8


def test_exact_transform_independent_quadrature():
    from scipy.integrate import quad
    x=ToroidalReference()
    s=.12
    numerical=2*math.pi/(quad(lambda angle:x.f/(x.k*(x.major_radius_m+s*math.cos(angle))),0,2*math.pi,epsabs=1e-12)[0])
    assert math.isclose(x.exact_rotational_transform(s), numerical,rel_tol=1e-12)


def test_no_poloidal_field_no_rotational_transform():
    out=ToroidalReference(poloidal_edge_t=0).trace(.1)
    assert out['rotational_transform_trace']==0.
    assert not out['stable_finite_length_confinement']


@pytest.mark.parametrize('kwargs',[{'minor_radius_m':2.},{'poloidal_edge_t':-1.},{'toroidal_axis_t':0.},{'minor_radius_m':0.},{'major_radius_m':float('nan')}])
def test_invalid_geometry_rejected(kwargs):
    with pytest.raises(ValueError):ToroidalReference(**kwargs)


def test_invalid_axis_rejected():
    with pytest.raises(ValueError):ToroidalReference().field([0,0,0])


def test_campaign_does_not_claim_physical_results():
    r=reference_campaign()
    assert abs(r['math_divergence_t_per_m']) <1e-8
    assert not r['physical_fusion_gate_passed']
    assert all(i['rotational_transform_analytic']>0 for i in r['surfaces'])


def test_manufactured_field_is_not_automatically_force_balanced():
    p=[1.30,.2,.09]
    case=ToroidalReference()
    value=np.linalg.norm(numerical_lorentz_force_without_pressure(case.field,p))
    assert value > 100.
    # Pure curl-free toroidal B has no current/force in the domain excluding axis.
    assert np.linalg.norm(numerical_lorentz_force_without_pressure(
        ToroidalReference(poloidal_edge_t=0.).field,p))<1e-3


def test_lorentz_force_matches_independent_axisymmetric_curl_formula():
    from kirincore.units import MU0
    case=ToroidalReference()
    p=np.array([1.3,.2,.09]);r=np.hypot(p[0],p[1]);z=p[2]
    jphi=-case.k*(r+case.major_radius_m)/(MU0*r*r)
    br=-case.k*z/r
    bz=case.k*(r-case.major_radius_m)/r
    exact=np.array([jphi*bz*p[0]/r, jphi*bz*p[1]/r, -jphi*br])
    actual=numerical_lorentz_force_without_pressure(case.field,p,5e-6)
    assert np.allclose(actual,exact,rtol=1e-8,atol=1e-6)
