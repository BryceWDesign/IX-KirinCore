import numpy as np
import pytest
from kirincore.orbits import (boris_magnetic_step,trace_particle,nine_coil_axis_ion_screen,
                              DEUTERON_MASS_KG,ELEMENTARY_CHARGE_C)
from kirincore.fieldlines import CylindricalDomain
from kirincore.geometry import candidates


def constant(b):
    return lambda x:np.array(b,dtype=float)


def test_nonrel_boris_energy_and_analytic_orbit():
    x=np.zeros(3);v=np.array([1.,0.,0.]);dt=.0005
    for _ in range(4000):
        x,v,a=boris_magnetic_step(x,v,1.,1.,dt,constant([0.,0.,2.]))
    t=2.;omega=2.
    expected=np.array([np.sin(omega*t)/omega,(np.cos(omega*t)-1)/omega,0.])
    assert np.linalg.norm(x-expected)<.002
    assert np.linalg.norm(v)==pytest.approx(1.,abs=1e-11)
    assert a==pytest.approx(.001)


def test_uniform_axial_field_does_not_block_parallel_escape():
    out=trace_particle(constant([0,0,1]),[0,0,0],[0,0,1.],mass_kg=1.,charge_c=1.,
        domain=CylindricalDomain(5.,.1),dt_s=.01,steps=50)
    assert out['boundary_crossed']=='positive_end'
    assert not out['energy_confinement_time_predicted']
    assert out['max_relative_energy_error']==pytest.approx(0)


def test_zero_field_is_ballistic():
    out=trace_particle(constant([0,0,0]),[0,0,0],[1,0,0],mass_kg=1.,charge_c=-1.,
        domain=CylindricalDomain(.2,1.),dt_s=.05,steps=10)
    assert out['boundary_crossed']=='radial_wall'
    assert out['max_gyro_step_angle_rad']==0.


def test_zero_speed_out_of_scope():
    with pytest.raises(ValueError):trace_particle(constant([0,0,1]),[0,0,0],[0,0,0],
        mass_kg=1,charge_c=1,domain=CylindricalDomain(1,1),dt_s=.1,steps=10)


def test_reference_nine_coil_axial_single_particle_escapes():
    cs=next(coils for name,coils in candidates() if name=='nine-coil-staggered')
    out=nine_coil_axis_ion_screen(cs,[600.]*9)
    assert out['boundary_crossed']=='positive_end'
    assert out['max_relative_energy_error']<1e-10
    assert not out['self_consistent_plasma_fields']
    assert not out['fusion_plasma_confinement_demonstrated']
    assert not out['gyro_resolution_warning']


@pytest.mark.parametrize('bad',[
    {'mass_kg':0}, {'charge_c':0}, {'dt_s':-1},
])
def test_invalid_boris_parameters(bad):
    kwargs={'mass_kg':1,'charge_c':1,'dt_s':.01}
    kwargs.update(bad)
    with pytest.raises(ValueError):trace_particle(constant([0,0,1]),[0,0,0],[1,0,0],
                        domain=CylindricalDomain(1,1),steps=5,**kwargs)


def test_nonrelativistic_validity_enforced():
    with pytest.raises(ValueError):trace_particle(constant([0,0,1]),[0,0,0],[1e8,0,0],
        mass_kg=1,charge_c=1,domain=CylindricalDomain(1,1),dt_s=.001,steps=2)


def test_no_exit_never_implies_confinement():
    out=trace_particle(constant([0,0,1]),[0,0,0],[.1,0,0],mass_kg=1,charge_c=1,
        domain=CylindricalDomain(1,1),dt_s=.001,steps=10)
    assert not out['escaped_finite_domain']
    assert not out['fusion_plasma_confinement_demonstrated']
