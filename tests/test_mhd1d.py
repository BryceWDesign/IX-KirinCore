import numpy as np
import pytest
from kirincore.units import MU0
from kirincore.mhd1d import MHDCase,conservative_state,primitive_state,evolve_periodic,rightward_acoustic_wave


def test_uniform_state_remains_uniform():
    c=MHDCase(cells=64)
    initial=conservative_state(np.ones(64),.3,2.,.5*np.sqrt(MU0))
    result=evolve_periodic(c,initial,.2)
    assert np.max(np.abs(result['state']-initial))<2e-12
    assert result['conserved_relative_error']<1e-12
    assert not result['finite_length_confinement_demonstrated']


def test_periodic_conserved_quantities_in_pulse():
    c=MHDCase(cells=80)
    x=(np.arange(c.cells)+.5)/c.cells
    rho=1.+.04*np.cos(2*np.pi*x)
    b=np.sqrt(MU0)*(.3+.08*np.exp(-((x-.5)/.12)**2))
    initial=conservative_state(rho,0.,1.,b)
    result=evolve_periodic(c,initial,.17)
    assert result['conserved_relative_error']<1e-12
    _,v,p,_=primitive_state(result['state'])
    assert np.max(abs(v))>1e-5
    assert np.all(p>0)


def test_sound_wave_resolution_convergence():
    errors=[]
    for n in (64,128,256):
        c=MHDCase(cells=n)
        x,start=rightward_acoustic_wave(c,amplitude=1e-4)
        end=evolve_periodic(c,start,.07)['state']
        speed=np.sqrt(c.gamma)
        desired=1.+1e-4*np.cos(2*np.pi*(x-speed*.07))
        errors.append(np.linalg.norm(end[:,0]-desired)/np.sqrt(n))
    assert errors[1]<errors[0]*.7
    assert errors[2]<errors[1]*.7


def test_mhd_primitive_recovery():
    u=conservative_state([1,2],[.5,.2],[2,3],[.1*np.sqrt(MU0),-.3*np.sqrt(MU0)])
    d,v,p,b=primitive_state(u)
    assert np.allclose(d,[1,2]);assert np.allclose(v,[.5,.2]);assert np.allclose(p,[2,3]);assert np.allclose(b,[.1*np.sqrt(MU0),-.3*np.sqrt(MU0)])


def test_invalid_pressure_fails():
    with pytest.raises(ValueError):conservative_state(1.,0.,-1.,0.)
    u=conservative_state([1.],[0.],[1.],[0.]);u[0,2]=-1.
    with pytest.raises(ValueError):primitive_state(u)

@pytest.mark.parametrize('bad',[0,15,9000])
def test_cell_limits(bad):
    with pytest.raises(ValueError):MHDCase(cells=bad)


def test_no_time_no_change():
    c=MHDCase(cells=64)
    u=conservative_state(np.ones(c.cells),0.,1.,np.sqrt(MU0)*.1)
    r=evolve_periodic(c,u,0.)
    assert np.array_equal(r['state'],u)
