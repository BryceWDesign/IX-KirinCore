import numpy as np
import pytest
from kirincore.circuits import coupled_rl,copper_coil_screen


def setup():
    return [[.002,.0004],[.0004,.0015]],[[.04,0.],[0.,.08]]

def test_energy_identity():
    l,r=setup()
    d=coupled_rl(l,r,[1,0],steps=600)
    assert abs(d['energy_closure_error_j'])<1e-10
    assert d['stored_magnetic_energy_j']>0
    assert d['joule_heat_j']>0
    assert abs(d['final_current_a'][1])>.001

def test_passive_zero_source():
    l,r=setup()
    d=coupled_rl(l,r,[0,0])
    assert d['source_work_j']==0
    assert d['joule_heat_j']==0
    assert d['stored_magnetic_energy_j']==0

def test_inductance_positive_definite_gate():
    with pytest.raises(ValueError):coupled_rl([[1,2],[2,1]],[[1,0],[0,1]],[1,0])

def test_resistance_not_negative():
    with pytest.raises(ValueError):coupled_rl([[1]], [[-1]], [1])

def test_copper_I_squared_scaling():
    a=copper_coil_screen(radius_m=.5,turns=10,wire_radius_m=.002,current_a=100)
    b=copper_coil_screen(radius_m=.5,turns=10,wire_radius_m=.002,current_a=200)
    assert b['resistive_power_w']==pytest.approx(4*a['resistive_power_w'])

@pytest.mark.parametrize('n',[0,-2])
def test_bad_turns(n):
    with pytest.raises(ValueError):copper_coil_screen(radius_m=1,turns=n,wire_radius_m=.002,current_a=1)
