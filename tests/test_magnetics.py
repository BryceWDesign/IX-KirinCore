import numpy as np
import pytest
from kirincore.magnetics import CircularCoil,filament_field,on_axis_field,numerical_divergence,field_fit

@pytest.mark.parametrize('z',[-.5,0,.2,.7])
@pytest.mark.parametrize('segments',[64,128,256])
def test_on_axis_analytic(z,segments):
    c=CircularCoil(.65,center_m=(0.,0.,.1),turns=8)
    actual=filament_field(c,[[0,0,z]],segments=segments)[0]
    assert actual[2]==pytest.approx(on_axis_field(.65,z-.1,8),rel=1e-10)
    assert np.linalg.norm(actual[:2])<1e-17

def test_rotated_coil_orientation():
    c=CircularCoil(.5,normal=(0.,1.,0.))
    assert filament_field(c,[[0,0,0]])[0,1]==pytest.approx(on_axis_field(.5,0),rel=1e-12)

def test_divergence_free_away_from_filament():
    c=CircularCoil(.7)
    assert abs(numerical_divergence(c,[.1,.1,.2],h=.0005))<1e-10

def test_current_sign_flip():
    c=CircularCoil(.5)
    p=[[.1,.2,.3]]
    assert np.allclose(filament_field(c,p,current_a=2),-filament_field(c,p,current_a=-2),atol=1e-15)

@pytest.mark.parametrize('kwargs',[{'radius_m':0},{'radius_m':1,'normal':(0,0,0)},{'radius_m':1,'turns':0}])
def test_invalid_coils(kwargs):
    with pytest.raises(ValueError):CircularCoil(**kwargs)

def test_points_on_filament_rejected():
    with pytest.raises(ValueError):filament_field(CircularCoil(.5),[[.5,0,0]],segments=64)

def test_training_and_independent_validation():
    coils=[CircularCoil(.45,center_m=(0,0,z)) for z in [-.2,.2]]
    points=np.array([[0,0,-.05],[.03,0,.05],[.05,.03,0.]])
    validation=np.array([[.09,.1,.1]])
    def field(pts):return 170*filament_field(coils[0],pts)+130*filament_field(coils[1],pts)
    out=field_fit(coils,points,field(points),300,validation_points_m=validation,validation_target_field_t=field(validation))
    assert out['training_rms_t']<1e-9
    assert out['withheld_rms_t']<1e-9
    assert max(out['currents_a'])<=300

def test_impossible_target_does_not_succeed():
    c=CircularCoil(.5)
    out=field_fit([c],[[0.,0.,0.]],[[0.,0.,1.]],10.)
    assert out['max_abs_current_a']<=10+1e-9
    assert out['training_rms_t']>.1
