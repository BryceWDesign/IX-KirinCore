import copy
import numpy as np
import pytest
from kirincore.feedback_research import FeedbackPolicy,propose_offline,synthetic_feedback_campaign
from kirincore.magnetics import CircularCoil,coil_bank_basis


def test_healthy_reduces_error_in_frozen_holdout():
    c=synthetic_feedback_campaign()['healthy']
    assert c['proposal_status']=='FROZEN_AUDIT_IMPROVED'
    assert c['audit_after_rms_t'] < c['audit_before_rms_t']
    assert max(abs(v) for v in c['requested_delta_a']) <=30+1e-8
    assert not c['hardware_actuation_authorized']
    assert not c['plasma_confinement_demonstrated']


def test_faults_block_all_commands():
    faults=synthetic_feedback_campaign()['faults']
    assert set(faults)=={'stale','biased','shared_acquisition','uncalibrated'}
    for f in faults.values():
        assert f['proposal_status']=='BLOCKED'
        assert f['proposed_currents_a'] is None
        assert f['sensor_issues']


def test_plant_disturbance_not_used_for_proposal():
    # Counterfactual: the same packets and command must give the same proposal
    # even if the independent hidden plant audit sees a different disturbance.
    coils=[CircularCoil(.6,center_m=(0,0,z)) for z in (-.2,0.,.2)]
    pts=np.array([[x,0,z] for x in (-.05,0.,.06) for z in (-.1,0.,.13)])
    frozen=np.array([[.1,.02,.11],[-.08,.05,-.17]])
    current=np.array([100.,125.,110.]);target=np.array([120.,145.,130.])
    b=(coil_bank_basis(coils,pts)@current).reshape(-1,3)
    ps=[{'group':g,'sensor_id':str(i),'time_s':1.,'calibrated':True,
         'field_t':b.tolist(),'uncertainty_t':0.} for i,g in enumerate(['a','b'])]
    x=propose_offline(coils,pts,frozen,target,current,ps,actual_disturbance_a=np.zeros(3))
    y=propose_offline(coils,pts,frozen,target,current,ps,actual_disturbance_a=np.array([50.,-35.,15.]))
    assert np.allclose(x['proposed_currents_a'],y['proposed_currents_a'])
    assert x['audit_after_rms_t'] != y['audit_after_rms_t']


def test_source_current_over_limit_rejected():
    coils=[CircularCoil(.5,center_m=(0,0,z)) for z in (-.2,0.,.2)]
    with pytest.raises(ValueError):
        propose_offline(coils,np.zeros((3,3)),np.ones((2,3)),[1000,0,0],[0,0,0],[])


def test_nonindependent_packets_blocked():
    r=synthetic_feedback_campaign()
    assert r['faults']['shared_acquisition']['sensor_issues']


@pytest.mark.parametrize('value',[0.,-1.,float('inf'),float('nan')])
def test_invalid_policy_rejected(value):
    with pytest.raises(ValueError):FeedbackPolicy(max_step_a=value)


def test_common_mode_error_frozen_audit_catches_false_improvement():
    from kirincore.feedback_research import common_mode_bias_counterexample
    counter=common_mode_bias_counterexample()
    assert counter['sensor_issues']==[]  # pairwise agreement alone is NOT truth
    assert counter['training_predicted_after_rms_t'] < counter['training_residual_before_rms_t']
    assert counter['proposal_status']=='FROZEN_AUDIT_NO_IMPROVEMENT'
    assert counter['audit_before_rms_t'] < 1e-15
    assert counter['audit_after_rms_t'] > 1e-7
    assert not counter['hardware_actuation_authorized']
