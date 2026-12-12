"""Fail-closed OFFLINE magnetic-field feedback research on a vacuum coil plant.

This is NOT a plasma controller, validated magnetic actuator, real-time safety
system, or authorization to energize hardware. It is a numerical experiment:
coil currents -> computed fields -> two independent synthetic sensor channels ->
bounded least-squares proposal -> frozen field-map audit -> falsification.
"""
from __future__ import annotations
from dataclasses import dataclass
import math
import numpy as np
from scipy.optimize import lsq_linear
from .magnetics import CircularCoil, coil_bank_basis


@dataclass(frozen=True)
class FeedbackPolicy:
    max_current_a: float = 400.
    max_step_a: float = 30.
    max_age_s: float = 0.25
    max_channel_disagreement_t: float = 5.e-7

    def __post_init__(self):
        for value in (self.max_current_a,self.max_step_a,self.max_age_s,self.max_channel_disagreement_t):
            if isinstance(value,bool) or not math.isfinite(value) or value<=0:
                raise ValueError('feedback policy requires positive finite limits')
        if self.max_step_a>self.max_current_a:
            raise ValueError('maximum current step must not exceed absolute current limit')


def _measurement_gate(packets, sample_count, t_now, policy):
    """Reject channel reuse, missed acquisition, incompatible sensors and disagreement."""
    failures=[]; group_data={}; identities=set()
    if not isinstance(packets,(tuple,list)) or len(packets)!=2:
        return None,['INDEPENDENT_CHANNELS_REQUIRED']
    for packet in packets:
        if not isinstance(packet,dict) or set(packet) != {'group','sensor_id','time_s','calibrated','field_t','uncertainty_t'}:
            return None,['INVALID_PACKET_SCHEMA']
        group=packet['group']; identity=packet['sensor_id']
        if not isinstance(group,str) or not group.strip() or not isinstance(identity,str) or not identity.strip():
            return None,['INVALID_SENSOR_IDENTITY']
        if group in group_data or identity in identities:
            failures.append('NONINDEPENDENT_OR_REUSED_SENSOR')
        identities.add(identity)
        stamp=packet['time_s']
        if isinstance(stamp,bool) or not isinstance(stamp,(float,int)) or not math.isfinite(stamp):
            failures.append('INVALID_TIME');continue
        if stamp>t_now or t_now-stamp>policy.max_age_s:
            failures.append('STALE_OR_FUTURE_SENSOR')
        if packet['calibrated'] is not True:
            failures.append('UNCALIBRATED_SENSOR')
        u=packet['uncertainty_t']
        if isinstance(u,bool) or not isinstance(u,(int,float)) or not math.isfinite(u) or u<0:
            failures.append('INVALID_UNCERTAINTY');continue
        b=np.asarray(packet['field_t'],float)
        if b.shape!=(sample_count,3) or not np.all(np.isfinite(b)):
            failures.append('INVALID_FIELD_SAMPLES');continue
        group_data[group]=(b,float(u))
    if len(group_data)!=2:
        failures.append('INDEPENDENT_CHANNELS_REQUIRED')
    if failures:
        return None,sorted(set(failures))
    (ba,ua),(bb,ub)=list(group_data.values())
    delta=np.linalg.norm(ba-bb,axis=1)
    if np.any(delta>policy.max_channel_disagreement_t+ua+ub):
        return None,['SENSOR_DISAGREEMENT']
    return 0.5*(ba+bb),[]


def propose_offline(coils, observation_points, audit_points, target_currents_a,
                    commanded_currents_a, sensor_packets, policy=FeedbackPolicy(),
                    *, now_s=1.0, actual_disturbance_a=None):
    """Propose a correction, then audit it on a *synthetic* hidden plant.

    Actual disturbance is deliberately unavailable to the proposal. It is used
    only by the simulator for independent audit, not for fitting or selection.
    A failure always returns empty proposed currents; no hardware command exists.
    """
    if len(coils)<1:
        raise ValueError('need at least one coil')
    target=np.asarray(target_currents_a,float)
    command=np.asarray(commanded_currents_a,float)
    disturbance=np.asarray(actual_disturbance_a if actual_disturbance_a is not None else np.zeros(len(coils)),float)
    if any(a.shape!=(len(coils),) or not np.all(np.isfinite(a)) for a in (target,command,disturbance)):
        raise ValueError('invalid current vectors')
    if max(abs(target).max(),abs(command).max())>policy.max_current_a:
        raise ValueError('initial/target current outside declared bounds')
    points=np.asarray(observation_points,float)
    holdout=np.asarray(audit_points,float)
    if points.ndim!=2 or points.shape[1]!=3 or holdout.ndim!=2 or holdout.shape[1]!=3 or len(points)<3 or len(holdout)<2:
        raise ValueError('need distinct training/audit Nx3 grids')
    if not np.all(np.isfinite(points)) or not np.all(np.isfinite(holdout)):
        raise ValueError('invalid coordinates')
    if any(np.linalg.norm(p-q)<1e-8 for p in points for q in holdout):
        raise ValueError('training and audit positions must be disjoint')
    if isinstance(now_s,bool) or not math.isfinite(now_s):
        raise ValueError('invalid observation time')
    measured,issues=_measurement_gate(sensor_packets,len(points),now_s,policy)
    report={'schema':'kirincore.offline-feedback.v1',
            'evidence_class':'SYNTHETIC_VACUUM_FIELD',
            'proposal_status':'BLOCKED' if issues else 'PENDING',
            'sensor_issues':issues,'proposed_currents_a':None,
            'hardware_actuation_authorized':False,
            'plasma_confinement_demonstrated':False,'fusion_ignition_demonstrated':False}
    if issues:
        return report
    A=coil_bank_basis(coils,points)
    desired=A@target
    residual=desired-measured.reshape(-1)
    lower=np.maximum(-policy.max_step_a,-policy.max_current_a-command)
    upper=np.minimum(policy.max_step_a,policy.max_current_a-command)
    if np.any(lower>=upper):
        report['proposal_status']='BLOCKED';report['sensor_issues']=['NO_ACTUATOR_AUTHORITY']
        return report
    # This is deliberately a regularized inverse problem; cannot command hardware.
    fit=lsq_linear(A,residual,bounds=(lower,upper),tol=1e-12,max_iter=500,lsmr_tol='auto')
    if not fit.success or not np.all(np.isfinite(fit.x)):
        report['proposal_status']='BLOCKED';report['sensor_issues']=['OPTIMIZER_FAILURE']
        return report
    requested=command+fit.x
    H=coil_bank_basis(coils,holdout)
    before=H@(command+disturbance)-H@target
    after=H@(requested+disturbance)-H@target
    before_rms=float(np.sqrt(np.mean(before*before)))
    after_rms=float(np.sqrt(np.mean(after*after)))
    # No fake 'success' if the truth holdout does not improve.
    result='FROZEN_AUDIT_IMPROVED' if after_rms<before_rms-1e-15 else 'FROZEN_AUDIT_NO_IMPROVEMENT'
    report.update({'proposal_status':result,'proposed_currents_a':requested.tolist(),
                   'requested_delta_a':fit.x.tolist(),
                   'training_residual_before_rms_t':float(np.sqrt(np.mean(residual**2))),
                   'training_predicted_after_rms_t':float(np.sqrt(np.mean((A@fit.x-residual)**2))),
                   'audit_before_rms_t':before_rms,'audit_after_rms_t':after_rms,
                   'audit_points_never_used_for_fit':True,
                   'audit_uses_hidden_synthetic_disturbance_only':True})
    return report


def synthetic_feedback_campaign():
    """Seeded deterministic 3-coil study and four fail-closed negative controls."""
    coils=[CircularCoil(.62,center_m=(0.,0.,z)) for z in (-.30,0.,.30)]
    obs=np.array([[x,.017,z] for x in (-.13,0.,.13) for z in (-.18,0.,.18)])
    audit=np.array([[x,y,z] for x,y,z in ((.08,.06,.11),(-.06,.09,-.12),(.11,-.04,.07),(-.10,-.02,-.03))])
    A=coil_bank_basis(coils,obs)
    target=np.array([150.,180.,120.])
    command=np.array([128.,164.,105.])
    disturbance=np.array([18.,-34.,11.])
    # Same synthetic field seen by two *separate* acquisition groups.
    actual=(A@(command+disturbance)).reshape(-1,3)
    template=lambda group,idx,offset=0.,stamp=1.,calibrated=True: {
        'group':group,'sensor_id':f'sensor-{idx}', 'time_s':stamp,
        'calibrated':calibrated,'field_t':(actual+offset).tolist(),
        'uncertainty_t':1e-8}
    good=[template('g-a',1,1e-9),template('g-b',2,-1e-9)]
    def evaluate(packets):
        return propose_offline(coils,obs,audit,target,command,packets,
                               actual_disturbance_a=disturbance,now_s=1.0)
    healthy=evaluate(good)
    stale=evaluate([good[0],template('g-b',2,stamp=.2)])
    biased=evaluate([good[0],template('g-b',2,offset=5e-6)])
    same_group=evaluate([good[0],template('g-a',2)])
    uncalibrated=evaluate([good[0],template('g-b',2,calibrated=False)])
    return {'healthy':healthy,'faults':{'stale':stale,'biased':biased,
           'shared_acquisition':same_group,'uncalibrated':uncalibrated},
           'all_synthetic':True,'real_plasma_confinement_proven':False}


def common_mode_bias_counterexample():
    """Agreement of two biased sensors is not independent physical truth.

    Both sensors share a plausible systematic offset; the *real* synthetic
    coil field is already at target. Feedback would make it worse at unseen
    locations. A frozen audit rejects the misleading apparent improvement.
    """
    coils=[CircularCoil(.6,center_m=(0.,0.,z)) for z in (-.2,0.,.2)]
    obs=np.array([[x,.01,z] for x in (-.08,.0,.08) for z in (-.1,0.,.1)])
    audit=np.array([[.1,.025,-.15],[-.09,.044,.12],[.06,-.09,.19]])
    A=coil_bank_basis(coils,obs)
    current=np.array([135.,160.,150.])
    target=current.copy()
    # A shared calibration bias corresponds to the field of a fictitious
    # 20-ampere current offset; it is not in the true plant (audit).
    falsely_reported=(A@(current+np.array([20.,-10.,15.]))).reshape(-1,3)
    packets=[{'group':group,'sensor_id':f'biased-{j}', 'time_s':1.,
              'calibrated':True,'field_t':falsely_reported.tolist(),
              'uncertainty_t':1e-9} for j,group in enumerate(('receiver-a','receiver-b'))]
    result=propose_offline(coils,obs,audit,target,current,packets,
                           actual_disturbance_a=np.zeros(3))
    result['counterexample']='BOTH_ACQUISITION_GROUPS_SHARE_UNDECLARED_COMMON_MODE_BIAS'
    return result
