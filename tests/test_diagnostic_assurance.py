"""Synthetic faults, adversarial inputs, and zero device-dispatch claims."""
from copy import deepcopy
from datetime import datetime, timezone, timedelta
import pytest
from kirincore.diagnostic_assurance import (review_frame, record_frame, audit_replay,
                                            canonical_digest, SCHEMA)


def example():
    acquired='2026-12-11T00:00:00+00:00'
    names=['coil_temperature_k','vessel_strain_microstrain','coolant_outlet_temperature_k','vacuum_pressure_pa']
    units=['K','microstrain','K','Pa']; values=[310.,100.,315.,.0001]
    bounds=[(250.,400.),(-500.,500.),(250.,400.),(0.,.001)]
    frame={'schema':SCHEMA,'frame_id':'SIM-1','acquired_utc':acquired,
           'evidence_class':'SYNTHETIC','channels':[
               {'name':n,'sensor_id':f's{i}','acquisition_group':f'g{i}',
                'unit':u,'value':v,'absolute_uncertainty':.00002 if i==3 else 1.,
                'calibration_id':f'c{i}','acquired_utc':acquired,'healthy':True}
               for i,(n,u,v) in enumerate(zip(names,units,values))]}
    policy={'limits':{n:{'unit':u,'lower':low,'upper':hi} for n,u,(low,hi) in zip(names,units,bounds)},
            'max_age_s':1.,'minimum_independent_groups':3,'required_channels':names}
    return frame,policy


def test_baseline_is_not_certified():
    f,p=example();result=review_frame(f,p)
    assert not result['issues']
    assert result['screen_status']=='WITHIN_DECLARED_LIMITS_FOR_THIS_FRAME_ONLY'
    assert result['independent_healthy_acquisition_groups']==4
    assert not result['device_operation_authorized']
    assert not result['nuclear_fusion_evidenced']


def test_breach_and_uncertainty_are_distinct():
    f,p=example();f['channels'][0]['value']=430.
    assert 'LIMIT_BREACH:s0' in review_frame(f,p)['issues']
    f,p=example();f['channels'][0]['value']=399.5
    assert 'UNCERTAINTY_CROSSES_LIMIT:s0' in review_frame(f,p)['issues']


def test_two_sensors_same_acquisition_are_not_independent():
    f,p=example()
    for c in f['channels']:c['acquisition_group']='shared-controller'
    assert 'INSUFFICIENT_INDEPENDENT_ACQUISITION_GROUPS' in review_frame(f,p)['issues']


def test_missing_required_fails_closed():
    f,p=example();f['channels'].pop()
    assert any(i.startswith('MISSING_REQUIRED:') for i in review_frame(f,p)['issues'])


def test_unhealthy_and_stale_fail_closed():
    f,p=example();f['channels'][0]['healthy']=False
    assert 'UNHEALTHY_OR_STALE:s0' in review_frame(f,p)['issues']
    f,p=example();f['channels'][0]['acquired_utc']='2026-12-10T23:00:00Z'
    assert 'UNHEALTHY_OR_STALE:s0' in review_frame(f,p)['issues']
    f,p=example();f['channels'][0]['acquired_utc']='2026-12-11T00:01:00Z'
    assert 'UNHEALTHY_OR_STALE:s0' in review_frame(f,p)['issues']


@pytest.mark.parametrize('edit',[
    lambda f,p: f['channels'][0].update({'sensor_id':'s1'}),
    lambda f,p: f['channels'][0].update({'unit':'rpm'}),
    lambda f,p: f['channels'][0].update({'value':float('nan')}),
    lambda f,p: f['channels'][0].update({'absolute_uncertainty':-1}),
    lambda f,p: f['channels'][0].update({'calibration_id':''}),
    lambda f,p: f.update({'acquired_utc':'2026-12-11'}),
    lambda f,p: f.update({'evidence_class':'VALIDATED_FUSION'}),
    lambda f,p: p.update({'minimum_independent_groups':1}),
    lambda f,p: p['limits']['coil_temperature_k'].update({'unit':'celsius'}),
    lambda f,p: p['limits']['coil_temperature_k'].update({'lower':1000.}),
    lambda f,p: f['channels'].append({'name':'invented'}),
])
def test_reject_malformed_data(edit):
    f,p=example();edit(f,p)
    with pytest.raises((ValueError,TypeError)):review_frame(f,p)


def test_record_and_trust_boundary():
    f,p=example();bundle=record_frame(f,p)
    assert audit_replay(bundle)['passed']
    assert not audit_replay(bundle)['external_authentication']
    assert audit_replay(bundle,trusted_digest=bundle['sha256'])['passed']
    assert not audit_replay(bundle,trusted_digest='a'*64)['passed']
    b=deepcopy(bundle);b['frame']['channels'][0]['value']=999.
    assert 'CONTENT_HASH' in audit_replay(b)['issues']
    c=deepcopy(bundle);c['result']['screen_status']='CERTIFIED_SAFE'
    c['sha256']=canonical_digest({k:v for k,v in c.items() if k!='sha256'})
    assert 'RECOMPUTATION_MISMATCH' in audit_replay(c)['issues']
    assert not audit_replay({'junk':1})['passed']


def test_only_experiment_unverified_is_allowed():
    f,p=example();f['evidence_class']='EXPERIMENTAL_UNVERIFIED'
    assert not review_frame(f,p)['physical_qualification']


def test_bounded_fault_campaign():
    from kirincore.fault_campaign import run_fault_campaign
    f,p=example();out=run_fault_campaign(f,p)
    assert out['faults_tested']==6
    assert out['software_checks_passed']==6
    assert not out['reactor_safety_qualified']
    assert not out['sensor_reliability_or_coverage_established']
    f['channels'][0]['value']=9999
    with pytest.raises(ValueError):run_fault_campaign(f,p)
    f,p=example();f['evidence_class']='EXPERIMENTAL_UNVERIFIED'
    with pytest.raises(ValueError):run_fault_campaign(f,p)
