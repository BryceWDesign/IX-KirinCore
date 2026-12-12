"""Deterministic, bounded *synthetic* fault campaign; no failure-rate estimates."""
from copy import deepcopy
from .diagnostic_assurance import review_frame


def run_fault_campaign(frame,policy):
    """Replay a single supplied synthetic reference frame under predefined faults.

    This checks *software response to assumed data changes*. It is not a
    reliability test and provides no physical sensor or hardware evidence.
    """
    if frame.get('evidence_class')!='SYNTHETIC':
        raise ValueError('fault replay only accepts SYNTHETIC evidence')
    original=review_frame(frame,policy)
    if original['issues']:
        raise ValueError('the control frame must meet its declared intervals')
    if len(frame['channels'])<3:
        raise ValueError('three reference channels required')
    def limit_breach(f,p):
        channel=f['channels'][0]
        channel['value']=p['limits'][channel['name']]['upper']+max(1.,channel['absolute_uncertainty'])*2
    def uncertain(f,p):
        channel=f['channels'][0]
        channel['value']=p['limits'][channel['name']]['upper']-channel['absolute_uncertainty']/2
    def group_collapse(f,p):
        for channel in f['channels']:channel['acquisition_group']='SAME_DAQ'
    def stale(f,p):
        f['channels'][0]['acquired_utc']='1999-01-01T00:00:00Z'
    def fault(f,p):
        f['channels'][0]['healthy']=False
    def absent(f,p):
        f['channels'].pop()
    interventions=[('overrange',limit_breach,'LIMIT_BREACH:'),
        ('uncertain_boundary',uncertain,'UNCERTAINTY_CROSSES_LIMIT:'),
        ('common_mode_acquisition',group_collapse,'INSUFFICIENT_INDEPENDENT_ACQUISITION_GROUPS'),
        ('stale_channel',stale,'UNHEALTHY_OR_STALE:'),
        ('unhealthy_channel',fault,'UNHEALTHY_OR_STALE:'),
        ('missing_required',absent,'MISSING_REQUIRED:')]
    results=[]
    for name,mutation,expected in interventions:
        f,p=deepcopy(frame),deepcopy(policy)
        mutation(f,p)
        r=review_frame(f,p)
        caught=any(x.startswith(expected) for x in r['issues'])
        results.append({'injected_fault':name,'detected_by_declared_rule':caught,
                        'reason_codes':r['issues'],
                        'device_operation_authorized':r['device_operation_authorized']})
    return {'scope':'FINITE_SYNTHETIC_MUTATIONS_ONLY',
            'control_screen':'WITHIN_DECLARED_LIMITS_FOR_THIS_FRAME_ONLY',
            'faults_tested':len(results),'software_checks_passed':sum(r['detected_by_declared_rule'] for r in results),
            'all_declared_faults_detected':all(r['detected_by_declared_rule'] for r in results),
            'results':results,'sensor_reliability_or_coverage_established':False,
            'reactor_safety_qualified':False,'fusion_ignition_demonstrated':False}
