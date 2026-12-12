"""Offline, conservative structural/plant diagnostic assurance; NO control outputs.

Independent implementation of bounded evidence review. Measurements and limits are
SUPPLIED, NOT validated hardware data. A successful screen authorizes no operation.
Physical performance, sensor calibration, radiation survival and fusion are NOT
established by these checks. Recorded acquisition groups prevent fake corroboration.
"""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
import math

SCHEMA = 'kirincore.diagnostic-assurance.v1'
_ALLOWED = ('coil_temperature_k','vessel_strain_microstrain',
            'coolant_outlet_temperature_k','vacuum_pressure_pa')
_UNITS = ('K','microstrain','K','Pa')


def _finite(value, name):
    if isinstance(value, bool) or not isinstance(value, (int,float)) or not math.isfinite(value):
        raise ValueError(f'{name} must be a finite real number')
    return float(value)


def _parse_time(value):
    if not isinstance(value,str):
        raise ValueError('timestamp must be an offset-aware ISO-8601 string')
    try:
        result=datetime.fromisoformat(value.replace('Z','+00:00'))
    except ValueError as e:
        raise ValueError('invalid timestamp') from e
    if result.tzinfo is None or result.utcoffset() is None:
        raise ValueError('timestamp must include timezone offset')
    return result.astimezone(timezone.utc)


def review_frame(frame: dict, policy: dict):
    """Analyze one frame against *declared* absolute uncertainty intervals.

    This is not a real-time controller. Fault/missing evidence always blocks
    favorable screening. No statistical coverage is inferred from uncertainty.
    """
    if not isinstance(frame,dict) or set(frame) != {'schema','frame_id','acquired_utc','evidence_class','channels'}:
        raise ValueError('invalid frame schema')
    if frame['schema']!=SCHEMA or frame['evidence_class'] not in ('SYNTHETIC','EXPERIMENTAL_UNVERIFIED'):
        raise ValueError('invalid scope/evidence class')
    if not isinstance(frame['frame_id'],str) or not frame['frame_id'].strip():
        raise ValueError('missing frame identity')
    t=_parse_time(frame['acquired_utc'])
    if not isinstance(policy,dict) or set(policy)!={'limits','max_age_s','minimum_independent_groups','required_channels'}:
        raise ValueError('invalid policy schema')
    max_age=_finite(policy['max_age_s'],'max_age_s')
    if max_age<=0:raise ValueError('max_age_s must be positive')
    quorum=policy['minimum_independent_groups']
    if type(quorum)!=int or quorum<2:raise ValueError('independent group quorum must be >=2')
    required=policy['required_channels']
    if not isinstance(required,list) or not required or len(set(required))!=len(required) or any(x not in _ALLOWED for x in required):
        raise ValueError('invalid required channels')
    limits=policy['limits']
    if not isinstance(limits,dict) or set(limits)!=set(required):
        raise ValueError('limits must match required channels')
    for name,p in limits.items():
        if set(p) != {'unit','lower','upper'} or p['unit']!=_UNITS[_ALLOWED.index(name)]:
            raise ValueError('limit unit/shape mismatch')
        lo,hi=_finite(p['lower'],'lower'),_finite(p['upper'],'upper')
        if not lo<hi:raise ValueError('invalid limit interval')
    if not isinstance(frame['channels'],list) or len(frame['channels'])>128:
        raise ValueError('channels must be a bounded list')
    issues=[]; details=[]; groups=set(); ids=set(); seen=set()
    for c in frame['channels']:
        if not isinstance(c,dict) or set(c)!={'name','sensor_id','acquisition_group','unit','value','absolute_uncertainty','calibration_id','acquired_utc','healthy'}:
            raise ValueError('channel schema mismatch')
        name=c['name']
        if name not in required:raise ValueError('unknown/unrequired measurement')
        if any(not isinstance(c[k],str) or not c[k].strip() for k in ('sensor_id','acquisition_group','calibration_id')):
            raise ValueError('sensor provenance incomplete')
        if type(c['healthy']) is not bool:raise ValueError('health must be boolean')
        if c['unit']!=limits[name]['unit']:raise ValueError('unit mismatch')
        if c['sensor_id'] in ids:raise ValueError('duplicated sensor identity')
        ids.add(c['sensor_id'])
        v=_finite(c['value'],'sensor value')
        u=_finite(c['absolute_uncertainty'],'absolute uncertainty')
        if u<0:raise ValueError('negative uncertainty')
        age=(t-_parse_time(c['acquired_utc'])).total_seconds()
        healthy=c['healthy'] and 0<=age<=max_age
        if not healthy:issues.append('UNHEALTHY_OR_STALE:'+c['sensor_id'])
        else: groups.add(c['acquisition_group'])
        seen.add(name)
        low=v-u;high=v+u
        p=limits[name]
        # An interval outside the envelope is either a clear breach or indeterminate.
        breach=low>p['upper'] or high<p['lower']
        overlap=not (low>=p['lower'] and high<=p['upper'])
        if healthy and breach:issues.append('LIMIT_BREACH:'+c['sensor_id'])
        elif healthy and overlap:issues.append('UNCERTAINTY_CROSSES_LIMIT:'+c['sensor_id'])
        details.append({'name':name,'sensor_id':c['sensor_id'],'acquisition_group':c['acquisition_group'],
                        'observed_interval':[low,high],'declared_limit':[p['lower'],p['upper']],
                        'fresh_healthy':healthy,'interval_outside':breach,'straddles_limit':overlap and not breach})
    for req in required:
        if req not in seen:issues.append('MISSING_REQUIRED:'+req)
    if len(groups)<quorum:issues.append('INSUFFICIENT_INDEPENDENT_ACQUISITION_GROUPS')
    # Conservative: never authorize a device. A 'no issues' result is ONLY a
    # statement about this single supplied frame's declared intervals.
    status='REVIEW_REQUIRED' if issues else 'WITHIN_DECLARED_LIMITS_FOR_THIS_FRAME_ONLY'
    return {'schema':SCHEMA,'frame_id':frame['frame_id'],'evidence_class':frame['evidence_class'],
            'screen_status':status,'issues':sorted(set(issues)),
            'independent_healthy_acquisition_groups':len(groups),'channels':details,
            'device_operation_authorized':False,'plasma_confinement_demonstrated':False,
            'nuclear_fusion_evidenced':False,'physical_qualification':False}


def canonical_digest(value):
    """Unkeyed SHA-256 only; externally trusted record is needed for authenticity."""
    return hashlib.sha256(json.dumps(value,sort_keys=True,ensure_ascii=False,
        separators=(',',':'),allow_nan=False).encode('utf-8')).hexdigest()


def record_frame(frame,policy):
    record={'schema':'kirincore.diagnostic-replay.v1','frame':frame,'policy':policy,
            'result':review_frame(frame,policy),'software_claim':'OFFLINE_SCREEN_ONLY'}
    record['sha256']=canonical_digest(record)
    return record


def audit_replay(record, trusted_digest=None):
    if not isinstance(record,dict) or set(record)!={'schema','frame','policy','result','software_claim','sha256'}:
        return {'passed':False,'issues':['SCHEMA'],'external_authentication':False}
    payload={k:v for k,v in record.items() if k!='sha256'}
    issues=[]
    if record['schema']!='kirincore.diagnostic-replay.v1' or record['software_claim']!='OFFLINE_SCREEN_ONLY':
        issues.append('CLAIM_SCOPE')
    if canonical_digest(payload)!=record['sha256']:issues.append('CONTENT_HASH')
    if trusted_digest is not None and (not isinstance(trusted_digest,str) or record['sha256']!=trusted_digest):
        issues.append('EXTERNAL_DIGEST_MISMATCH')
    try:
        if review_frame(record['frame'],record['policy'])!=record['result']:
            issues.append('RECOMPUTATION_MISMATCH')
    except (ValueError,TypeError,KeyError):
        issues.append('RECOMPUTATION_INVALID')
    return {'passed':not issues,'issues':issues,
            'external_authentication':False,'fusion_evidence':False}
