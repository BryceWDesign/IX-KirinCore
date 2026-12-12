import json
import hashlib
import pytest
from kirincore.inquiry import choose_probe,holdout_audit
from kirincore.evidence import audit_experiment,on_off_count_screen,REQUIRED_DIAGNOSTICS


def test_inquiry_avoids_blocked():
    out=choose_probe(['A','B','C'],[[1,0,1],[2,3,1],[1.1,6,2]],1,forbidden=['B'])
    assert out['selected'][0] in ('A','C')
    assert not out['model_truth_established']

def test_inquiry_favors_disagreement():
    out=choose_probe(['A','B'],[[1,0],[2,3],[1.1,6]],1)
    assert out['selected']==['B']

def test_inquiry_does_not_leak_holdout():
    a=choose_probe(['x','y'],[[0,1],[1,8]],2)
    assert a['selected']==['y']
    assert not holdout_audit([0],[3],.1)['passed']

def test_no_evidence_fails(tmp_path):
    x=audit_experiment({'diagnostics':{}},tmp_path)
    assert len(x['issues'])>=len(REQUIRED_DIAGNOSTICS)
    assert not x['fusion_experiment_physically_verified_by_software']

def test_faked_manifest_cannot_claim_fusion(tmp_path):
    # Even a complete synthetic set merely advances to independent HUMAN review.
    evidence={}
    for label in REQUIRED_DIAGNOSTICS:
        name=label+'.txt';content=(label+': synthetic fixture').encode()
        (tmp_path/name).write_bytes(content)
        evidence[label]={'path':name,'sha256':hashlib.sha256(content).hexdigest(),
                         'instrument_id':'SYNTHETIC','acquired_utc':'2026-01-01T00:00:00Z','calibration_id':'SYNTHETIC'}
    x=audit_experiment({'diagnostics':evidence,'independent_review_completed':False},tmp_path)
    assert x['data_integrity_check_passed']
    assert not x['ready_for_human_fusion_evidence_review']
    assert not x['fusion_experiment_physically_verified_by_software']

def test_path_traversal_rejected(tmp_path):
    x=audit_experiment({'diagnostics':{'calibration':{'path':'../file','sha256':'a','instrument_id':'test',
                    'acquired_utc':'2026-01-01','calibration_id':'test'}}},tmp_path)
    assert not x['data_integrity_check_passed']

def test_on_off_counts():
    a=on_off_count_screen(50,40,5,10)
    assert a['net_excess_counts']==30
    assert a['not_a_fusion_diagnostic_by_itself']

def test_on_off_invalid():
    with pytest.raises(ValueError):on_off_count_screen(-1,0,1,1)
