import json
from pathlib import Path
import pytest
from kirincore.cli import main

ROOT=Path(__file__).resolve().parents[1]/'examples'

@pytest.mark.parametrize('args,keys',[
    (['integrity-check','synthetic-integrity-frame.json','synthetic-integrity-policy.json'],['device_operation_authorized','screen_status']),
    (['integrity-faults','synthetic-integrity-frame.json','synthetic-integrity-policy.json'],['software_checks_passed','reactor_safety_qualified']),
    (['observability-check','--temperature-kev','10','20'],['actual_confinement_time_measured','numerical_rank']),
    (['candidate-neutrons','synthetic-neutron-candidates.json'],['independent_nuclear_fusion_evidence','candidate_count_screen_passed']),
    (['facility-screen','synthetic-facility-assumptions.json'],['actual_net_electricity_demonstrated','conditional_net_electric_w']),
    (['orbit-check'],['escaped_finite_domain','fusion_plasma_confinement_demonstrated']),
])
def test_cli_extensions(capsys,args,keys):
    actual=[str(ROOT/x) if x.endswith('.json') else x for x in args]
    assert main(actual)==0
    result=json.loads(capsys.readouterr().out)
    assert all(k in result for k in keys)


def test_cli_replay_creates_reproducible_file(tmp_path,capsys):
    dst=tmp_path/'record.json'
    args=['integrity-check',str(ROOT/'synthetic-integrity-frame.json'),
          str(ROOT/'synthetic-integrity-policy.json'),'--replay-output',str(dst)]
    assert main(args)==0
    data=json.loads(dst.read_text())
    assert data['result']['screen_status']=='WITHIN_DECLARED_LIMITS_FOR_THIS_FRAME_ONLY'
    assert json.loads(capsys.readouterr().out)['replay_audit']['passed']
