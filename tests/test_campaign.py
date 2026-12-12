from kirincore.campaign import run_campaign

def test_full_campaign_numerics_pass_but_fusion_gates_fail():
    a=run_campaign()
    assert a['total']>=20
    assert a['passed']==a['total'], [x for x in a['checks'] if not x['pass']]
    assert a['acceptance_pass']
    assert not a['fusion_ignition_demonstrated']
    assert not a['hardware_validation']
    assert set(a['physical_fusion_gates'].values())=={'NOT_DEMONSTRATED','NOT_PRESENT'}
