import json
from kirincore.cli import main


def test_version_and_cli_budget(capsys):
    assert main(['budget','--density','1e20','--ion-kev','10','--tau','0.00001'])==0
    r=json.loads(capsys.readouterr().out)
    assert r['physical_fusion_demonstrated'] is False


def test_cli_transport(capsys):
    assert main(['transport'])==0
    assert not json.loads(capsys.readouterr().out)['confinement_predictive']


def test_cli_equilibrium(capsys):
    assert main(['equilibrium-check'])==0
    r=json.loads(capsys.readouterr().out)
    assert len(r['refinement'])==3


def test_cli_evidence(tmp_path,capsys):
    file=tmp_path/'manifest.json';file.write_text('{"diagnostics":{}}')
    assert main(['evidence-check',str(file),'--base-dir',str(tmp_path)])==0
    assert not json.loads(capsys.readouterr().out)['ready_for_human_fusion_evidence_review']


def test_cli_campaign(tmp_path,capsys):
    path=tmp_path/'campaign.json'
    assert main(['campaign','--output',str(path)])==0
    assert path.exists()
    r=json.loads(path.read_text())
    assert r['passed']==r['total']
    assert not r['fusion_ignition_demonstrated']


def test_cli_mhd(capsys):
    assert main(['mhd-check'])==0
    data=json.loads(capsys.readouterr().out)
    assert len(data['linear_acoustic_refinement'])==3
    assert data['numerical_verification_only']


def test_cli_burn_challenge(capsys):
    assert main(['burn-challenge','--tau','5','--alpha-fraction','.8','--duration','5'])==0
    r=json.loads(capsys.readouterr().out)
    assert r['end_temperature_keV']>10
    assert not r['physical_fusion_ignition_demonstrated']
    assert not r['energy_confinement_measured']


def test_cli_fieldline_screen(capsys):
    assert main(['fieldline-screen'])==0
    r=json.loads(capsys.readouterr().out)
    assert r['open_both_directions_count']==3
    assert not r['fusion_ignition_demonstrated']
