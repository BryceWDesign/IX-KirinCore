import math
import numpy as np
import pytest
from kirincore.drives import quadrature_transverse_field
from kirincore.geometry import candidates,compare_layouts


def test_rotating_vacuum_vector_magnitude():
    ts=np.linspace(0,.002,80)
    r=quadrature_transverse_field(ts,frequency_hz=1000,amplitude_a=50)
    v=np.asarray(r['field_t'])
    amplitudes=np.linalg.norm(v,axis=1)
    assert np.std(amplitudes)/np.mean(amplitudes)<1e-11
    assert not r['plasma_current_drive_demonstrated']


def test_rotate_quarter_cycle():
    r=quadrature_transverse_field([0.,.00025],frequency_hz=1000)
    a,b=np.asarray(r['field_t'])
    assert abs(a@b)<1e-18


def test_zero_drive_no_field():
    r=quadrature_transverse_field([0.,1e-3],amplitude_a=0)
    assert not any(any(abs(v)>0 for v in row) for row in r['field_t'])


def test_geometry_search_bounded_and_audited():
    d=compare_layouts()
    assert len(d['result'])==19
    assert any(x['coils']==9 for x in d['result'])
    assert all(x['peak_current_a']<=600+1e-7 for x in d['result'])
    assert all(x['withheld_rms_t']>0 and x['assumed_dc_copper_w']>=0 for x in d['result'])
    assert any(x['pareto_nondominated'] for x in d['result'])
    assert d['frozen_audit_points']==5
    assert all(x['frozen_audit_rms_t']>0 for x in d['result'])
    assert not d['fusion_capability_inferred']
