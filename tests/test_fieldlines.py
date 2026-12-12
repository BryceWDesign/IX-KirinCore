import math
import numpy as np
import pytest
from kirincore.fieldlines import CylindricalDomain,trace_vacuum_line,coil_bank_vacuum_field,fieldline_screen
from kirincore.geometry import candidates


def test_uniform_field_exits_at_analytic_axial_distance():
    field=lambda _pos: np.array([0.,0.,2.])
    domain=CylindricalDomain(.5,.8)
    plus=trace_vacuum_line(field,[.1,0.,.2],domain,sign=1)
    minus=trace_vacuum_line(field,[.1,0.,.2],domain,sign=-1)
    assert plus['boundary_crossed']=='positive_end'
    assert minus['boundary_crossed']=='negative_end'
    assert plus['arc_length_m']==pytest.approx(.6,abs=1e-6)
    assert minus['arc_length_m']==pytest.approx(1.,abs=1e-6)


def test_uniform_radial_field_exits_side_wall():
    field=lambda _pos: np.array([1.,0.,0.])
    line=trace_vacuum_line(field,[.15,0.,0.],CylindricalDomain(.5,.8))
    assert line['boundary_crossed']=='radial_wall'
    assert line['arc_length_m']==pytest.approx(.35,abs=1e-6)


def test_zero_field_rejected():
    with pytest.raises(ValueError,match='null'):
        trace_vacuum_line(lambda pos: np.zeros(3),[0.,0.,0.],CylindricalDomain(.2,.5))

@pytest.mark.parametrize('point',[[.5,0.,0.],[0.,0.,.8],[float('nan'),0.,0.]])
def test_invalid_seeds_rejected(point):
    with pytest.raises(ValueError):trace_vacuum_line(lambda pos:np.array([0.,0.,1.]),point,CylindricalDomain(.5,.8))


def test_nonexiting_path_not_misrepresented_as_closed():
    line=trace_vacuum_line(lambda _pos:np.array([0.,0.,1.]),[0.,0.,0.],
                           CylindricalDomain(.5,.8),max_arc_m=.2)
    assert not line['exited_domain']
    assert not line['closed_magnetic_surface_demonstrated']


def test_coaxial_nine_coil_vacuum_field_exits_both_finite_ends():
    coils=next(cs for name,cs in candidates() if name=='nine-coil-staggered')
    domain=CylindricalDomain(.25,.45)
    screen=fieldline_screen(coils,[600.]*len(coils),domain,
               seeds=[(.03,0.,0.),(.1,0.,0.),(.17,0.,0.)],max_arc_m=2.)
    assert screen['open_both_directions_count']==3
    assert screen['all_lines_open_within_screen']
    assert all(r['forward']['boundary_crossed']=='positive_end' for r in screen['lines'])
    assert all(r['backward']['boundary_crossed']=='negative_end' for r in screen['lines'])
    assert not screen['plasma_confinement_demonstrated']


def test_mismatched_coils_currents_rejected():
    coils=next(cs for name,cs in candidates() if name.startswith('pair'))
    with pytest.raises(ValueError):coil_bank_vacuum_field(coils,[100])
