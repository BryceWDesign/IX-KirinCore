import numpy as np
import pytest
from kirincore.magnetics import CircularCoil,filament_field,field_fit
from kirincore.flux import FluxGrid,grad_shafranov,vacuum_boundary,circular_coil_flux
from kirincore.inquiry import choose_probe,holdout_audit
from kirincore.evidence import audit_experiment
from kirincore.circuits import coupled_rl
from kirincore.drives import quadrature_transverse_field


def test_reject_bad_vectors():
    with pytest.raises(ValueError):filament_field(CircularCoil(.1),[1,2,3])
    with pytest.raises(ValueError):filament_field(CircularCoil(.1),[[float('nan'),0,0]])
    with pytest.raises(ValueError):filament_field(CircularCoil(.1),[[0,0,0]],segments=4)

def test_reject_current_nan():
    with pytest.raises(ValueError):filament_field(CircularCoil(.5),[[0,0,0]],current_a=float('nan'))

def test_reject_missing_validation():
    with pytest.raises(ValueError):field_fit([CircularCoil(.1)],[[0,0,0]],[[0,0,0]],5,validation_points_m=[[0,0,0]])

def test_reject_invalid_flux_input():
    grid=FluxGrid(nr=9,nz=9)
    with pytest.raises(ValueError):vacuum_boundary(grid,[CircularCoil(.1)],[1.,2.])
    with pytest.raises(ValueError):grad_shafranov(grid,np.ones((9,9)),pressure_gradient_pa_per_wb=float('nan'))
    with pytest.raises(ValueError):circular_coil_flux(CircularCoil(.1),-1,0)

def test_probe_failures():
    with pytest.raises(ValueError):choose_probe(['a'],[[1]],1)
    with pytest.raises(ValueError):choose_probe(['a'],[[1],[2]],0)
    with pytest.raises(ValueError):holdout_audit([1,2],[1,2,3],.1)

def test_bogus_manifest_type():
    with pytest.raises(ValueError):audit_experiment({'diagnostics':[]},'.')

def test_invalid_drives():
    with pytest.raises(ValueError):quadrature_transverse_field([float('nan')])

def test_circuits_wrong_shape():
    with pytest.raises(ValueError):coupled_rl([[.1]],[[.2]],[1,2])
