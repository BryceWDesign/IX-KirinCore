import numpy as np
import pytest
from kirincore.flux import FluxGrid,solovev_manufactured,grad_shafranov,circular_coil_flux,vacuum_boundary,local_bfield,closed_isoflux_candidate
from kirincore.magnetics import CircularCoil,filament_field

@pytest.mark.parametrize('n',[17,25,33,49])
def test_exact_solvable_pressure_equilibrium(n):
    a=solovev_manufactured(FluxGrid(nr=n,nz=n))
    assert a['relative_l2_error']<.0001

def test_second_order_refinement():
    errors=[solovev_manufactured(FluxGrid(nr=n,nz=n))['relative_l2_error'] for n in [17,33,65]]
    assert errors[1]/errors[0]<.4
    assert errors[2]/errors[1]<.4

def test_constant_background_field_has_exact_GS_operator_solution():
    g=FluxGrid(nr=21,nz=25)
    r,z=g.axes();rr,zz=np.meshgrid(r,z,indexing='ij')
    bc=.5*.3*rr**2
    psi=grad_shafranov(g,bc)
    assert np.max(np.abs(psi-bc))<1e-11
    br,bz=local_bfield(g,psi)
    assert np.max(abs(br[2:-2,2:-2]))<1e-9
    assert np.max(abs(bz[2:-2,2:-2]-.3))<1e-10
    assert not closed_isoflux_candidate(g,psi)

def test_coil_flux_agrees_with_filament_Bz_by_derivative():
    c=CircularCoil(1.1,center_m=(0,0,.7))
    r=.4;z=0.;h=1e-4
    psi_plus=circular_coil_flux(c,r+h,z)
    psi_minus=circular_coil_flux(c,r-h,z)
    numerical=(psi_plus-psi_minus)/(2*h*r)
    b=filament_field(c,[[r,0,z]],segments=768)[0,2]
    assert numerical==pytest.approx(b,rel=.005)

def test_off_domain_coils_harmonic_vacuum():
    g=FluxGrid(nr=21,nz=29)
    coils=[CircularCoil(1.1,center_m=(0.,0.,z)) for z in [-.7,.7]]
    bc=vacuum_boundary(g,coils,[1000,1000],uniform_bz_t=.005)
    psi=grad_shafranov(g,bc)
    assert np.linalg.norm(psi-bc)/np.linalg.norm(bc)<.005

def test_boundaries_exact():
    g=FluxGrid(nr=17,nz=17)
    rng=np.random.default_rng(1)
    bc=rng.normal(size=(17,17))
    result=grad_shafranov(g,bc)
    for edge in [lambda p:p[:,0],lambda p:p[:,-1],lambda p:p[0,:],lambda p:p[-1,:]]:
        assert np.allclose(edge(result),edge(bc))

def test_important_failure_controls():
    g=FluxGrid()
    with pytest.raises(ValueError):grad_shafranov(g,np.ones((2,2)))
    with pytest.raises(ValueError):grad_shafranov(g,np.ones((g.nr,g.nz)),source=np.ones((4,4)))
    with pytest.raises(ValueError):FluxGrid(r_min=0)
    with pytest.raises(ValueError):circular_coil_flux(CircularCoil(.5,center_m=(.1,0,0)),.3,0.)
