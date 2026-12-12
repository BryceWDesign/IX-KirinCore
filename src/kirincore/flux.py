"""Axisymmetric flux from circular coils and a fixed-boundary Grad-Shafranov operator.

Domain is an annular R-Z patch (R>0), NOT a full free-boundary FRC.
Uniform prescribed p'(psi) and F'=0 give an ideal-MHD mathematical screen;
no stability, finite-length end closure, or kinetic effects are solved.
"""
from dataclasses import dataclass
import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
from .magnetics import CircularCoil
from .units import MU0, positive

@dataclass(frozen=True)
class FluxGrid:
    r_min: float = 0.18
    r_max: float = 0.82
    z_min: float = -0.45
    z_max: float = 0.45
    nr: int = 33
    nz: int = 49

    def __post_init__(self):
        positive('r_min',self.r_min)
        if not self.r_max>self.r_min or not self.z_max>self.z_min:
            raise ValueError('invalid finite bounds')
        if not 9 <= self.nr <= 201 or not 9 <= self.nz <= 201:
            raise ValueError('grid dimensions outside tested bounds')

    def axes(self):
        return np.linspace(self.r_min,self.r_max,self.nr),np.linspace(self.z_min,self.z_max,self.nz)


def circular_coil_flux(coil: CircularCoil, r_m, z_m, *, samples=768):
    """Return psi=R A_phi by independent vector-potential line integral.
    Only axis-aligned circular coils centered on the z axis are supported.
    """
    if tuple(coil.center_m[:2])!=(0.,0.) or tuple(coil.normal)!=(0.,0.,1.):
        raise ValueError('axisymmetric coils only')
    r=np.asarray(r_m,float)
    z=np.asarray(z_m,float)
    r,z=np.broadcast_arrays(r,z)
    if np.any(r<0) or not np.all(np.isfinite(r)) or not np.all(np.isfinite(z)):
        raise ValueError('finite nonnegative R required')
    if samples<64:raise ValueError('samples too small')
    theta=(np.arange(samples)+.5)*2*np.pi/samples
    a=coil.radius_m
    integral=np.zeros_like(r,dtype=float)
    # angle integration chunking, no near-wire self-field treatment
    for k in range(0,samples,48):
        ang=theta[k:k+48]
        distance=np.sqrt(r[...,None]**2+a*a-2*r[...,None]*a*np.cos(ang)+(z[...,None]-coil.center_m[2])**2)
        if np.any(distance<1e-8):raise ValueError('point on singular filament')
        integral+=np.sum(np.cos(ang)/distance,axis=-1)
    return MU0*coil.turns*a*r*integral/(2*samples)


def vacuum_boundary(grid: FluxGrid, coils, currents, uniform_bz_t=0.):
    if len(coils)!=len(currents):raise ValueError('coil/current dimension mismatch')
    rs,zs=grid.axes()
    rr,zz=np.meshgrid(rs,zs,indexing='ij')
    psi=.5*float(uniform_bz_t)*rr**2
    for c,i in zip(coils,currents):psi+=float(i)*circular_coil_flux(c,rr,zz)
    return psi


def grad_shafranov(grid: FluxGrid, boundary, *, pressure_gradient_pa_per_wb=0., source=None):
    """Solve Δ*ψ = -μ0 R² p'(ψ) + source(R,Z), Dirichlet boundary.

    p' is constant here; source permits an independent manufactured forcing.
    This is NOT an evolving, free-boundary, stable plasma equilibrium.
    """
    r,z=grid.axes();rr,zz=np.meshgrid(r,z,indexing='ij')
    bc=np.asarray(boundary,float)
    if bc.shape!=(grid.nr,grid.nz) or not np.all(np.isfinite(bc)):
        raise ValueError('boundary full-grid array required')
    if not np.isfinite(pressure_gradient_pa_per_wb):raise ValueError('invalid pressure gradient')
    rhs=-MU0*rr**2*pressure_gradient_pa_per_wb
    if source is not None:
        s=np.asarray(source,float)
        if s.shape!=rhs.shape or not np.all(np.isfinite(s)):raise ValueError('source shape')
        rhs=rhs+s
    dr=r[1]-r[0];dz=z[1]-z[0]
    size=(grid.nr-2)*(grid.nz-2)
    mat=lil_matrix((size,size))
    vec=np.zeros(size)
    def idx(i,j):return (i-1)*(grid.nz-2)+(j-1)
    for i in range(1,grid.nr-1):
        for j in range(1,grid.nz-1):
            row=idx(i,j)
            mat[row,row]=-2/dr**2-2/dz**2
            vec[row]=rhs[i,j]
            nbs=((i-1,j,1/dr**2+1/(2*r[i]*dr)),(i+1,j,1/dr**2-1/(2*r[i]*dr)),
                 (i,j-1,1/dz**2),(i,j+1,1/dz**2))
            for ii,jj,value in nbs:
                if ii in (0,grid.nr-1) or jj in (0,grid.nz-1):
                    vec[row]-=value*bc[ii,jj]
                else:mat[row,idx(ii,jj)]=value
    x=spsolve(mat.tocsr(),vec)
    out=bc.copy()
    out[1:-1,1:-1]=x.reshape((grid.nr-2,grid.nz-2))
    return out


def solovev_manufactured(grid: FluxGrid, c=0.03, bz=0.12):
    """Exact polynomial ψ=cR^4+(B/2)R²; pressure derivative -8c/μ0."""
    r,z=grid.axes();rr,zz=np.meshgrid(r,z,indexing='ij')
    exact=c*rr**4+.5*bz*rr**2
    computed=grad_shafranov(grid,exact,pressure_gradient_pa_per_wb=-8*c/MU0)
    error=np.linalg.norm(computed-exact)/np.linalg.norm(exact)
    return {'relative_l2_error':float(error),'nr':grid.nr,'nz':grid.nz,'pressure_gradient_pa_per_wb':float(-8*c/MU0)}


def local_bfield(grid: FluxGrid,psi):
    r,z=grid.axes()
    psi=np.asarray(psi,float)
    if psi.shape!=(grid.nr,grid.nz):raise ValueError('psi shape')
    d_r=np.gradient(psi,r,axis=0,edge_order=2)
    d_z=np.gradient(psi,z,axis=1,edge_order=2)
    br=-d_z/r[:,None]
    bz=d_r/r[:,None]
    return br,bz


def closed_isoflux_candidate(grid,psi):
    """Necessary contour heuristic, never proof of confinement.
    A level exists near an interior extremum that is absent on the boundary.
    """
    p=np.asarray(psi,float)
    if p.shape!=(grid.nr,grid.nz):raise ValueError('psi shape')
    interior=p[1:-1,1:-1]
    boundary=np.r_[p[0,:],p[-1,:],p[:,0],p[:,-1]]
    return bool(interior.max()>boundary.max()+1e-9 or interior.min()<boundary.min()-1e-9)
