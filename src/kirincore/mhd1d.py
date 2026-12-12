"""Conservative 1D ideal-MHD transverse-field wave and shock screening.

Planar x geometry with Bx=0, periodic boundaries. Conserved state is
[rho, rho*v_x, total_energy, B_y]. No resistivity, finite ends, Bx dynamics,
heating sources, kinetic physics or reactor boundary is included.

Flux is Rusanov (local Lax-Friedrichs); the method is first-order accurate.
This module is not a full FRC confinement simulation.
"""
from dataclasses import dataclass
import math
import numpy as np
from .units import MU0,positive


@dataclass(frozen=True)
class MHDCase:
    length_m: float = 1.
    cells: int = 128
    gamma: float = 5./3.
    courant: float = .35

    def __post_init__(self):
        positive('length_m',self.length_m)
        if not isinstance(self.cells,int) or not 16<=self.cells<=8192:
            raise ValueError('cells must be an integer 16..8192')
        if not 1<self.gamma<=3:raise ValueError('gamma 1..3')
        if not 0<self.courant<=.5:raise ValueError('Courant limit <=0.5')


def conservative_state(rho,velocity,pressure,by, *, gamma=5./3.):
    arrays=np.broadcast_arrays(*[np.asarray(a,float) for a in (rho,velocity,pressure,by)])
    d,v,p,b=arrays
    if any(np.any(~np.isfinite(a)) for a in arrays) or np.any(d<=0) or np.any(p<=0):
        raise ValueError('positive finite density and pressure required')
    if not 1<gamma<=3:raise ValueError('gamma')
    e=p/(gamma-1)+.5*d*v*v+.5*b*b/MU0
    return np.stack((d,d*v,e,b),axis=-1)


def primitive_state(state, gamma=5./3.):
    q=np.asarray(state,float)
    if q.ndim!=2 or q.shape[1]!=4 or not np.all(np.isfinite(q)):
        raise ValueError('state must be finite Nx4')
    d,m,e,b=[q[:,i] for i in range(4)]
    if np.any(d<=0):raise ValueError('negative/zero density')
    velocity=m/d
    pressure=(gamma-1)*(e-.5*m*m/d-.5*b*b/MU0)
    if np.any(pressure<=0):
        raise ValueError('nonphysical negative/zero thermal pressure: reduce time step or reject scenario')
    return d,velocity,pressure,b


def flux(state,gamma=5./3.):
    d,v,p,b=primitive_state(state,gamma)
    q=np.asarray(state)
    magnetic_pressure=b*b/(2*MU0)
    flx=np.column_stack((d*v,d*v*v+p+magnetic_pressure,
                           (q[:,2]+p+magnetic_pressure)*v,v*b))
    cfast=np.sqrt(gamma*p/d+b*b/(MU0*d))
    return flx,np.abs(v)+cfast


def evolve_periodic(case:MHDCase,initial, duration_s):
    """First-order finite-volume Rusanov update and conserved-volume audit."""
    if not isinstance(case,MHDCase):raise TypeError('MHDCase required')
    positive('duration_s',duration_s,allow_zero=True)
    u=np.asarray(initial,float).copy()
    if u.shape!=(case.cells,4):raise ValueError('initial state incompatible with grid')
    primitive_state(u,case.gamma)
    dx=case.length_m/case.cells
    t=0.;steps=0
    initial_total=np.sum(u,axis=0)*dx
    while t < duration_s-1e-14:
        f,speed=flux(u,case.gamma)
        dt=min(case.courant*dx/np.max(speed),duration_s-t)
        ur=np.roll(u,-1,axis=0)
        fr=np.roll(f,-1,axis=0)
        speed_r=np.roll(speed,-1)
        interface=.5*(f+fr)-.5*np.maximum(speed,speed_r)[:,None]*(ur-u)
        candidate=u-dt/dx*(interface-np.roll(interface,1,axis=0))
        primitive_state(candidate,case.gamma)  # fail, never clamp unphysical states
        u=candidate;t+=dt;steps+=1
        if steps>500_000:raise RuntimeError('time-step budget exceeded')
    total=np.sum(u,axis=0)*dx
    return {'state':u,'time_s':t,'steps':steps,
            'conserved_initial':initial_total,'conserved_final':total,
            'conserved_relative_error':float(np.linalg.norm(total-initial_total)/max(np.linalg.norm(initial_total),1e-30)),
            'one_dimensional_periodic_ideal_mhd_only':True,
            'finite_length_confinement_demonstrated':False}


def rightward_acoustic_wave(case:MHDCase,amplitude=1e-4,pressure_pa=1.,density_kg_m3=1.):
    """Small-amplitude right-going acoustic initial condition with zero B_y.

    Linear analytic solution is available for a time before nonlinear effects
    become important; use to assess convergence, not nonlinear shock accuracy.
    """
    positive('amplitude',amplitude)
    positive('pressure_pa',pressure_pa)
    positive('density_kg_m3',density_kg_m3)
    x=(np.arange(case.cells)+.5)*case.length_m/case.cells
    wave=amplitude*np.cos(2*np.pi*x/case.length_m)
    c=math.sqrt(case.gamma*pressure_pa/density_kg_m3)
    density=density_kg_m3*(1+wave)
    velocity=c*wave
    pressure=pressure_pa+case.gamma*pressure_pa*wave
    return x,conservative_state(density,velocity,pressure,0.,gamma=case.gamma)
