"""Passive coupled RL circuits, a surrogate for electromagnetic feedback.

L dI/dt + R I = V. This is not kinetic/MHD plasma self-consistency.
Midpoint time stepping gives a checkable discrete energy identity.
"""
import numpy as np
from .units import positive


def coupled_rl(inductance_h, resistance_ohm, source_v, *, dt_s=1e-4, steps=500):
    l=np.asarray(inductance_h,float)
    r=np.asarray(resistance_ohm,float)
    v=np.asarray(source_v,float)
    if l.ndim!=2 or l.shape[0]!=l.shape[1] or r.shape!=l.shape or v.shape!=(l.shape[0],):
        raise ValueError('matrix dimensions must match')
    if not all(np.all(np.isfinite(a)) for a in (l,r,v)) or not np.allclose(l,l.T,rtol=1e-12,atol=1e-14) or not np.allclose(r,r.T,rtol=1e-12,atol=1e-14):
        raise ValueError('only symmetric finite matrices supported')
    if np.min(np.linalg.eigvalsh(l))<=0 or np.min(np.linalg.eigvalsh(r))<0:
        raise ValueError('L must be positive definite and R semidefinite')
    dt=positive('dt_s',dt_s)
    if not isinstance(steps,int) or not 1<=steps<=200_000:
        raise ValueError('steps outside tested bounds')
    i=np.zeros(v.size)
    a=l/dt+r/2
    b=l/dt-r/2
    energy_in=0.; energy_heat=0.; max_current=0.
    last_current=i.copy()
    for _ in range(steps):
        nxt=np.linalg.solve(a,b@i+v)
        mid=(nxt+i)/2
        energy_in+=dt*(mid@v)
        energy_heat+=dt*(mid@r@mid)
        max_current=max(max_current,float(np.max(abs(nxt))))
        last_current=nxt.copy()
        i=nxt
    stored=float(.5*i@l@i)
    return {'final_current_a':i.tolist(),'source_work_j':float(energy_in),
            'joule_heat_j':float(energy_heat),'stored_magnetic_energy_j':stored,
            'energy_closure_error_j':float(energy_in-energy_heat-stored),
            'max_abs_current_a':max_current,
            'model':'linear-lumped-passive-surrogate',
            'not_modeled':['plasma shape','resistive-MHD','nonlinear conductivity','mutual inductance geometry validation']}


def copper_coil_screen(*, radius_m, turns, wire_radius_m, current_a, rho_ohm_m=1.724e-8):
    """DC thin-wire estimate only; excludes connectors, cooling and AC losses."""
    for name,val in [('radius_m',radius_m),('wire_radius_m',wire_radius_m),('rho_ohm_m',rho_ohm_m)]:positive(name,val)
    if not isinstance(turns,int) or turns<1:raise ValueError('turns')
    if not np.isfinite(current_a):raise ValueError('current_a')
    length=2*np.pi*radius_m*turns
    area=np.pi*wire_radius_m**2
    resistance=rho_ohm_m*length/area
    return {'conductor_length_m':float(length),'resistance_20c_ohm':float(resistance),
            'resistive_power_w':float(current_a**2*resistance),'current_density_a_m2':float(abs(current_a)/area),
            'ideal_dc_only':True}
