"""Constrained vacuum-field-line tracing inside a specified finite cylinder.

A field-line path in a *prescribed vacuum magnetic field* is NOT an ion orbit,
plasma confinement time, 3D-MHD equilibrium, or proof of closed flux surfaces.
Only an outward crossing of the specified numerical volume is established.
"""
from dataclasses import dataclass
import math
import numpy as np
from scipy.integrate import solve_ivp
from .magnetics import filament_field


@dataclass(frozen=True)
class CylindricalDomain:
    radius_m: float
    half_length_m: float

    def __post_init__(self):
        for k in ('radius_m','half_length_m'):
            v=getattr(self,k)
            if not isinstance(v,(int,float)) or not math.isfinite(v) or v<=0:raise ValueError(k)


def trace_vacuum_line(field, seed_m, domain: CylindricalDomain, *, sign=1,
                      max_arc_m=5., max_step_m=.015):
    """Integrate dx/ds = ±B/|B| until radius or finite-length boundary is crossed.

    This routine is intentionally agnostic to source: both uniform analytic
    fields and the independently coded finite-filament model can be audited.
    A 'no_exit' result is not a proof of a closed magnetic flux surface.
    """
    seed=np.asarray(seed_m,dtype=float)
    if seed.shape!=(3,) or not np.isfinite(seed).all():raise ValueError('finite 3D seed required')
    if not isinstance(sign,int) or sign not in (-1,1):raise ValueError('sign must be ±1')
    for key,val in [('max_arc_m',max_arc_m),('max_step_m',max_step_m)]:
        if not isinstance(val,(int,float)) or not math.isfinite(val) or val<=0:raise ValueError(key)
    if math.hypot(seed[0],seed[1])>=domain.radius_m or abs(seed[2])>=domain.half_length_m:
        raise ValueError('seed outside finite domain')

    def rhs(_s,y):
        b=np.asarray(field(np.asarray(y,float)),float)
        if b.shape!=(3,) or not np.isfinite(b).all():raise ValueError('field must be finite 3-vector')
        norm=np.linalg.norm(b)
        if norm<1e-16:raise ValueError('null or ill-conditioned magnetic field')
        return sign*b/norm
    def wall(_s,y):return domain.radius_m-math.hypot(float(y[0]),float(y[1]))
    def top(_s,y):return domain.half_length_m-float(y[2])
    def bottom(_s,y):return domain.half_length_m+float(y[2])
    for event in (wall,top,bottom):
        event.terminal=True
        event.direction=-1
    solution=solve_ivp(rhs,(0.,float(max_arc_m)),seed,events=[wall,top,bottom],
                      rtol=3e-8,atol=1e-10,max_step=float(max_step_m))
    if not solution.success:raise RuntimeError('field-line numerical integration failed')
    hit=next((name for name,ts in zip(('radial_wall','positive_end','negative_end'),solution.t_events) if len(ts)),None)
    return {'seed_m':seed.tolist(),'sign':sign,'arc_length_m':float(solution.t[-1]),
            'last_position_m':solution.y[:,-1].tolist(),'boundary_crossed':hit,
            'exited_domain':hit is not None,
            'closed_magnetic_surface_demonstrated':False,'plasma_confinement_demonstrated':False,
            'status':'vacuum_geometry_only'}


def coil_bank_vacuum_field(coils,currents_a,*,segments=128):
    if len(coils)!=len(currents_a) or not coils:raise ValueError('matching coils/currents required')
    currents=np.asarray(currents_a,float)
    if not np.isfinite(currents).all():raise ValueError('finite currents required')
    def field(point_m):
        p=np.asarray(point_m,float).reshape(1,3)
        return sum((filament_field(c,p,current_a=i,segments=segments)[0] for c,i in zip(coils,currents)),start=np.zeros(3))
    return field


def fieldline_screen(coils,currents_a,domain: CylindricalDomain,seeds,*,max_arc_m=3.):
    field=coil_bank_vacuum_field(coils,currents_a)
    lines=[]
    for seed in seeds:
        fwd=trace_vacuum_line(field,seed,domain,sign=1,max_arc_m=max_arc_m)
        back=trace_vacuum_line(field,seed,domain,sign=-1,max_arc_m=max_arc_m)
        lines.append({'seed_m':list(seed),'forward':fwd,'backward':back,
                      'both_directions_exit':fwd['exited_domain'] and back['exited_domain']})
    return {'lines':lines,'open_both_directions_count':sum(int(r['both_directions_exit']) for r in lines),
            'all_lines_open_within_screen':all(r['both_directions_exit'] for r in lines),
            'source':'prescribed vacuum thin-filament fields, no plasma currents',
            'plasma_confinement_demonstrated':False,'fusion_ignition_demonstrated':False}
