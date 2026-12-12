"""Nonrelativistic single-particle, vacuum-field Boris orbit / boundary screen.

This is explicitly *not* a plasma simulation: no self-fields, collisions,
space charge, stochastic transport, kinetic FRC modes, nuclear reactions, or
neutron production. Single particle retention cannot establish tau_E.
"""
import math
import numpy as np
from .fieldlines import CylindricalDomain, coil_bank_vacuum_field

LIGHT_SPEED_M_S=299792458.
DEUTERON_MASS_KG=3.3435837724e-27
ELEMENTARY_CHARGE_C=1.602176634e-19


def boris_magnetic_step(x,v,charge_c,mass_kg,dt_s,field):
    """Time-centered velocity rotation under prescribed B and E=0.

    The standard Boris rotation is norm preserving for a magnetic-only push.
    Position is updated with the final velocity, a first-order trajectory
    approximation; it is not an exact gyro-orbit.
    """
    x=np.asarray(x,dtype=float)
    v=np.asarray(v,dtype=float)
    if x.shape!=(3,) or v.shape!=(3,) or not np.isfinite(x).all() or not np.isfinite(v).all():
        raise ValueError('finite 3-vectors required')
    for label,value in (('charge',charge_c),('mass',mass_kg),('step',dt_s)):
        if isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value):
            raise ValueError(f'nonfinite {label}')
    if mass_kg<=0 or dt_s<=0 or charge_c==0:raise ValueError('mass/step positive and charge nonzero required')
    b=np.asarray(field(x),dtype=float)
    if b.shape!=(3,) or not np.isfinite(b).all():raise ValueError('nonfinite magnetic field')
    t=charge_c*dt_s*b/(2*mass_kg)
    s=2*t/(1+float(t@t))
    v_prime=v+np.cross(v,t)
    new_v=v+np.cross(v_prime,s)
    new_x=x+new_v*dt_s
    return new_x,new_v,float(abs(charge_c)*np.linalg.norm(b)*dt_s/mass_kg)


def trace_particle(field,position_m,velocity_m_s,*,mass_kg,charge_c,
                   domain:CylindricalDomain,dt_s,steps):
    if type(steps)!=int or not 1<=steps<=100000:raise ValueError('steps out of range')
    x=np.asarray(position_m,dtype=float);v=np.asarray(velocity_m_s,dtype=float)
    if x.shape!=(3,) or v.shape!=(3,) or not np.isfinite(x).all() or not np.isfinite(v).all():
        raise ValueError('finite initial state required')
    if math.hypot(x[0],x[1])>=domain.radius_m or abs(x[2])>=domain.half_length_m:
        raise ValueError('particle initially outside domain')
    speed=np.linalg.norm(v)
    if speed>=.05*LIGHT_SPEED_M_S:
        raise ValueError('nonrelativistic model invalid for input speed')
    e0=.5*mass_kg*speed**2
    if e0<=0:raise ValueError('nonzero initial kinetic energy required')
    max_rel_error=0.;max_gyro=0.; exit_at=None
    for n in range(1,steps+1):
        x,v,angle=boris_magnetic_step(x,v,charge_c,mass_kg,dt_s,field)
        max_gyro=max(max_gyro,angle)
        max_rel_error=max(max_rel_error,abs(.5*mass_kg*float(v@v)-e0)/e0)
        if math.hypot(x[0],x[1])>=domain.radius_m:
            exit_at='radial_wall';break
        if x[2]>=domain.half_length_m:
            exit_at='positive_end';break
        if x[2]<=-domain.half_length_m:
            exit_at='negative_end';break
    return {'steps_completed':n,'simulated_time_s':n*dt_s,
            'final_position_m':x.tolist(),'final_velocity_m_s':v.tolist(),
            'initial_kinetic_energy_j':e0,'max_relative_energy_error':max_rel_error,
            'max_gyro_step_angle_rad':max_gyro,
            'gyro_resolution_warning':max_gyro>.2,
            'boundary_crossed':exit_at,'escaped_finite_domain':exit_at is not None,
            'meaning_of_no_escape':'NO_EXIT_IN_FINITE_SIMULATED_TIME_ONLY',
            'collisions_modeled':False,'self_consistent_plasma_fields':False,
            'energy_confinement_time_predicted':False,
            'fusion_plasma_confinement_demonstrated':False,'fusion_ignition_demonstrated':False}


def nine_coil_axis_ion_screen(coils,currents_a):
    """One deuteron launched axially in a prescribed nine-coil vacuum field.

    Strictly a single test trajectory, not a distribution and not a universal
    failure claim for all FRC plasma topologies.
    """
    if len(coils)!=9 or len(currents_a)!=9:raise ValueError('nine-coil screen requires nine coils')
    field=coil_bank_vacuum_field(coils,currents_a,segments=64)
    return trace_particle(field,[0.,0.,0.],[0.,0.,5e5],mass_kg=DEUTERON_MASS_KG,
                          charge_c=ELEMENTARY_CHARGE_C,
                          domain=CylindricalDomain(.25,.45),dt_s=1e-8,steps=160)
