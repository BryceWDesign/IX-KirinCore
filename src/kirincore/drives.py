"""Quadrature transverse vacuum-field excitation from explicitly oriented coils.
No plasma penetration, induced electric field, RF heating or RMF current drive
is implied by plotting a rotating vacuum B vector.
"""
import math
import numpy as np
from .magnetics import CircularCoil,filament_field
from .units import positive


def quadrature_transverse_field(times_s, *, radius_m=.5, amplitude_a=200., frequency_hz=1000., turns=1):
    r=positive('radius_m',radius_m)
    frequency=positive('frequency_hz',frequency_hz)
    amplitude=positive('amplitude_a',amplitude_a,allow_zero=True)
    times=np.asarray(times_s,float)
    if times.ndim!=1 or not np.all(np.isfinite(times)) or len(times)>100_000:
        raise ValueError('finite time vector required')
    xcoil=CircularCoil(r,normal=(1.,0.,0.),turns=turns)
    ycoil=CircularCoil(r,normal=(0.,1.,0.),turns=turns)
    bx=filament_field(xcoil,[[0,0,0]])[0]
    by=filament_field(ycoil,[[0,0,0]])[0]
    omega=2*math.pi*frequency
    b=(np.cos(omega*times)[:,None]*bx + np.sin(omega*times)[:,None]*by)*amplitude
    return {'time_s':times.tolist(),'field_t':b.tolist(),
            'rms_field_t':float(np.sqrt(np.mean(np.sum(b**2,axis=1)))) if len(times) else 0.,
            'model':'prescribed-vacuum-quadrature-field',
            'plasma_current_drive_demonstrated':False,'electric_field_solved':False}
