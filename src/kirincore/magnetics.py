"""Original thin-filament magnetostatics; no finite conductor or plasma response.

Field: B(x) = mu0 I/(4 pi) integral dl x (x-x') / |x-x'|^3.
The numerical midpoint quadrature converges away from the filament.
"""
from dataclasses import dataclass
import math
import numpy as np
from scipy.optimize import lsq_linear
from .units import MU0, positive

@dataclass(frozen=True)
class CircularCoil:
    radius_m: float
    center_m: tuple[float, float, float] = (0., 0., 0.)
    normal: tuple[float, float, float] = (0., 0., 1.)
    turns: int = 1

    def __post_init__(self):
        positive('radius_m', self.radius_m)
        if type(self.turns) is not int or self.turns < 1:
            raise ValueError('turns must be a positive integer')
        if not np.all(np.isfinite(self.center_m)):
            raise ValueError('invalid center')
        n = np.asarray(self.normal, dtype=float)
        if n.shape != (3,) or not np.all(np.isfinite(n)) or np.linalg.norm(n) == 0:
            raise ValueError('normal must be a finite nonzero 3-vector')


def _frame(normal):
    n = np.asarray(normal, dtype=float)
    n = n / np.linalg.norm(n)
    ref = np.array([0., 0., 1.]) if abs(n[2]) < .8 else np.array([1., 0., 0.])
    u = np.cross(n, ref)
    u /= np.linalg.norm(u)
    return u, np.cross(n, u)


def filament_field(coil: CircularCoil, points_m, current_a=1., segments=256):
    """Return B in T, shape (N,3). Filament singularities are rejected."""
    pts = np.asarray(points_m, dtype=float)
    if pts.ndim != 2 or pts.shape[1] != 3 or not np.all(np.isfinite(pts)):
        raise ValueError('points must be finite Nx3')
    if type(segments) is not int or segments < 16 or segments > 4096:
        raise ValueError('segments outside verified range')
    if not math.isfinite(current_a):
        raise ValueError('current must be finite')
    # Reject the analytic singular filament, including points between quadrature nodes.
    normal = np.asarray(coil.normal, dtype=float)
    normal /= np.linalg.norm(normal)
    rel = pts - np.asarray(coil.center_m)
    axial = rel @ normal
    radial = np.linalg.norm(rel - axial[:,None]*normal,axis=1)
    if np.any(np.hypot(radial-coil.radius_m, axial) < 1e-8):
        raise ValueError('point on singular ideal filament')
    u, v = _frame(coil.normal)
    ang = (np.arange(segments) + .5) * (2 * np.pi / segments)
    radial = np.cos(ang)[:, None] * u + np.sin(ang)[:, None] * v
    tangent = -np.sin(ang)[:, None] * u + np.cos(ang)[:, None] * v
    src = np.asarray(coil.center_m)[None, :] + coil.radius_m * radial
    dl = coil.radius_m * (2 * np.pi / segments) * tangent
    b = np.zeros_like(pts)
    # Chunk sources to prevent N * 4096 * 3 temporary allocation blow-ups.
    for start in range(0, segments, 64):
        diff = pts[:, None, :] - src[None, start:start+64, :]
        d = np.linalg.norm(diff, axis=2)
        if np.any(d < 1e-10):
            raise ValueError('point too close to ideal filament; use finite conductor model')
        b += np.sum(np.cross(dl[None, start:start+64, :], diff) / d[:, :, None]**3, axis=1)
    return MU0 * float(current_a) * coil.turns * b / (4 * np.pi)


def on_axis_field(radius_m, axial_offset_m, turns=1, current_a=1):
    r = positive('radius_m', radius_m)
    return MU0 * turns * current_a * r*r / (2 * (r*r + float(axial_offset_m)**2)**1.5)


def coil_bank_basis(coils, points_m, segments=192):
    return np.stack([filament_field(c, points_m, segments=segments).reshape(-1) for c in coils], axis=1)


def field_fit(coils, training_points_m, target_field_t, max_abs_current_a, *, reg=0., validation_points_m=None, validation_target_field_t=None):
    """Constrained vacuum B-field fit, never a plasma-confinement optimizer."""
    if not coils:
        raise ValueError('no coils')
    current = positive('max_abs_current_a', max_abs_current_a)
    reg = positive('reg', reg, allow_zero=True)
    target = np.asarray(target_field_t, float)
    if target.shape != (len(training_points_m), 3) or not np.all(np.isfinite(target)):
        raise ValueError('target requires finite Nx3 values')
    a = coil_bank_basis(coils, training_points_m)
    y = target.ravel()
    row_a = a
    row_y = y
    if reg:
        row_a = np.vstack((a, np.sqrt(reg)*np.eye(len(coils))))
        row_y = np.r_[y, np.zeros(len(coils))]
    result = lsq_linear(row_a, row_y, bounds=(-current, current), tol=1e-11, max_iter=300)
    if not result.success:
        raise RuntimeError(f'optimizer failed: {result.message}')
    currents = result.x
    out = {'currents_a':currents.tolist(), 'training_rms_t':float(np.sqrt(np.mean((a@currents-y)**2))),
           'zero_current_training_rms_t':float(np.sqrt(np.mean(y*y))), 'max_abs_current_a':float(np.max(abs(currents))),
           'current_l2_a':float(np.linalg.norm(currents)), 'model':'ideal-vacuum-thin-filament'}
    if validation_points_m is not None:
        if validation_target_field_t is None:
            raise ValueError('missing withheld validation target')
        b = coil_bank_basis(coils, validation_points_m)
        v = np.asarray(validation_target_field_t, float).reshape(-1)
        if v.size != b.shape[0]:
            raise ValueError('validation target shape')
        out['withheld_rms_t'] = float(np.sqrt(np.mean((b@currents-v)**2)))
    return out


def numerical_divergence(coil, point, h=1e-3, segments=512):
    h=positive('h', h)
    p=np.asarray(point,float)
    if p.shape!=(3,):raise ValueError('point shape')
    probes=[]
    for axis in range(3):
        e=np.eye(3)[axis]*h
        probes.extend([p+e,p-e])
    b=filament_field(coil,np.array(probes),segments=segments)
    return float(sum((b[2*i,i]-b[2*i+1,i])/(2*h) for i in range(3)))
