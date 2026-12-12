"""Manufactured divergence-free axisymmetric toroidal reference field.

This is a mathematical topology counterexample, NOT fields produced by Kirin
coils, a plasma equilibrium, FRC, stability calculation or confinement proof.
B = (1/R) grad(psi) x e_phi + F/R e_phi, where
psi = K * ((R-R0)^2 + Z^2) / 2 and F = R0 * B0.
A nonzero poloidal component requires supporting current sources which this
module neither computes nor attributes to any physical device.
"""
from dataclasses import dataclass
import math
import numpy as np
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class ToroidalReference:
    major_radius_m: float = 1.2
    minor_radius_m: float = 0.25
    toroidal_axis_t: float = 1.0
    poloidal_edge_t: float = 0.04

    def __post_init__(self):
        values = (self.major_radius_m, self.minor_radius_m,
                  self.toroidal_axis_t, self.poloidal_edge_t)
        if any(isinstance(v, bool) or not math.isfinite(v) for v in values):
            raise ValueError('all reference parameters must be finite')
        if (self.major_radius_m <= self.minor_radius_m > 0 or
                self.minor_radius_m <= 0 or self.toroidal_axis_t <= 0 or
                self.poloidal_edge_t < 0):
            raise ValueError('invalid toroidal domain or field parameters')

    @property
    def k(self):
        return self.poloidal_edge_t * self.major_radius_m / self.minor_radius_m

    @property
    def f(self):
        return self.toroidal_axis_t * self.major_radius_m

    def _rz(self, xyz):
        p = np.asarray(xyz, float)
        if p.shape[-1] != 3 or not np.all(np.isfinite(p)):
            raise ValueError('points require finite xyz coordinates')
        r = np.hypot(p[..., 0], p[..., 1])
        if np.any(r <= 1e-10):
            raise ValueError('toroidal reference excludes symmetry axis')
        return p, r, p[..., 2]

    def flux(self, xyz):
        _, r, z = self._rz(xyz)
        return 0.5 * self.k * ((r - self.major_radius_m)**2 + z**2)

    def field(self, xyz):
        p, r, z = self._rz(xyz)
        erx, ery = p[..., 0] / r, p[..., 1] / r
        # B_R = - (1/R) partial_Z psi; B_Z = (1/R) partial_R psi.
        br = -self.k * z / r
        bz = self.k * (r - self.major_radius_m) / r
        bphi = self.f / r
        return np.stack((br*erx - bphi*ery,
                         br*ery + bphi*erx, bz), axis=-1)

    def exact_rotational_transform(self, flux_surface_radius_m):
        s = float(flux_surface_radius_m)
        if not math.isfinite(s) or not 0 < s < self.minor_radius_m:
            raise ValueError('flux surface must lie strictly inside minor radius')
        # Integrate 1/(R0+s*cos(theta)) over a poloidal circuit.
        return self.k * math.sqrt(self.major_radius_m**2 - s**2) / self.f

    def trace(self, flux_surface_radius_m, *, toroidal_turns=24, samples_per_turn=48):
        s = float(flux_surface_radius_m)
        exact = self.exact_rotational_transform(s)
        if type(toroidal_turns) is not int or not 1 <= toroidal_turns <= 128:
            raise ValueError('toroidal turns outside tested bounds')
        if type(samples_per_turn) is not int or not 12 <= samples_per_turn <= 1000:
            raise ValueError('samples per turn outside tested bounds')
        angles = np.linspace(0., 2*math.pi*toroidal_turns, toroidal_turns*samples_per_turn+1)
        def rhs(phi, y):
            return [self.k * (self.major_radius_m + s * math.cos(y[0])) / self.f]
        sol = solve_ivp(rhs, (angles[0], angles[-1]), [0.], t_eval=angles,
                        rtol=1e-11, atol=1e-12, method='DOP853')
        if not sol.success:
            raise RuntimeError('fieldline reference integration failed')
        theta = sol.y[0]
        r = self.major_radius_m + s*np.cos(theta)
        z = s*np.sin(theta)
        pts = np.stack((r*np.cos(angles), r*np.sin(angles), z), axis=1)
        psi = self.flux(pts)
        return {'surface_radius_m':s,'toroidal_turns':toroidal_turns,
                'rotational_transform_analytic':float(exact),
                'rotational_transform_trace':float(theta[-1] / angles[-1]),
                'max_flux_drift_wb_per_radian':float(np.max(np.abs(psi-psi[0]))),
                'min_major_cylindrical_radius_m':float(r.min()),
                'max_major_cylindrical_radius_m':float(r.max()),
                'mathematical_nested_flux_surface':True,
                'physical_coil_source_verified':False,
                'self_consistent_plasma_equilibrium':False,
                'stable_finite_length_confinement':False,
                'fusion_ignition_demonstrated':False}


def numerical_cartesian_divergence(field, point, step_m=2e-5):
    """Independent central-difference check; field uses no finite differences."""
    p = np.asarray(point, float)
    if p.shape != (3,) or not np.all(np.isfinite(p)) or not 0 < step_m < 0.01:
        raise ValueError('invalid finite difference point/step')
    result = 0.
    for i in range(3):
        offset = np.eye(3)[i] * step_m
        result += (field(p+offset)[i]-field(p-offset)[i])/(2*step_m)
    return float(result)



def numerical_lorentz_force_without_pressure(field, point, step_m=2e-5):
    """Compute (curl B / mu0) cross B, with NO compensating pressure gradient.

    A nonzero result is an equilibrium counterexample, not a plasma prediction.
    """
    from .units import MU0
    p=np.asarray(point,float)
    if p.shape!=(3,) or not np.all(np.isfinite(p)) or not 0<step_m<0.01:
        raise ValueError('invalid force evaluation location')
    gradient=np.empty((3,3))  # gradient[i,j] = d B_i / d x_j
    for j in range(3):
        e=np.eye(3)[j]*step_m
        gradient[:,j]=(field(p+e)-field(p-e))/(2*step_m)
    curl=np.array([gradient[2,1]-gradient[1,2],
                   gradient[0,2]-gradient[2,0],
                   gradient[1,0]-gradient[0,1]])
    return np.cross(curl/MU0,field(p))


def reference_campaign():
    case = ToroidalReference()
    samples=[case.trace(s) for s in (0.05, 0.10, 0.18)]
    zero = ToroidalReference(poloidal_edge_t=0.)
    pure_toroidal = zero.trace(0.1)
    return {'equilibrium_assumed':False,'coil_generated_field':False,
            'math_divergence_t_per_m':numerical_cartesian_divergence(case.field,[1.3,.2,.09]),
            'unbalanced_lorentz_force_n_m3':float(np.linalg.norm(numerical_lorentz_force_without_pressure(case.field,[1.3,.2,.09]))),
            'surfaces':samples,
            'pure_toroidal_control':pure_toroidal,
            'physical_fusion_gate_passed':False,
            'interpretation':'Prescribed nested toroidal flux surfaces, not a realizable coil/plasma design.'}
