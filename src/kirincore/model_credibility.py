"""Independent analytic model cross-checks for the IX-KirinCore research platform.

All outputs are mathematical/synthetic. No field, confinement, reaction or ignition
is claimed to have been measured. Empirical scalings are NOT predictions unless
calibrated for the actual plasma configuration.

References:
Bosch & Hale, Nuclear Fusion 32 (1992) 611, Table VII, D-T reactivity.
Grad-Shafranov axisymmetric force balance and Solov'ev exact polynomial family.
"""
from dataclasses import dataclass
import math
import numpy as np
from scipy.optimize import brentq
from .fusion import dt_reactivity_m3_s, BREMS_COEFF_SI_EV
from .units import KEV_J, MEV_J, MU0
from .toroidal_reference import ToroidalReference

# Published fit constants are factual numerical coefficients, not imported code.
_DT_C = (1.17302e-9, 1.51361e-2, 7.51886e-2, 4.60643e-3,
         1.35000e-2, -1.06750e-4, 1.36600e-5)
_DT_BG_SQRT_KEV = 34.3827
_DT_REDUCED_REST_ENERGY_KEV = 1124656.0
_BH_DOMAIN = (0.2, 100.0)


def bosch_hale_dt_m3_s(temperature_kev: float) -> float:
    """Maxwellian D-T reactivity, Bosch-Hale Table VII, 0.2 <= T <= 100 keV.

    Formula returns cm^3/s before multiplying by 1e-6. No extrapolation.
    """
    if isinstance(temperature_kev, bool):
        raise ValueError('temperature must be finite numerical keV')
    t=float(temperature_kev)
    if not math.isfinite(t) or not _BH_DOMAIN[0] <= t <= _BH_DOMAIN[1]:
        raise ValueError('Bosch-Hale D-T fit authority is 0.2 through 100 keV')
    c1,c2,c3,c4,c5,c6,c7=_DT_C
    numerator=t*(c2+t*(c4+t*c6))
    denominator=1.0+t*(c3+t*(c5+t*c7))
    theta=t/(1.0-numerator/denominator)
    if theta <= 0 or not math.isfinite(theta):
        raise ArithmeticError('non-physical Bosch-Hale theta')
    xi=(_DT_BG_SQRT_KEV**2/(4.0*theta))**(1.0/3.0)
    return float(c1*theta*math.sqrt(xi/(_DT_REDUCED_REST_ENERGY_KEV*t**3))*math.exp(-3*xi)*1e-6)


def burn_terms_bosch_hale(temperature_kev: float, *, density_ions_m3: float=1e20,
                          tau_reference_s: float=5.0,
                          alpha_deposition: float=0.8,
                          power_scaling_exponent: float=0.0,
                          reference_temperature_kev: float=10.0) -> dict:
    """Conditional homogeneous 0D heating, T_i=T_e, 50/50 D/T, no fueling.

    If exponent > 0, tau_E(T)=tau_ref*(P_alpha,dep(T)/P_alpha,dep(Tref))**-exponent.
    Normalization and use of alpha deposition as the scaling's power argument are
    explicitly arbitrary; this is a sensitivity test, NOT an ISS04 prediction.
    """
    t=float(temperature_kev)
    ref=float(reference_temperature_kev)
    sv=bosch_hale_dt_m3_s(t)
    sv_ref=bosch_hale_dt_m3_s(ref)
    n=float(density_ions_m3)
    tau=float(tau_reference_s)
    alpha=float(alpha_deposition)
    exponent=float(power_scaling_exponent)
    if not all(map(math.isfinite,(n,tau,alpha,exponent))) or n<=0 or tau<=0 or not 0<=alpha<=1 or not 0<=exponent<=1:
        raise ValueError('invalid 0D assumptions')
    if exponent and not alpha:
        raise ValueError('power-dependent confinement is undefined at zero retained alpha power')
    alpha_w=n*n*0.25*sv*3.5*MEV_J*alpha
    alpha_ref=n*n*0.25*sv_ref*3.5*MEV_J*alpha
    effective_tau=tau*(alpha_w/alpha_ref)**(-exponent) if exponent else tau
    stored=3*n*t*KEV_J
    brem=BREMS_COEFF_SI_EV*n*n*math.sqrt(t*1e3)
    transport=stored/effective_tau
    return {'temperature_kev':t,'deposited_alpha_w_m3':alpha_w,
            'radiation_w_m3':brem,'transport_w_m3':transport,
            'stored_energy_j_m3':stored,'assumed_tau_e_s':effective_tau,
            'net_heating_w_m3':alpha_w-brem-transport,
            'bosch_hale_reactivity_m3_s':sv,
            'physical_ignition_demonstrated':False,
            'confinement_calibrated':False}


def temperature_balance_roots(*, tau_reference_s: float=5.0, alpha_deposition: float=0.8,
                              power_scaling_exponent: float=0.0,
                              density_ions_m3: float=1e20,
                              reference_temperature_kev: float=10.0) -> list[dict]:
    """Scan full D-T fit authority, classify ONLY 0D local thermal feedback."""
    params=dict(tau_reference_s=tau_reference_s, alpha_deposition=alpha_deposition,
                power_scaling_exponent=power_scaling_exponent,
                density_ions_m3=density_ions_m3,
                reference_temperature_kev=reference_temperature_kev)
    def balance(t): return burn_terms_bosch_hale(t,**params)['net_heating_w_m3']
    ts=np.geomspace(*_BH_DOMAIN,800)
    roots=[]
    for a,b in zip(ts[:-1],ts[1:]):
        if balance(a)*balance(b)<0:
            root=float(brentq(balance,a,b,xtol=1e-12))
            h=min(root*1e-4,0.002)
            slope=(balance(root+h)-balance(root-h))/(2*h)
            roots.append({'temperature_kev':root,'derivative_w_m3_per_kev':float(slope),
                          'classification':'locally_stable_in_0D_model' if slope<0 else 'locally_unstable_in_0D_model' if slope>0 else 'neutral',
                          'measured':False,'plasma_confined':False})
    return roots


@dataclass(frozen=True)
class SolovevReference:
    """Exact axisymmetric, static ideal-MHD toroidal equilibrium family.

    psi=a*(R^2-R0^2)^2 + b*R^2*Z^2, F=B0*R0 constant, and
    p'(psi)=-(8*a+2*b)/mu0. Solves GS exactly for an idealized domain.
    No coil optimization, 3D stability, scrape-off layer or neutron physics.
    """
    major_radius_m: float=1.2
    toroidal_axis_t: float=1.0
    a_flux_wb_m4: float=0.02
    b_flux_wb_m4: float=0.03

    def __post_init__(self):
        vals=(self.major_radius_m,self.toroidal_axis_t,self.a_flux_wb_m4,self.b_flux_wb_m4)
        if not all(math.isfinite(v) and v>0 for v in vals):
            raise ValueError('strictly positive finite Solovev parameters required')

    def psi(self, r, z):
        self._check_rz(r,z)
        return self.a_flux_wb_m4*(r*r-self.major_radius_m**2)**2 + self.b_flux_wb_m4*r*r*z*z

    @staticmethod
    def _check_rz(r,z):
        if not all(math.isfinite(float(v)) for v in (r,z)) or r<=0:
            raise ValueError('finite R>0 and Z required')

    def grad_psi(self,r,z):
        self._check_rz(r,z)
        a,b,r0=self.a_flux_wb_m4,self.b_flux_wb_m4,self.major_radius_m
        return np.array([4*a*r*(r*r-r0*r0)+2*b*r*z*z,2*b*r*r*z])

    def field_cylindrical(self,r,z):
        self._check_rz(r,z)
        dr,dz=self.grad_psi(r,z)
        return np.array([-dz/r,self.toroidal_axis_t*self.major_radius_m/r,dr/r])

    @property
    def pressure_prime_pa_per_wb(self):
        return -(8*self.a_flux_wb_m4+2*self.b_flux_wb_m4)/MU0

    def grad_shafranov_residual(self,r,z):
        """Delta*psi + mu0 R^2 p'(psi) + F F'(psi). F'=0."""
        self._check_rz(r,z)
        return (8*self.a_flux_wb_m4+2*self.b_flux_wb_m4)*r*r + MU0*r*r*self.pressure_prime_pa_per_wb

    def lorentz_force_cylindrical(self,r,z):
        """Ampere's law analytic J_phi from Delta*psi, cross B."""
        b=self.field_cylindrical(r,z)
        jphi=-(8*self.a_flux_wb_m4+2*self.b_flux_wb_m4)*r/MU0
        # ephi x er = -ez; ephi x ez = er
        return np.array([jphi*b[2], -jphi*b[0]])

    def pressure_force_cylindrical(self,r,z):
        return self.pressure_prime_pa_per_wb*self.grad_psi(r,z)

    def closed_surface_bounds(self,outer_midplane_offset_m=.12):
        """Analytic inner/outer R roots of a constant-psi closed poloidal contour."""
        s=float(outer_midplane_offset_m)
        if not math.isfinite(s) or not 0<s<self.major_radius_m:
            raise ValueError('invalid contour offset')
        psi0=self.psi(self.major_radius_m+s,0.)
        width=math.sqrt(psi0/self.a_flux_wb_m4)
        if width>=self.major_radius_m**2:
            raise ValueError('contour intersects excluded symmetry axis')
        return {'psi_wb_per_radian':psi0,
                'inner_radius_m':math.sqrt(self.major_radius_m**2-width),
                'outer_radius_m':math.sqrt(self.major_radius_m**2+width),
                'closed_polodial_contour_mathematically':True,
                'coil_source_verified':False,
                'plasma_stability_demonstrated':False}


def manufactured_field_not_equilibrium():
    """Same-psi contour has different required p' at different R, F constant."""
    t=ToroidalReference()
    s=.1
    samples=[]
    for theta in (0.,math.pi/2,math.pi):
        r=t.major_radius_m+s*math.cos(theta)
        # Exact Delta*psi for psi = k[(R-R0)^2+Z^2]/2.
        dstar=t.k*(1+t.major_radius_m/r)
        inferred_pprime=-dstar/(MU0*r*r)
        samples.append({'r_m':r,'psi_wb_per_radian':.5*t.k*s*s,
                        'inferred_pprime_pa_per_wb_if_F_constant':inferred_pprime})
    return {'samples':samples,
            'same_psi_requires_different_pressure_gradients':True,
            'is_solved_equilibrium':False}


def credibility_campaign():
    roots_fixed=temperature_balance_roots()
    roots_scaled=temperature_balance_roots(power_scaling_exponent=0.6)
    sol=SolovevReference()
    points=[(1.09,-.08),(1.19,.06),(1.32,.09)]
    residuals=[]
    for r,z in points:
        residuals.append({'r_m':r,'z_m':z,
          'GS_residual_wb_m2':sol.grad_shafranov_residual(r,z),
          'force_residual_n_m3':float(np.linalg.norm(sol.lorentz_force_cylindrical(r,z)-sol.pressure_force_cylindrical(r,z)))})
    comparisons=[]
    for t in [1.,2.,5.,7.,10.,15.,20.,30.,40.,50.]:
        nrl=dt_reactivity_m3_s(t)
        bh=bosch_hale_dt_m3_s(t)
        comparisons.append({'temperature_kev':t,'NRL_6_knot_m3_s':nrl,'BH_m3_s':bh,
                            'NRL_relative_difference_percent':100*(nrl/bh-1)})
    return {'model_authority_keV':[.2,100.],
            'reactivity_reference':'Bosch-Hale 1992 Table VII D-T Maxwellian fit',
            'original_NRL_table_still_default_in_legacy_models':True,
            'reactivity_comparison':comparisons,
            'fixed_5s_confinement_assumed_roots':roots_fixed,
            'toy_power_degraded_tau_roots':roots_scaled,
            'toy_tau_scaling':'tau_E(T)=5s*[P_alpha_deposited(T)/P_alpha_deposited(10keV)]^-0.6; illustrative normalization, NOT ISS04 prediction',
            'manufactured_field_inconsistency':manufactured_field_not_equilibrium(),
            'Solovev_force_balanced_idealized_reference':{'points':residuals,'closed_contour':sol.closed_surface_bounds()},
            'physical_fusion_ignition_demonstrated':False,
            'stable_physical_confinement_demonstrated':False,
            'validated_external_coils_for_Solovev':False,
            'confinement_from_geometry_computed':False}
