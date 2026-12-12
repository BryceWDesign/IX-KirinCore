"""Optically thin, uniform-plasma D-T energy-balance SCREEN, not ignition prediction.

Reactivity points are the published NRL Plasma Formulary Maxwellian table (cm3/s)
converted to m3/s. Logarithmic interpolation ONLY within tabulated range.
Alpha deposition and confinement time must be supplied as assumptions.
"""
from dataclasses import dataclass
import math
import numpy as np
from .units import E_CHARGE, KEV_J, MEV_J, MU0, positive, bounded

# NRL Formulary 2023 printed p.45: D-T <sigma v> in cm3/s
_DT_TABLE = ((1.,5.5e-21),(2.,2.6e-19),(5.,1.3e-17),(10.,1.1e-16),(20.,4.2e-16),(50.,8.7e-16))
BREMS_COEFF_SI_EV = 1.69e-38  # optically thin pure hydrogenic bremsstrahlung W m^-3 / (ne ni sqrt[eV])


def dt_reactivity_m3_s(temp_kev):
    t=bounded('temp_kev',temp_kev,1.,50.)
    log_t=np.log([row[0] for row in _DT_TABLE]);log_sv=np.log([row[1] for row in _DT_TABLE])
    return float(np.exp(np.interp(np.log(t),log_t,log_sv))*1e-6)


@dataclass(frozen=True)
class PlasmaAssumptions:
    density_ions_m3: float = 1e20
    ion_temp_kev: float = 10.
    electron_temp_kev: float = 10.
    d_fraction: float = 0.5
    alpha_deposition: float = 0.8
    beta_limit: float = 0.5

    def __post_init__(self):
        positive('density_ions_m3',self.density_ions_m3)
        dt_reactivity_m3_s(self.ion_temp_kev)
        positive('electron_temp_kev',self.electron_temp_kev)
        bounded('d_fraction',self.d_fraction,0.,1.)
        bounded('alpha_deposition',self.alpha_deposition,0.,1.)
        if not 0<self.beta_limit<=1.:raise ValueError('beta_limit must be (0,1]')


def uniform_dt_budget(p: PlasmaAssumptions, *, tau_e_s=None, field_t=None, volume_m3=1., auxiliary_heating_w=0.):
    positive('volume_m3',volume_m3)
    positive('auxiliary_heating_w',auxiliary_heating_w,allow_zero=True)
    if tau_e_s is not None:positive('tau_e_s',tau_e_s)
    if field_t is not None:positive('field_t',field_t)
    n=p.density_ions_m3;td=p.ion_temp_kev;te=p.electron_temp_kev
    r=n*n*p.d_fraction*(1-p.d_fraction)*dt_reactivity_m3_s(td)
    alpha=r*3.5*MEV_J;neutron=r*14.1*MEV_J
    stored=1.5*n*(td+te)*KEV_J
    brem=BREMS_COEFF_SI_EV*n*n*math.sqrt(te*1e3)
    deposited=alpha*p.alpha_deposition
    available=deposited-brem
    minimum_tau=stored/available if available>0 else None
    transport=stored/tau_e_s if tau_e_s is not None else None
    pressure=n*(td+te)*KEV_J
    needed_b=math.sqrt(2*MU0*pressure/p.beta_limit)
    power_balance=None if transport is None else (deposited-brem-transport)*volume_m3+auxiliary_heating_w
    out={'model':'assumed_uniform_DT_zero_D_power_screen',
      'parameters_assumed':{'density_ions_m3':n,'ion_temp_kev':td,'electron_temp_kev':te,
             'alpha_deposition':p.alpha_deposition,'energy_confinement_s':tau_e_s,
             'volume_m3':volume_m3,'auxiliary_heating_w':auxiliary_heating_w},
      'reactivity_m3_s':dt_reactivity_m3_s(td),'reaction_rate_m3_s':r,
      'fusion_power_w':(alpha+neutron)*volume_m3,'neutron_power_w':neutron*volume_m3,
      'alpha_power_w':alpha*volume_m3,'deposited_alpha_power_w':deposited*volume_m3,
      'radiative_loss_w':brem*volume_m3,'stored_thermal_energy_j':stored*volume_m3,
      'transport_loss_w':None if transport is None else transport*volume_m3,
      'minimum_energy_confinement_s_MODEL_ONLY':minimum_tau,
      'magnetic_pressure_screen_t':needed_b,
      'beta_if_field':None if field_t is None else 2*MU0*pressure/field_t**2,
      'alpha_balance_margin_w':None if transport is None else (deposited-brem-transport)*volume_m3,
      'auxiliary_assisted_balance_w':power_balance,
      'physical_fusion_demonstrated':False,'stable_confinement_demonstrated':False,
      'reactor_gain_demonstrated':False}
    return out


def transport_assumption_screen(plasma: PlasmaAssumptions, *, radius_m=.09, length_m=.32,
                 open_area_fraction=.05, diffusivity_m2_s=1., end_suppression=1.):
    """Open-end streaming + absorbing-cylinder cross-field diffusion proxy.

    These coefficients are INPUTS, not inferred from Kirin fields.
    The full kinetic, turbulence, sheath and FRC topology are absent.
    """
    positive('radius_m',radius_m);positive('length_m',length_m)
    bounded('open_area_fraction',open_area_fraction,0.,1.)
    positive('diffusivity_m2_s',diffusivity_m2_s,allow_zero=True)
    positive('end_suppression',end_suppression,allow_zero=True)
    if not (open_area_fraction*end_suppression or diffusivity_m2_s):
        raise ValueError('zero loss terms cannot establish confinement')
    mean_mass=(plasma.d_fraction*2.014+(1-plasma.d_fraction)*3.016)*1.66053906660e-27
    v=math.sqrt(plasma.ion_temp_kev*KEV_J/(2*math.pi*mean_mass))
    # 1-sided particle streaming at both ends; thermal energy escape proxy
    end_rate=(2*open_area_fraction*v*end_suppression/length_m)
    diff_rate=2.404825557695773**2*diffusivity_m2_s/radius_m**2
    tau=1/(end_rate+diff_rate)
    budget=uniform_dt_budget(plasma,tau_e_s=tau)
    req=budget['minimum_energy_confinement_s_MODEL_ONLY']
    return {'assumed_tau_e_s':tau,'end_rate_s_inv':end_rate,'radial_rate_s_inv':diff_rate,
            'required_tau_e_s_idealized':req,
            'tau_fraction_of_requirement':None if req is None else tau/req,
            'transport_parameters_measured':False,
            'confinement_predictive':False,'alpha_budget_positive':budget['alpha_balance_margin_w']>0}


def electrical_gain_screen(*, neutron_power_w, thermal_conversion_fraction, electrical_load_w,
                           exported_heating_w=0.):
    """A conditional plant ledger; does not assert conversion performance."""
    positive('neutron_power_w',neutron_power_w,allow_zero=True)
    bounded('thermal_conversion_fraction',thermal_conversion_fraction,0.,1.)
    positive('electrical_load_w',electrical_load_w,allow_zero=True)
    positive('exported_heating_w',exported_heating_w,allow_zero=True)
    gross=neutron_power_w*thermal_conversion_fraction
    return {'conditional_electric_output_w':gross,
            'known_assumed_load_w':electrical_load_w,
            'conditional_net_w':gross-electrical_load_w,
            'not_included':'blanket tritium breeding, neutronics, auxiliaries, pumps, shielding and availability',
            'net_electricity_proven':False}
