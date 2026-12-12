"""Independent lumped D-T temperature evolution, NOT self-consistent plasma confinement.

Fixed density, isotropic equal electron/ion temperature, prescribed tau_E, constant
alpha-deposition fraction, pure hydrogenic optically thin bremsstrahlung.  These
are strong and falsifiable assumptions, *not* determined by Kirin's coils.
Numerical claims are confined to the NRL reactivity table's 1--50 keV interval.
"""
from dataclasses import dataclass
import math
import numpy as np
from scipy.integrate import solve_ivp
from .fusion import dt_reactivity_m3_s, BREMS_COEFF_SI_EV
from .units import KEV_J, MEV_J


@dataclass(frozen=True)
class BurnCase:
    density_ions_m3: float = 1e20
    initial_temperature_keV: float = 10.0
    energy_confinement_s: float = 5.0
    alpha_deposition_fraction: float = 0.8
    deuterium_fraction: float = 0.5
    auxiliary_heating_w_m3: float = 0.0
    heating_switch_off_s: float = 0.0
    transport_loss_multiplier: float = 1.0
    duration_s: float = 10.0

    def __post_init__(self):
        for name in ('density_ions_m3','energy_confinement_s','duration_s'):
            v=getattr(self,name)
            if not isinstance(v,(int,float)) or not math.isfinite(v) or v<=0:raise ValueError(name+' must be positive finite')
        for name in ('alpha_deposition_fraction','deuterium_fraction'):
            v=getattr(self,name)
            if not isinstance(v,(int,float)) or not math.isfinite(v) or not 0<=v<=1:raise ValueError(name+' must lie within [0,1]')
        if not math.isfinite(self.initial_temperature_keV) or not 1<=self.initial_temperature_keV<=50:raise ValueError('initial T outside published 1--50 keV table')
        for name in ('auxiliary_heating_w_m3','heating_switch_off_s','transport_loss_multiplier'):
            v=getattr(self,name)
            if not isinstance(v,(int,float)) or not math.isfinite(v) or v<0:raise ValueError(name+' must be nonnegative finite')


def power_terms(case: BurnCase, temperature_keV: float, *, external_on: bool):
    """Volumetric W/m^3.  Reject extrapolation of reactivity values."""
    t=float(temperature_keV)
    if not 1<=t<=50:raise ValueError('plasma temperature outside 1--50 keV reactivity authority')
    n=case.density_ions_m3
    rx=n*n*case.deuterium_fraction*(1-case.deuterium_fraction)*dt_reactivity_m3_s(t)
    alpha_source=rx*3.5*MEV_J
    neutron_source=rx*14.1*MEV_J
    stored=3*n*t*KEV_J # electrons + ions, both same density and temperature
    radiation=BREMS_COEFF_SI_EV*n*n*math.sqrt(t*1e3)
    transport=case.transport_loss_multiplier*stored/case.energy_confinement_s
    external=case.auxiliary_heating_w_m3 if external_on else 0.0
    net=case.alpha_deposition_fraction*alpha_source+external-radiation-transport
    return {'alpha_source_w_m3':alpha_source,'neutron_source_w_m3':neutron_source,
            'deposited_alpha_w_m3':case.alpha_deposition_fraction*alpha_source,
            'radiation_w_m3':radiation,'transport_w_m3':transport,'external_w_m3':external,
            'net_heating_w_m3':net,'stored_energy_j_m3':stored}


def evolve_burn(case: BurnCase, *, samples=101):
    """Numerically integrate with hard boundaries on T, and split at heating cutoff.

    Returns conditional modeled temperatures and unambiguous limitation flags.
    No machine geometry, alpha kinetics, fuel depletion or independent data.
    """
    if type(samples) is not int or not 3<=samples<=5001:raise ValueError('samples out of range')
    heat_cap=3*case.density_ions_m3*KEV_J
    times=[0.0];temps=[float(case.initial_temperature_keV)]
    cutoff=min(case.heating_switch_off_s,case.duration_s)
    spans=[]
    if cutoff>0:spans.append((0.,cutoff,True))
    if cutoff<case.duration_s:spans.append((cutoff,case.duration_s,False))
    if cutoff==case.duration_s:spans=[(0.,case.duration_s,True)]
    stopped='duration_reached'
    # The table source is never evaluated outside its valid range. Termination at
    # 1/50 keV is a model-authority stop, not a physical prediction.
    def stop_low(_t, y):return float(y[0])-1.0
    def stop_high(_t,y):return 50.0-float(y[0])
    stop_low.terminal=True;stop_high.terminal=True
    stop_low.direction=-1;stop_high.direction=-1
    for t0,t1,on in spans:
        if t1<=t0:continue
        def rhs(_t,y):
            temp=float(np.clip(y[0],1.,50.))
            return [power_terms(case,temp,external_on=on)['net_heating_w_m3']/heat_cap]
        s=solve_ivp(rhs,(t0,t1),[temps[-1]],rtol=2e-8,atol=1e-9,max_step=min(.05,(t1-t0)/50),events=[stop_low,stop_high],dense_output=True)
        if not s.success:raise RuntimeError('numerical integration failed: '+s.message)
        sample_t=np.linspace(t0,float(s.t[-1]),max(3,round(samples*(s.t[-1]-t0)/case.duration_s)))
        times.extend(sample_t[1:].tolist());temps.extend(s.sol(sample_t)[0][1:].tolist())
        if s.status==1:
            stopped='left_reactivity_range_low' if len(s.t_events[0]) else 'left_reactivity_range_high'
            break
    final_t=float(temps[-1]); on=bool(cutoff>=case.duration_s and case.heating_switch_off_s>0)
    terms=power_terms(case,min(50.,max(1.,final_t)),external_on=on)
    return {'assumptions':vars(case).copy(),'time_s':times,'temperature_keV':temps,
            'end_temperature_keV':final_t,'min_temperature_keV':float(min(temps)),
            'max_temperature_keV':float(max(temps)),'stop_reason':stopped,
            'end_power_terms_w_m3':terms,
            'conditional_temperature_trajectory_only':True,
            'energy_confinement_measured':False,'alpha_retention_measured':False,
            'physical_fusion_ignition_demonstrated':False}
