"""Closed-box fuel depletion and He-4 ash in an *assumed* uniform D-T plasma.

This is an intentionally minimal extension of the 0D thermal equation. The
plasma remains homogeneous, with Te=Ti=T_He, constant assumed energy
confinement and alpha deposition. No fueling, pumping, neutral transport,
kinetic or MHD predictions. Helium-4 stays in the plasma as ash. The
model must NEVER be read as evidence of physical fusion or an attainable
operating state.
"""
from dataclasses import dataclass
import math
import numpy as np
from scipy.integrate import solve_ivp

from .burn_dynamics import BurnCase
from .fusion import dt_reactivity_m3_s, BREMS_COEFF_SI_EV
from .units import KEV_J, MEV_J


def depleted_power_terms(case: BurnCase, temperature_kev: float, helium_density_m3: float):
    """D-T source and optically-thin free-free (Z_eff) loss W/m3.

    Mass inventory: nD=nD0-h, nT=nT0-h, nHe=h. Electron density stays
    nD0+nT0 by neutrality when D + T -> He-4. Trace impurities absent.
    """
    n0=case.density_ions_m3
    nd0=n0*case.deuterium_fraction
    nt0=n0*(1-case.deuterium_fraction)
    h=float(helium_density_m3)
    if not math.isfinite(h) or not 0 <= h <= min(nd0,nt0):
        raise ValueError('ash density must be finite and physically attainable')
    t=float(temperature_kev)
    if not math.isfinite(t) or not 1<=t<=50:
        raise ValueError('temperature outside published D-T table')
    nd=max(0,nd0-h);nt=max(0,nt0-h)
    ions=nd+nt+h
    ne=nd+nt+2*h
    rate=nd*nt*dt_reactivity_m3_s(t)
    stored=1.5*(ne+ions)*KEV_J*t
    radiation=BREMS_COEFF_SI_EV*ne*(nd+nt+4*h)*math.sqrt(t*1e3)
    alpha=rate*3.5*MEV_J*case.alpha_deposition_fraction
    transport=stored*case.transport_loss_multiplier/case.energy_confinement_s
    return {'reaction_rate_m3_s':rate,'deuterium_density_m3':nd,'tritium_density_m3':nt,
            'helium_ash_density_m3':h,'electron_density_m3':ne,'ion_density_m3':ions,
            'thermal_energy_j_m3':stored,'alpha_deposited_w_m3':alpha,
            'bremsstrahlung_w_m3':radiation,'transport_w_m3':transport,
            'net_heating_w_m3':alpha-radiation-transport,
            'charge_balance_proxy_m3':nd+nt+2*h,
            'cumulative_emitted_neutrons_m3':h,
            'initial_nucleon_inventory_proxy_m3':2*nd0+3*nt0,
            'nucleon_inventory_including_neutrons_m3':2*nd+3*nt+4*h+h,
            'effective_charge_zeff':(nd+nt+4*h)/ne}


def evolve_closed_box(case: BurnCase, *, samples=101):
    """Couple temperature and fuel burnup; reject out-of-table temperatures."""
    if type(samples) is not int or not 3<=samples<=5001:
        raise ValueError('samples must be an integer in [3,5001]')
    if case.auxiliary_heating_w_m3 != 0:
        raise ValueError("closed-box model has no auxiliary heating; supply zero")
    initial=case.density_ions_m3
    def rhs(_t,y):
        t,h=y
        term=depleted_power_terms(case,float(np.clip(t,1,50)),float(np.clip(h,0,min(initial*case.deuterium_fraction,initial*(1-case.deuterium_fraction)))))
        reaction=term['reaction_rate_m3_s']
        # U(T,h) = (3/2)(2n_initial-h) T [keV J]. When one D and
        # one T react, one thermal He replaces two thermal fuel ions.
        # Thus dU/dt includes the shrinking thermal particle count.
        cap=1.5*KEV_J*(2*initial-h)
        dtdt=(term['net_heating_w_m3']+1.5*KEV_J*t*reaction)/cap
        return [dtdt,reaction]
    def low(_t,y):return float(y[0])-1
    def high(_t,y):return 50-float(y[0])
    low.terminal=True;high.terminal=True
    low.direction=-1;high.direction=-1
    result=solve_ivp(rhs,(0,case.duration_s),[case.initial_temperature_keV,0.],
          events=[low,high],rtol=1e-8,atol=[1e-9,max(1e5,initial*1e-10)],
          max_step=min(.05,case.duration_s/100.),dense_output=True)
    if not result.success:
        raise RuntimeError(result.message)
    t_final=float(result.t[-1]);temp=float(result.y[0,-1]);ash=float(result.y[1,-1])
    terminal='left_reactivity_range_low' if len(result.t_events[0]) else 'left_reactivity_range_high' if len(result.t_events[1]) else 'duration_reached'
    terms=depleted_power_terms(case,float(np.clip(temp,1,50)),ash)
    path_times=np.linspace(0,t_final,samples)
    path=result.sol(path_times)
    sampled_power=np.array([depleted_power_terms(case,float(np.clip(tt,1,50)),float(np.clip(hh,0,min(initial*case.deuterium_fraction,initial*(1-case.deuterium_fraction)))))['net_heating_w_m3']
              for tt,hh in zip(path[0],path[1])])
    integrated_power=float(np.sum((sampled_power[1:]+sampled_power[:-1])*.5*np.diff(path_times)))
    initial_U=depleted_power_terms(case,case.initial_temperature_keV,0.)['thermal_energy_j_m3']
    delta_U=terms['thermal_energy_j_m3']-initial_U
    energy_residual=integrated_power-delta_U
    return {'assumptions':vars(case).copy(),'assumes_no_external_heating':True,
            'integrated_net_heating_j_m3':integrated_power,
            'thermal_energy_change_j_m3':delta_U,
            'numerical_energy_balance_residual_j_m3':energy_residual,
            'trajectory':{'time_s':path_times.tolist(),
                         'temperature_keV':path[0].tolist(),
                         'helium_ash_density_m3':path[1].tolist()},
            'ash_exhaust_modeled':False,'fuel_replenishment_modeled':False,
            'time_s':t_final,'end_temperature_keV':temp,'end_ash_density_m3':ash,
            'initial_deuterium_density_m3':initial*case.deuterium_fraction,
            'fuel_consumed_fraction_of_initial_deuterium':ash/(initial*case.deuterium_fraction) if case.deuterium_fraction else 0.,
            'end_terms':terms,'stop_reason':terminal,'reaction_modeled_not_measured':True,
            'stable_confinement_demonstrated':False,'physical_fusion_ignition_demonstrated':False}
