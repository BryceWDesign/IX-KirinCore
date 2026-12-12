"""Falsifiable *local thermal* stability of the uniform 0D D-T screen.

This is NOT magnetic, kinetic, nonlinear MHD, plasma-fueling, or reactor
stability. Uses exactly the published-table-bounded source terms from
burn_dynamics; no new fusion data or extrapolated physics are introduced.
"""
from dataclasses import replace
from math import isfinite

import numpy as np
from scipy.optimize import brentq
from scipy.interpolate import PchipInterpolator

from .burn_dynamics import BurnCase, power_terms
from .fusion import _DT_TABLE, BREMS_COEFF_SI_EV
from .units import MEV_J
from .units import KEV_J


# The NRL table's validated knots, intentionally kept explicit. Refinement
# between them checks the roots; it cannot validate an interpolated rate law.
_RATE_KNOTS = (1.0, 2.0, 5.0, 10.0, 20.0, 50.0)


def thermal_balance(case: BurnCase, temperature_kev: float) -> float:
    """Volumetric source less losses [W/m^3], with auxiliary heating OFF."""
    return power_terms(case, temperature_kev, external_on=False)["net_heating_w_m3"]


def confinement_threshold_s(case: BurnCase, temperature_kev: float):
    """Smallest *prescribed* tau_E for zero/positive net alpha power.

    Returns None if retained alpha power <= radiation, or no usable value.
    A returned tau is a conditional mathematical threshold, not attainable
    confinement predicted from coils, topology or transport physics.
    """
    no_transport = replace(case, energy_confinement_s=1., transport_loss_multiplier=0.)
    sources = power_terms(no_transport, temperature_kev, external_on=False)
    surplus = sources["deposited_alpha_w_m3"]-sources["radiation_w_m3"]
    if surplus <= 0:
        return None
    if case.transport_loss_multiplier == 0:
        return 0.
    return case.transport_loss_multiplier*sources["stored_energy_j_m3"]/surplus


def stationary_points(case: BurnCase, *, points_per_interval: int = 32):
    """Find temperature roots and local feedback signs of 0D power balance.

    Stable here means negative local d(net heating)/dT while *all model
    assumptions stay fixed*. Positive feedback denotes an unstable point.
    Roots on interpolation knots are reported as nondifferentiable/uncertain.
    """
    if type(points_per_interval) is not int or not 8 <= points_per_interval <= 1024:
        raise ValueError("points_per_interval must be an integer in [8,1024]")
    xs=[]
    for a,b in zip(_RATE_KNOTS[:-1],_RATE_KNOTS[1:]):
        xs.extend(np.linspace(a,b,points_per_interval+1)[:-1].tolist())
    xs.append(_RATE_KNOTS[-1])
    roots=[]
    cap=3*case.density_ions_m3*KEV_J
    def add_root(t):
        if any(abs(t-r["temperature_kev"]) <= 1e-6 for r in roots):
            return
        knot = any(abs(t-k)<1e-5 for k in _RATE_KNOTS)
        h=min(.0001*max(1,t),.001)
        if knot:
            slope=None
            state="knot_derivative_undefined"
            timescale=None
        else:
            slope=(thermal_balance(case,t+h)-thermal_balance(case,t-h))/(2*h)
            if not isfinite(slope):
                raise ArithmeticError("nonfinite thermal feedback derivative")
            state="locally_stable" if slope < 0 else "locally_unstable" if slope > 0 else "neutral"
            timescale=abs(cap/slope) if slope != 0 else None
        roots.append({"temperature_kev":float(t),"derivative_w_m3_per_kev":None if slope is None else float(slope),
                      "local_thermal_classification":state,"linear_response_timescale_s_MODEL_ONLY":timescale,
                      "physical_burn_stability_demonstrated":False})
    for a,b in zip(xs[:-1],xs[1:]):
        ya,yb=thermal_balance(case,a),thermal_balance(case,b)
        if ya==0:add_root(a)
        if ya*yb < 0:
            add_root(float(brentq(lambda t:thermal_balance(case,t),a,b,xtol=1e-12)))
    if thermal_balance(case,xs[-1])==0:add_root(xs[-1])
    roots.sort(key=lambda x:x["temperature_kev"])
    return {"temperature_authority_kev":[1.,50.],"equilibria":roots,
            "source_terms_assumed":True,"heating_off":True,"closed_loop_control_modeled":False,
            "plasma_instabilities_modeled":False,"fusion_ignition_demonstrated":False}


def assumption_robustness(case: BurnCase, *, tau_values=(0.5,2.,3.,5.,10.),
                          alpha_values=(0.2,0.5,0.8,1.0), temperature_kev=10.):
    """Full conditional grid; prevents promoting one favorable case to fact."""
    if not tau_values or not alpha_values:
        raise ValueError("nonempty tau and alpha grids required")
    rows=[]
    for tau in tau_values:
        for alpha in alpha_values:
            c=replace(case,energy_confinement_s=float(tau),alpha_deposition_fraction=float(alpha))
            p=thermal_balance(c,temperature_kev)
            rows.append({"assumed_tau_e_s":float(tau),"assumed_alpha_deposition":float(alpha),
                         "net_heating_w_m3":float(p),"model_self_heating":bool(p>0)})
    return {"temperature_kev":float(temperature_kev),"cases":rows,
            "positive_cases":sum(r["model_self_heating"] for r in rows),"total_cases":len(rows),
            "robust_positive_across_stated_assumptions":all(r["model_self_heating"] for r in rows),
            "assumptions_not_measured":True,"stable_confinement_demonstrated":False,
            "fusion_ignition_demonstrated":False}


def interpolation_sensitivity(case: BurnCase):
    """Compare TWO interpolants of the SAME six NRL tabulated reaction rates.

    The PCHIP log-log alternative is NOT a new experimental data source;
    agreement of sign indicates the local result is not just one interpolation
    recipe. Both options retain the strong fixed-input 0D assumptions.
    """
    x,y=zip(*_DT_TABLE)
    pchip=PchipInterpolator(np.log(x),np.log(y))
    n=case.density_ions_m3;f=case.deuterium_fraction
    def pchip_power(t):
        rate=n*n*f*(1-f)*float(np.exp(pchip(np.log(t))))*1e-6
        deposited=rate*3.5*MEV_J*case.alpha_deposition_fraction
        radiation=BREMS_COEFF_SI_EV*n*n*np.sqrt(t*1e3)
        stored=3*n*t*KEV_J
        return deposited-radiation-stored*case.transport_loss_multiplier/case.energy_confinement_s
    roots=[]
    for a,b in zip(_RATE_KNOTS[:-1],_RATE_KNOTS[1:]):
        # Dense sampling is needed because roots can occur inside one NRL knot interval.
        cuts=np.linspace(a,b,129)
        for left,right in zip(cuts[:-1],cuts[1:]):
            if pchip_power(left)*pchip_power(right)<0:
                root=float(brentq(pchip_power,left,right,xtol=1e-12))
                h=min(1e-4*root,.001)
                slope=(pchip_power(root+h)-pchip_power(root-h))/(2*h)
                if not any(abs(root-r['temperature_kev'])<1e-6 for r in roots):
                    roots.append({'temperature_kev':root,'slope_w_m3_per_kev':float(slope),
                     'local_thermal_classification':'locally_unstable' if slope>0 else 'locally_stable' if slope<0 else 'neutral'})
    return {'method':'log-log shape preserving PCHIP interpolation of same NRL six values',
            'temperature_authority_kev':[1.,50.],
            'roots':sorted(roots,key=lambda r:r['temperature_kev']),
            'independent_reactivity_measurements':False,
            'fusion_ignition_demonstrated':False}


def same_instantaneous_heating_alternative(case: BurnCase, alternate_tau_e_s: float,
                                          *, temperature_kev=10.):
    """Exhibit ambiguity: tau_E and alpha retention can offset each other.

    Equality of ONE model power sample is not identifiability of the unknown
    parameters or reproducibility of full time-dependent plasma behavior.
    """
    alternative=replace(case,energy_confinement_s=float(alternate_tau_e_s),
                        alpha_deposition_fraction=1.)
    terms=power_terms(alternative,temperature_kev,external_on=False)
    alpha_full=terms['alpha_source_w_m3']
    if alpha_full<=0:
        return {'matched_alternative_exists':False,'reason':'no modeled fusion alpha source'}
    desired=thermal_balance(case,temperature_kev)
    required=(desired+terms['radiation_w_m3']+terms['transport_w_m3'])/alpha_full
    if not 0<=required<=1:
        return {'matched_alternative_exists':False, 'reason':'required alpha retention exceeds [0,1]'}
    matched=replace(alternative,alpha_deposition_fraction=float(required))
    return {'matched_alternative_exists':True,'temperature_kev':float(temperature_kev),
        'baseline_assumed_tau_e_s':case.energy_confinement_s,
        'baseline_assumed_alpha_deposition':case.alpha_deposition_fraction,
        'alternative_assumed_tau_e_s':float(alternate_tau_e_s),
        'alternative_assumed_alpha_deposition':float(required),
        'single_sample_heating_difference_w_m3':thermal_balance(matched,temperature_kev)-desired,
        'one_instant_of_power_does_not_identify_tau_or_alpha':True,
        'physical_fusion_demonstrated':False}
