"""Local sensitivity / distinguishability of assumed zero-dimensional burn parameters.

Checks whether two *hypothetical* unknowns are mathematically distinguishable
from hypothetical net-heating observations. Does not identify actual parameters
or substitute for measured confinement/alpha diagnostics or full plasma physics.
"""
from dataclasses import replace
import math
import numpy as np
from .burn_dynamics import BurnCase,power_terms


def burn_parameter_observability(case: BurnCase, temperatures_kev=(10.,), *, relative_error_floor=1e-3):
    """Jacobian of net power wrt log(tau_E), log(alpha deposition).

    Columns use dimensionless relative parameter changes. Measurements are
    scaled by declared absolute net-power uncertainty floor in W/m³, NOT a
    fitted covariance nor a calibrated instrument uncertainty.
    """
    if not isinstance(temperatures_kev,(tuple,list)) or not 1<=len(temperatures_kev)<=256:
        raise ValueError('1..256 temperature points required')
    if not isinstance(relative_error_floor,(float,int)) or not math.isfinite(relative_error_floor) or relative_error_floor<=0:
        raise ValueError('invalid numerical scaling floor')
    ts=[];rows=[];power=[]
    for v in temperatures_kev:
        if not isinstance(v,(int,float)) or not math.isfinite(v) or not 1<=v<=50:
            raise ValueError('temperatures must be within the NRL reactivity authority')
        t=float(v);terms=power_terms(case,t,external_on=False)
        # analytic partial derivatives of Pnet(T) wrt log parameters:
        # alpha: + alpha * (full alpha source)
        # tau:   + stored * loss_mult / tau
        jac=[terms['transport_w_m3'],terms['deposited_alpha_w_m3']]
        scale=max(float(relative_error_floor),abs(terms['alpha_source_w_m3']),abs(terms['transport_w_m3']))
        rows.append([x/scale for x in jac]);ts.append(t);power.append(terms['net_heating_w_m3'])
    jac=np.array(rows,dtype=float)
    sv=np.linalg.svd(jac,compute_uv=False)
    tol=max(jac.shape)*np.finfo(float).eps*(sv[0] if len(sv) else 1.)*8
    rank=int((sv>tol).sum())
    identifiable=rank==2
    return {'temperature_kev':ts,'hypothetical_net_power_w_m3':power,
            'normalized_log_parameter_sensitivity':jac.tolist(),
            'numerical_rank':rank,'singular_values':sv.tolist(),
            'relative_condition_number':None if not identifiable else float(sv[0]/sv[-1]),
            'both_unknowns_locally_distinguishable_in_model':identifiable,
            'actual_confinement_time_measured':False,'actual_alpha_retention_measured':False,
            'validated_diagnostic_noise_model':False,'experimental_fusion_evidence':False,
            'scope':'LOCAL_ZERO_DIMENSIONAL_ASSUMPTION_IDENTIFIABILITY_ONLY'}
