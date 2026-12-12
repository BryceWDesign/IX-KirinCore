"""Bounded magnetic-layout comparison with withheld field maps and electrical cost.

The target is a specified vacuum-field profile. The selection cannot prove
confinement or identify a fusion-capable coil architecture.
"""
import numpy as np
from .magnetics import CircularCoil,field_fit,coil_bank_basis
from .circuits import copper_coil_screen
from .units import positive


def candidates():
    for radius in (.45,.6,.75):
        for offset in (.18,.3,.42):
            yield f'pair-r{radius:.2f}-z{offset:.2f}',[CircularCoil(radius,center_m=(0,0,z)) for z in (-offset,offset)]
            yield f'triple-r{radius:.2f}-z{offset:.2f}',[CircularCoil(radius,center_m=(0,0,z)) for z in (-offset,0.,offset)]
    yield 'nine-coil-staggered',[CircularCoil(.5+.025*np.cos(j*np.pi/4),center_m=(0,0,z)) for j,z in enumerate(np.linspace(-.4,.4,9))]


def compare_layouts(*, target_bz_t=.0002,max_abs_current_a=600.,wire_radius_m=.003):
    positive('target_bz_t',target_bz_t)
    positive('max_abs_current_a',max_abs_current_a)
    positive('wire_radius_m',wire_radius_m)
    train=np.array([[r,0.,z] for r in (0.,.07,.14) for z in (-.16,-.08,0.,.08,.16)])
    withheld=np.array([[r,0.,z] for r in (.035,.11,.17) for z in (-.21,-.12,.045,.12,.21)])
    # Frozen audit is spatially distinct and never consulted by the fitter or Pareto selection.
    audit=np.array([[r,y,z] for r,y,z in ((.045,.018,-.195),(.085,-.022,.135),
                   (.137,.03,-.075),(.17,-.035,.17),(.062,.021,.025))])
    desired=lambda x:np.tile(np.array([0.,0.,target_bz_t]),(len(x),1))
    rows=[]
    for name,coils in candidates():
        fit=field_fit(coils,train,desired(train),max_abs_current_a,validation_points_m=withheld,validation_target_field_t=desired(withheld))
        frozen_rms=float(np.sqrt(np.mean((coil_bank_basis(coils,audit)@np.asarray(fit['currents_a'])-desired(audit).ravel())**2)))
        power=sum(copper_coil_screen(radius_m=c.radius_m,turns=c.turns,wire_radius_m=wire_radius_m,current_a=i)['resistive_power_w'] for c,i in zip(coils,fit['currents_a']))
        rows.append({'layout':name,'coils':len(coils),'withheld_rms_t':fit['withheld_rms_t'],
                     'training_rms_t':fit['training_rms_t'],'frozen_audit_rms_t':frozen_rms,'assumed_dc_copper_w':float(power),
                     'peak_current_a':fit['max_abs_current_a']})
    # A Pareto point is no worse in both validation error and DC cost, with one strict gain.
    for a in rows:
        a['pareto_nondominated']=not any((b['withheld_rms_t']<=a['withheld_rms_t'] and b['assumed_dc_copper_w']<=a['assumed_dc_copper_w']) and (b['withheld_rms_t']<a['withheld_rms_t'] or b['assumed_dc_copper_w']<a['assumed_dc_copper_w']) for b in rows if b is not a)
    return {'target_field_t':'uniform Bz (vacuum diagnostic only)',
            'training_points':len(train),'selection_validation_points':len(withheld),
            'frozen_audit_points':len(audit),
            'current_bound_a':max_abs_current_a,'wire_radius_assumed_m':wire_radius_m,
            'result':rows,'fusion_capability_inferred':False,
            'note':'Pareto selection uses only validation and copper cost, not frozen audit. Real conductor temperature, AC losses, structural stress, quench protection and plasma response not modeled.'}
