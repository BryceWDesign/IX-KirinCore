"""Exact conditional on/off neutron-candidate count screen.

Even significant counts do not establish a nuclear origin. Requires two
independent acquisition groups and independent experimental review. This code
never claims physical fusion or instrument calibration.
"""
import math
from scipy.stats import binomtest


def count_channel(signal, background, signal_exposure_s, background_exposure_s):
    """Exact one-sided conditional binomial test for two equal-rate Poisson processes.

    Conditional on total events, signal exposure count is Binomial(total,
    t_on/(t_on+t_off)) under the equal-background-rate null. No deadtime,
    detector response, scatter or neutron spectral identity is modeled.
    """
    for name,v in (('signal',signal),('background',background)):
        if type(v)!=int or v<0:raise ValueError(f'{name} must be a nonnegative integer')
    for name,v in (('signal_exposure_s',signal_exposure_s),('background_exposure_s',background_exposure_s)):
        if isinstance(v,bool) or not isinstance(v,(float,int)) or not math.isfinite(v) or v<=0:
            raise ValueError(f'{name} must be positive finite')
    t1=float(signal_exposure_s);t0=float(background_exposure_s)
    n=signal+background
    p=1.0 if n==0 else float(binomtest(signal,n,p=t1/(t1+t0),alternative='greater').pvalue)
    rate=signal/t1-background/t0
    return {'signal_counts':signal,'background_counts':background,
            'observed_excess_rate_counts_per_s':rate,'one_sided_exact_null_p_value':p,
            'null_hypothesis':'EQUAL_ON_OFF_BACKGROUND_RATE',
            'isotope_identification_performed':False,'fusion_ignition_demonstrated':False}


def review_candidate_counts(channels, *, familywise_alpha=0.01):
    if not isinstance(channels,list) or not 2<=len(channels)<=32:
        raise ValueError('2..32 independent channels required')
    if isinstance(familywise_alpha,bool) or not isinstance(familywise_alpha,(int,float)) or not math.isfinite(familywise_alpha) or not 0<familywise_alpha<1:
        raise ValueError('invalid familywise alpha')
    ids=set();groups=set();results=[]
    for c in channels:
        if not isinstance(c,dict) or set(c)!={'id','acquisition_group','calibration_id','signal','background','signal_exposure_s','background_exposure_s'}:
            raise ValueError('invalid channel schema')
        for key in ('id','acquisition_group','calibration_id'):
            if not isinstance(c[key],str) or not c[key].strip():raise ValueError('missing channel provenance')
        if c['id'] in ids:raise ValueError('duplicate channel identity')
        ids.add(c['id']); groups.add(c['acquisition_group'])
        r=count_channel(c['signal'],c['background'],c['signal_exposure_s'],c['background_exposure_s'])
        results.append({'id':c['id'],'acquisition_group':c['acquisition_group'],**r})
    # Multiple testing correction; expected false-positive control needs valid
    # independent Poisson assumptions and prespecified testing.
    threshold=familywise_alpha/len(channels)
    enough_groups=len(groups)>=2
    each_strong=all(r['one_sided_exact_null_p_value']<=threshold and r['observed_excess_rate_counts_per_s']>0 for r in results)
    return {'candidate_count_screen_passed':enough_groups and each_strong,
            'distinct_acquisition_groups':len(groups),
            'bonferroni_per_channel_threshold':threshold,
            'channels':results,
            'assumptions':'INDEPENDENT_POISSON_COUNTS__KNOWN_EXPOSURE__NO_RESPONSE_CORRECTION',
            'spectral_or_isotopic_identity_confirmed':False,
            'independent_nuclear_fusion_evidence':False,
            'reactor_performance_demonstrated':False}
