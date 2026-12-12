"""Budgeted hypothesis disagreement and held-out falsification experiment design.

Selection uses only model forecasts and stated instrument noise; unseen
measurements are reserved for a separate audit. A high disagreement is an
invitation to measure, NEVER a claim that one hypothesis is correct.
"""
import numpy as np
from .units import positive


def choose_probe(probes, predictions, noise_std, *, forbidden=(), budget=1):
    """Rank probes by worst-case normalized pairwise hypothesis divergence.

    Predictions shape: (N_hypotheses, N_probes). For robust design the least
    discriminated pair is maximized: an explicitly conservative criterion.
    """
    xs=list(probes)
    pred=np.asarray(predictions,float)
    if pred.ndim!=2 or pred.shape[0]<2 or pred.shape[1]!=len(xs) or not np.all(np.isfinite(pred)):
        raise ValueError('predictions must be finite HxP with H>=2')
    noise=np.broadcast_to(np.asarray(noise_std,float), (len(xs),))
    if np.any(~np.isfinite(noise)) or np.any(noise<=0):raise ValueError('noise must be positive')
    if not isinstance(budget,int) or budget<1:raise ValueError('budget')
    forbidden=set(forbidden)
    scores=[]
    for j,x in enumerate(xs):
        if x in forbidden:continue
        gaps=[abs(pred[i,j]-pred[k,j])/noise[j] for i in range(pred.shape[0]) for k in range(i+1,pred.shape[0])]
        # max discrepancy can be gamed by one unlikely model; include worst and mean.
        scores.append((float(min(gaps)),float(np.mean(gaps)),j))
    ordered=sorted(scores,key=lambda q:(-q[0],-q[1],q[2]))[:budget]
    return {'selected':[xs[j] for _,_,j in ordered],
            'scores':[{'probe':xs[j],'minimum_pairwise_sigma':low,'mean_pairwise_sigma':mean} for low,mean,j in ordered],
            'evidence_used_to_select':'model_forecasts_and_noise_only',
            'model_truth_established':False}


def holdout_audit(observed, predicted, tolerance):
    actual=np.asarray(observed,float)
    expect=np.asarray(predicted,float)
    if actual.shape!=expect.shape or not np.all(np.isfinite(actual)) or not np.all(np.isfinite(expect)):
        raise ValueError('audit shapes')
    positive('tolerance',tolerance)
    residual=np.abs(actual-expect)
    return {'count':int(residual.size),'within_tolerance':int(np.sum(residual<=tolerance)),
            'max_residual':float(residual.max()) if residual.size else 0.,'passed':bool(np.all(residual<=tolerance)),
            'audit_is_independent_only_if_data_source_is_independent':True}
