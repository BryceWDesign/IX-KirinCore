"""Strict independent experimental-evidence intake, not automatic fusion certification."""
from pathlib import Path
import hashlib
import json
import math

REQUIRED_DIAGNOSTICS=('neutron_spectrum','background_control','calibration','plasma_temperature','plasma_density','timing','device_configuration')


def audit_experiment(manifest, base_dir):
    """Demand separately acquired raw-data files with complete SHA256 and provenance.
    No automated file check can prove that experimental measurements are authentic.
    """
    if isinstance(manifest,(str,Path)):
        manifest=json.loads(Path(manifest).read_text('utf-8'))
    if not isinstance(manifest,dict):raise ValueError('manifest object required')
    diagnostics=manifest.get('diagnostics',{})
    if not isinstance(diagnostics,dict):raise ValueError('diagnostics must be an object')
    root=Path(base_dir).resolve()
    found=[];issues=[]
    for kind in REQUIRED_DIAGNOSTICS:
        entry=diagnostics.get(kind)
        if not isinstance(entry,dict):
            issues.append(f'missing {kind}')
            continue
        if not all(isinstance(entry.get(k),str) and entry[k].strip() for k in ('path','sha256','instrument_id','acquired_utc','calibration_id')):
            issues.append(f'incomplete metadata for {kind}')
            continue
        candidate=(root/entry['path']).resolve()
        if root not in candidate.parents or not candidate.is_file():
            issues.append(f'missing or out-of-root data {kind}')
            continue
        actual=hashlib.sha256(candidate.read_bytes()).hexdigest()
        if actual.lower()!=entry['sha256'].lower():
            issues.append(f'checksum mismatch {kind}')
        else:found.append(kind)
    # Require explicit external independent reviewer signoff; file attestations alone don't certify physics.
    if manifest.get('independent_review_completed') is not True:
        issues.append('independent external review absent')
    return {'data_integrity_check_passed':len(found)==len(REQUIRED_DIAGNOSTICS),
            'ready_for_human_fusion_evidence_review':not issues,
            'fusion_experiment_physically_verified_by_software':False,
            'issues':issues,'valid_diagnostics':found}


def on_off_count_screen(signal,background,signal_exposure_s,background_exposure_s):
    """Approximate independent Poisson on/off count excess with variance propagation.
    Diagnostic only. A large excess alone does not prove fusion or neutron identity.
    """
    for label,v in [('signal',signal),('background',background)]:
        if not isinstance(v,int) or v<0:raise ValueError(label+' count')
    for label,v in [('signal_exposure_s',signal_exposure_s),('background_exposure_s',background_exposure_s)]:
        if not isinstance(v,(int,float)) or not math.isfinite(v) or v<=0:raise ValueError(label)
    ratio=signal_exposure_s/background_exposure_s
    excess=signal-ratio*background
    variance=signal+ratio**2*background
    return {'net_excess_counts':excess,'approx_excess_z':0 if variance==0 else excess/math.sqrt(variance),
            'method':'Poisson large-sample on-off approximation',
            'not_a_fusion_diagnostic_by_itself':True}
