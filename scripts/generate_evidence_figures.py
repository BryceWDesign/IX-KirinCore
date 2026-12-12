"""Deterministically recreate bounded-model sensitivity plot; no physical data."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from kirincore.burn_dynamics import BurnCase
from kirincore.observability import burn_parameter_observability

ROOT=Path(__file__).resolve().parents[1]
points=np.linspace(2,40,65).tolist()
result=burn_parameter_observability(BurnCase(),points)
a=np.asarray(result['normalized_log_parameter_sensitivity'])
fig,ax=plt.subplots(figsize=(8.8,4.8))
ax.plot(points,a[:,0],label='Sensitivity to ln(confinement time)')
ax.plot(points,a[:,1],label='Sensitivity to ln(alpha deposition)')
ax.set(xlabel='Assumed uniform temperature (keV)',ylabel='Locally scaled model sensitivity',
       title='0D fusion power-balance parameter sensitivity (simulation only)')
ax.legend(loc='best')
ax.grid(alpha=.25)
fig.text(.5,.01,'No measured plasma or calibrated diagnostic values',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.035,1,1))
fig.savefig(ROOT/'figures'/'model-observability.png',dpi=160)
plt.close(fig)
(ROOT/'results'/'model-observability.json').write_text(json.dumps({
    'study':'local sensitivity in a fixed-input 0D model, not experimental measurements',
    'reference_case':'BurnCase() with assumed confinement/alpha fraction',
    'result':result},indent=2)+'\n',encoding='utf-8')
