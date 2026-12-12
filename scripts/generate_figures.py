"""Generate figures from executable model outputs; never hand-drawn physics data."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from kirincore.geometry import compare_layouts
from kirincore.flux import FluxGrid,solovev_manufactured

out=Path(__file__).resolve().parents[1]/'figures';out.mkdir(exist_ok=True)
records=compare_layouts()['result']
fig,ax=plt.subplots(figsize=(8,5))
for r in records:
    ax.scatter(r['assumed_dc_copper_w'],r['withheld_rms_t']*1e6,
               s=76 if r['pareto_nondominated'] else 34,
               color='#21759b' if r['pareto_nondominated'] else '#8e9ba8',
               alpha=1. if r['pareto_nondominated'] else .55)
for key in ('nine-coil-staggered','triple-r0.60-z0.42','pair-r0.45-z0.18'):
    item=next(r for r in records if r['layout']==key)
    ax.annotate(key,(item['assumed_dc_copper_w'],item['withheld_rms_t']*1e6),xytext=(8,5),textcoords='offset points',fontsize=8)
ax.set_xscale('log');ax.set_yscale('log');ax.set_xlabel('Idealized 20 °C copper power (W)')
ax.set_ylabel('Withheld vacuum field RMS error (µT)')
ax.set_title('Magnetic-layout screen · not a plasma-confinement result')
ax.grid(True,alpha=.3);fig.tight_layout();fig.savefig(out/'layout-tradeoff.png',dpi=155);plt.close(fig)
n=np.array([17,33,65]);err=np.array([solovev_manufactured(FluxGrid(nr=int(k),nz=int(k)))['relative_l2_error'] for k in n]);
fig,ax=plt.subplots(figsize=(7,4.5));ax.loglog(1/(n-1),err,'o-',label='Observed');ax.loglog(1/(n-1),err[0]*(16/(n-1))**2,'--',label='Second-order reference')
ax.set_xlabel('Relative grid spacing 1/(N-1)');ax.set_ylabel('Relative L2 flux error')
ax.set_title('Manufactured Grad–Shafranov verification')
ax.legend();ax.grid(True,which='both',alpha=.3);fig.tight_layout();fig.savefig(out/'flux-grid-refinement.png',dpi=155);plt.close(fig)
(out/'figure-provenance.json').write_text(json.dumps({'source':'recomputed by scripts/generate_figures.py','empirical_measurements':False,'layout_points':len(records),'grid_nodes':n.tolist(),'relative_errors':err.tolist()},indent=2)+'\n')
print('Figures generated:',len(list(out.glob('*.png'))))
