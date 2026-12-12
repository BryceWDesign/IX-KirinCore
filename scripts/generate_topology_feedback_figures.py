"""Reproduce 2 labeled numerical figures and structured synthetic evidence."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from kirincore.toroidal_reference import ToroidalReference,reference_campaign
from kirincore.feedback_research import synthetic_feedback_campaign,common_mode_bias_counterexample

root=Path(__file__).resolve().parents[1]
(root/'figures').mkdir(exist_ok=True)
(root/'results').mkdir(exist_ok=True)
a=reference_campaign();b=synthetic_feedback_campaign()
(root/'results'/'topology-and-feedback.json').write_text(json.dumps({
    'schema':'kirincore.topology-feedback.research.v1',
    'evidence_class':'SYNTHETIC_AND_MANUFACTURED',
    'toroidal_reference':a,'offline_feedback':b,
    'shared_bias_counterexample':common_mode_bias_counterexample(),
    'physical_fusion_gates_passed':0},indent=2)+'\n',encoding='utf8')

case=ToroidalReference()
fig,ax=plt.subplots(figsize=(6.2,5.0))
angle=np.linspace(0,2*np.pi,600)
for r in (.05,.10,.18,.24):
    ax.plot(case.major_radius_m+r*np.cos(angle),r*np.sin(angle),lw=1.4,label=f's = {r:.2f} m')
ax.plot([case.major_radius_m],[0],marker='x',label='Magnetic axis')
ax.set_aspect('equal');ax.set_xlabel('Cylindrical radius R (m)');ax.set_ylabel('Vertical Z (m)')
ax.set_title('Manufactured toroidal flux surfaces\nNOT produced by candidate Kirin coils')
ax.legend(fontsize=8,loc='upper right');ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(root/'figures'/'toroidal-flux-reference.png',dpi=145);plt.close(fig)

before=b['healthy']['audit_before_rms_t']*1e6
after=b['healthy']['audit_after_rms_t']*1e6
fig,ax=plt.subplots(figsize=(6.0,4.0))
ax.bar(['Before proposed correction','After proposed correction'],[before,after])
ax.set_ylabel('Frozen audit RMS magnetic-field error (µT)')
ax.set_title('Synthetic offline vacuum-field feedback\nNOT plasma or hardware control')
for x,v in enumerate([before,after]):ax.annotate(f'{v:.2f}',(x,v),xytext=(0,5),textcoords='offset points',ha='center')
ax.set_ylim(0,max(before,after)*1.23)
fig.tight_layout();fig.savefig(root/'figures'/'offline-feedback-audit.png',dpi=145);plt.close(fig)
print('Regenerated numerical evidence and 2 figures')
