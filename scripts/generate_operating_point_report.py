"""Generate deterministic high-root assumption and coil-viability study artifacts."""
from pathlib import Path
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from kirincore.operating_point_audit import root_robustness_campaign

root=Path(__file__).resolve().parents[1]
results=root/'results';results.mkdir(exist_ok=True)
figure=root/'figures';figure.mkdir(exist_ok=True)
audit=root_robustness_campaign()
(results/'operating-point-challenge.json').write_text(
    json.dumps(audit,indent=2,sort_keys=True,allow_nan=False)+'\n',encoding='utf-8')
fig,ax=plt.subplots(figsize=(8.2,4.6))
for case in audit['upper_root_challenges']:
    base=case['model_root_keV']
    for name in ('fixed_fuel_20s','closed_fuel_20s'):
        tr=case['trajectories'][name]
        ax.plot(tr['samples']['time_s'],
                [v/base for v in tr['samples']['temperature_kev']],
                label=f"{case['name'].replace('_',' ')} · {'sealed fuel' if 'closed' in name else 'fixed fuel'}")
ax.set(xlabel='Simulated time (s)',ylabel='T / initial mathematical root',
       title='Two illustrative 0D upper roots: fixed fuel versus finite closed inventory')
ax.axhline(1.,linewidth=.8,linestyle=':',color='gray')
ax.legend(fontsize=8)
fig.tight_layout();fig.savefig(figure/'operating-point-challenge.png',dpi=180)
plt.close(fig)
print('Wrote numerical challenge JSON and comparative figure; no experimental evidence.')
