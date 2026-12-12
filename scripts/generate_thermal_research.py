"""Generate original, explicitly conditional thermal stability research outputs."""
from dataclasses import asdict
import json
from pathlib import Path

import numpy as np

from kirincore.burn_dynamics import BurnCase, evolve_burn
from kirincore.burn_stability import (
  stationary_points, assumption_robustness, confinement_threshold_s,
  interpolation_sensitivity, thermal_balance, same_instantaneous_heating_alternative)
from kirincore.fuel_depletion import evolve_closed_box

ROOT=Path(__file__).resolve().parents[1]


def run():
    c=BurnCase(energy_confinement_s=5., alpha_deposition_fraction=.8,duration_s=5.)
    fixed=evolve_burn(c)
    ash=evolve_closed_box(c)
    roots=stationary_points(c)
    interp=interpolation_sensitivity(c)
    cases=assumption_robustness(c)
    x=np.linspace(1,30,300)
    curves={str(tau):[float(thermal_balance(BurnCase(energy_confinement_s=tau,
                     alpha_deposition_fraction=.8),float(t))) for t in x] for tau in (3.,5.,10.)}
    out={'metadata':{'project':'IX-KirinCore','release_version':'1.0.0',
            'date':'2026-12-11','case_label':'assumed, not measured',
            'no_experimental_data':True,'reactivity_authority_keV':[1.,50.]},
        'assumption_inputs':asdict(c),'stationary':roots,'reactivity_interpolation_sensitivity':interp,
        'conditional_confinement_threshold_at_10_keV_s':confinement_threshold_s(c,10.),
        'assumption_grid':cases,'instantaneous_parameter_degeneracy':same_instantaneous_heating_alternative(c,10.),'fixed_fuel_end_temperature_keV':fixed['end_temperature_keV'],
        'no_replenishment_ash':{k:v for k,v in ash.items() if k!='trajectory'},
        'physical_fusion_gates_all_pass':False,'experimental_ignition':False}
    destination=ROOT/'results'/'thermal-stability-research.json'
    destination.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError:
        return out
    fig,ax=plt.subplots(figsize=(8.2,4.7),dpi=150)
    for tau,y in curves.items():
        ax.plot(x,np.array(y)*1e-3,label=f'Assumed tau_E {tau} s')
    ax.axhline(0,color='black',linestyle=':',linewidth=1.1)
    ax.axvline(roots['equilibria'][0]['temperature_kev'],color='tab:red',alpha=.55,linestyle='--',lw=1.2)
    ax.set_xlabel('Assumed uniform plasma temperature (keV)')
    ax.set_ylabel('Net heating (kW/m³); heater off')
    ax.set_title('D–T thermal power balance under fixed model inputs')
    ax.legend(loc='upper left',fontsize=8)
    ax.text(.99,.02,'SIMULATION ONLY · NOT MEASURED FUSION',transform=ax.transAxes,
            ha='right',va='bottom',fontsize=8,color='tab:red')
    ax.grid(alpha=.2)
    fig.tight_layout()
    fig.savefig(ROOT/'figures'/'burn-thermal-stability.png')
    plt.close(fig)
    return out

if __name__=='__main__':
    z=run()
    print(json.dumps({'model_equilibrium_keV':z['stationary']['equilibria'][0]['temperature_kev'],
                      'local_thermal_stability':z['stationary']['equilibria'][0]['local_thermal_classification'],
                      'positive_heating_cases':z['assumption_grid']['positive_cases'],
                      'total_cases':z['assumption_grid']['total_cases'],
                      'physical_ignition_demonstrated':False},indent=2))
