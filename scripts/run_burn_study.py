"""Reproduce the frozen conditional 16-case alpha/confinement challenge."""
import json
from pathlib import Path
from kirincore.burn_dynamics import BurnCase, evolve_burn

def study():
    rows=[]
    for tau in (0.5,2.,5.,10.):
        for alpha in (.2,.8):
            for heater in ('off','on_until_2s'):
                args=dict(duration_s=5.,energy_confinement_s=tau,alpha_deposition_fraction=alpha)
                if heater=='on_until_2s':args.update(auxiliary_heating_w_m3=2e4,heating_switch_off_s=2.)
                o=evolve_burn(BurnCase(**args),samples=75)
                rows.append(dict(tau_E_ASSUMED_s=tau,alpha_deposition_ASSUMED=alpha,aux_heater=heater,
                       end_T_keV=round(o['end_temperature_keV'],6),stop_reason=o['stop_reason'],
                       min_T_keV=round(o['min_temperature_keV'],5),max_T_keV=round(o['max_temperature_keV'],5),
                       experimental_validation=False))
    return {'model':'Original 0D assumed tau_E / alpha retention, not observed or design-predicted','cases':rows}

if __name__=='__main__':
    path=Path(__file__).resolve().parents[1]/'results/conditional-burn-challenge.json'
    path.write_text(json.dumps(study(),indent=2)+'\n')
    print('wrote',path)
