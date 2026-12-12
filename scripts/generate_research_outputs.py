"""Recompute empirical-free research examples from source. All inputs SYNTHETIC."""
from pathlib import Path
import json
from kirincore.diagnostic_assurance import review_frame
from kirincore.fault_campaign import run_fault_campaign
from kirincore.neutron_screen import review_candidate_counts
from kirincore.plant_screen import FacilityAssumptions,facility_screen
from kirincore.burn_dynamics import BurnCase
from kirincore.observability import burn_parameter_observability
from kirincore.geometry import candidates
from kirincore.orbits import nine_coil_axis_ion_screen

root=Path(__file__).resolve().parents[1]

def load(name):return json.loads((root/'examples'/name).read_text())
def save(name,body):
    (root/'results'/name).write_text(json.dumps(body,indent=2,allow_nan=False)+'\n',encoding='utf8')

frame=load('synthetic-integrity-frame.json');policy=load('synthetic-integrity-policy.json')
save('synthetic-integrity-assurance.json',{'evidence_class':'SYNTHETIC','screen':review_frame(frame,policy),'faults':run_fault_campaign(frame,policy)})
count=load('synthetic-neutron-candidates.json')
save('synthetic-neutron-count-screen.json',{'evidence_class':'SYNTHETIC','screen':review_candidate_counts(count['channels'])})
fac=load('synthetic-facility-assumptions.json')
save('synthetic-facility-ledger.json',{'evidence_class':'HYPOTHETICAL_PARAMETERS',
    'result':facility_screen(BurnCase(**fac['plasma_assumptions']),FacilityAssumptions(**fac['facility_assumptions']),temperature_kev=fac['temperature_kev'])})
save('local-parameter-observability.json',{'evidence_class':'ZERO_DIMENSIONAL_NUMERICAL_MODEL',
    'one_power_sample':burn_parameter_observability(BurnCase(),[10.]),
    'two_distinct_power_samples':burn_parameter_observability(BurnCase(),[5.,20.])})
coils=next(cs for label,cs in candidates() if label=='nine-coil-staggered')
save('single-deuteron-escape.json',{'evidence_class':'VACUUM_SINGLE_PARTICLE_SIMULATION',
    'result':nine_coil_axis_ion_screen(coils,[600.]*9)})
