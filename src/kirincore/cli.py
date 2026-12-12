"""Command-line interface; always marks assumed and measured evidence separately."""
import argparse
import json
import sys
from pathlib import Path
from . import __version__
from .campaign import run_campaign
from .fusion import PlasmaAssumptions,uniform_dt_budget,transport_assumption_screen
from .flux import FluxGrid,solovev_manufactured
from .evidence import audit_experiment
from .mhd1d import MHDCase,rightward_acoustic_wave,evolve_periodic
from .burn_dynamics import BurnCase, evolve_burn
from .burn_stability import stationary_points, assumption_robustness, confinement_threshold_s, same_instantaneous_heating_alternative
from .fuel_depletion import evolve_closed_box
from .fieldlines import CylindricalDomain,fieldline_screen
from .geometry import candidates
from .diagnostic_assurance import review_frame, record_frame, audit_replay
from .fault_campaign import run_fault_campaign
from .observability import burn_parameter_observability
from .plant_screen import FacilityAssumptions, facility_screen
from .neutron_screen import review_candidate_counts
from .orbits import nine_coil_axis_ion_screen
from .toroidal_reference import reference_campaign
from .feedback_research import synthetic_feedback_campaign
from .model_credibility import credibility_campaign
from .operating_point_audit import root_robustness_campaign


def main(argv=None):
    parser=argparse.ArgumentParser(prog='kirincore',description='IX-KirinCore v1.0.0: numerical feasibility research, NOT fusion ignition')
    parser.add_argument('--version',action='version',version=__version__)
    sub=parser.add_subparsers(dest='command',required=True)
    campaign=sub.add_parser('campaign',help='Numerical regression and negative controls')
    campaign.add_argument('--output',type=Path)
    budget=sub.add_parser('budget',help='Assumed uniform D-T plasma budget')
    budget.add_argument('--density',type=float,default=1e20)
    budget.add_argument('--ion-kev',type=float,default=10.)
    budget.add_argument('--electron-kev',type=float,default=10.)
    budget.add_argument('--tau',type=float,default=None)
    sub.add_parser('transport',help='Conditional finite-loss model')
    burn=sub.add_parser('burn-challenge',help='Conditional time-dependent D-T alpha-heating, never physical ignition')
    burn.add_argument('--tau',type=float,default=5.0,help='assumed energy confinement seconds')
    burn.add_argument('--alpha-fraction',type=float,default=0.8,help='assumed alpha deposition fraction')
    burn.add_argument('--duration',type=float,default=5.0)
    burn.add_argument('--density',type=float,default=1e20)
    burn.add_argument('--aux-w-m3',type=float,default=0.0)
    burn.add_argument('--heating-off-s',type=float,default=0.0)
    burn.add_argument('--loss-multiplier',type=float,default=1.0)
    stability=sub.add_parser('burn-stability',help='Conditional 0D zero-auxiliary thermal equilibria and local stability')
    stability.add_argument('--tau',type=float,default=5.)
    stability.add_argument('--alpha-fraction',type=float,default=.8)
    stability.add_argument('--temperature',type=float,default=10.)
    fuel=sub.add_parser('fuel-challenge',help='Closed-box D-T fuel depletion and retained helium ash; not ignition')
    fuel.add_argument('--tau',type=float,default=5.)
    fuel.add_argument('--alpha-fraction',type=float,default=.8)
    fuel.add_argument('--duration',type=float,default=5.)
    sub.add_parser('fieldline-screen',help='Bounded nine-coil vacuum-field finite-end escape (not plasma confinement)')
    sub.add_parser('equilibrium-check',help='Independent manufactured GS comparison')
    sub.add_parser('mhd-check',help='Linear acoustic convergence in 1D ideal MHD')
    evidence=sub.add_parser('evidence-check',help='Inspect a physical measurement manifest')
    evidence.add_argument('manifest',type=Path)
    evidence.add_argument('--base-dir',type=Path,default=Path('.'))
    integrity=sub.add_parser('integrity-check',help='Offline structural/sensor interval review; NO actuation')
    integrity.add_argument('frame',type=Path)
    integrity.add_argument('policy',type=Path)
    integrity.add_argument('--replay-output',type=Path)
    faults=sub.add_parser('integrity-faults',help='Synthetic finite fault-injection software campaign')
    faults.add_argument('frame',type=Path)
    faults.add_argument('policy',type=Path)
    observ=sub.add_parser('observability-check',help='Local 0D identifiability of ASSUMED confinement/alpha fraction')
    observ.add_argument('--temperature-kev',type=float,nargs='+',default=[10.,20.])
    plant=sub.add_parser('facility-screen',help='Assumed plant electrical balance: scenario file is mandatory')
    plant.add_argument('assumptions',type=Path)
    nuclear=sub.add_parser('candidate-neutrons',help='Poisson on/off candidate-count screening, NOT fusion proof')
    nuclear.add_argument('scenario',type=Path)
    sub.add_parser('orbit-check',help='One deuteron in prescribed nine-coil vacuum field, NOT plasma confinement')
    sub.add_parser('topology-reference',help='Manufactured toroidal field topology, NOT coil-produced confinement')
    sub.add_parser('feedback-research',help='Two-channel offline bounded coil-field simulation, NOT hardware control')
    sub.add_parser('model-credibility',help='Bosch-Hale burn stability and force-balanced analytic reference, NOT ignition')
    sub.add_parser('operating-point-audit',help='Challenge thermal roots with depletion, coil limits and toroidal geometry')
    args=parser.parse_args(argv)
    if args.command=='campaign':
        result=run_campaign()
        if args.output:args.output.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
        print(json.dumps({'passed':result['passed'],'total':result['total'],
            'physical_fusion_gates':result['physical_fusion_gates'],
            'fusion_ignition_demonstrated':False},indent=2))
        return 0 if result['acceptance_pass'] else 1
    elif args.command=='budget':
        result=uniform_dt_budget(PlasmaAssumptions(density_ions_m3=args.density,
           ion_temp_kev=args.ion_kev,electron_temp_kev=args.electron_kev),tau_e_s=args.tau)
    elif args.command=='transport':result=transport_assumption_screen(PlasmaAssumptions())
    elif args.command=='burn-challenge':
        case=BurnCase(density_ions_m3=args.density,energy_confinement_s=args.tau,
             alpha_deposition_fraction=args.alpha_fraction,duration_s=args.duration,
             auxiliary_heating_w_m3=args.aux_w_m3,heating_switch_off_s=args.heating_off_s,
             transport_loss_multiplier=args.loss_multiplier)
        raw=evolve_burn(case)
        result={k:v for k,v in raw.items() if k not in ('time_s','temperature_keV')}
        result['samples']=len(raw['time_s'])
    elif args.command=='burn-stability':
        case=BurnCase(energy_confinement_s=args.tau,alpha_deposition_fraction=args.alpha_fraction)
        result={'stationary':stationary_points(case),
                'assumed_tau_threshold_at_temperature_s':confinement_threshold_s(case,args.temperature),
                'assumption_grid':assumption_robustness(case,temperature_kev=args.temperature),
                'instantaneous_parameter_degeneracy_vs_tau_10s':same_instantaneous_heating_alternative(case,10.,temperature_kev=args.temperature)}
    elif args.command=='fuel-challenge':
        raw=evolve_closed_box(BurnCase(energy_confinement_s=args.tau,
            alpha_deposition_fraction=args.alpha_fraction,duration_s=args.duration))
        result={k:v for k,v in raw.items() if k!='trajectory'}
        result['trajectory_samples']=len(raw['trajectory']['time_s'])
    elif args.command=='integrity-check':
        frame=json.loads(args.frame.read_text(encoding='utf8'))
        policy=json.loads(args.policy.read_text(encoding='utf8'))
        if args.replay_output:
            record=record_frame(frame,policy)
            args.replay_output.write_text(json.dumps(record,indent=2)+'\n',encoding='utf8')
            result={'screen':record['result'],'replay_sha256':record['sha256'],
                    'replay_audit':audit_replay(record)}
        else:result=review_frame(frame,policy)
    elif args.command=='integrity-faults':
        frame=json.loads(args.frame.read_text(encoding='utf8'))
        policy=json.loads(args.policy.read_text(encoding='utf8'))
        result=run_fault_campaign(frame,policy)
    elif args.command=='observability-check':
        result=burn_parameter_observability(BurnCase(),args.temperature_kev)
    elif args.command=='facility-screen':
        obj=json.loads(args.assumptions.read_text(encoding='utf8'))
        if set(obj)!={'plasma_assumptions','facility_assumptions','temperature_kev'}:
            raise ValueError('facility assumptions schema mismatch')
        case=BurnCase(**obj['plasma_assumptions'])
        facility=FacilityAssumptions(**obj['facility_assumptions'])
        result=facility_screen(case,facility,temperature_kev=obj['temperature_kev'])
    elif args.command=='candidate-neutrons':
        obj=json.loads(args.scenario.read_text(encoding='utf8'))
        if set(obj)!={'evidence_class','channels'} or obj['evidence_class'] not in ('SYNTHETIC','EXPERIMENTAL_UNVERIFIED'):
            raise ValueError('candidate data must be unverified or synthetic')
        result=review_candidate_counts(obj['channels'])
        result['evidence_class']=obj['evidence_class']
    elif args.command=='topology-reference':result=reference_campaign()
    elif args.command=='feedback-research':result=synthetic_feedback_campaign()
    elif args.command=='model-credibility':result=credibility_campaign()
    elif args.command=='operating-point-audit':
        raw=root_robustness_campaign()
        # Print a compact summary; reproduce the entire JSON with the script.
        result={'model':raw['model'],'upper_root_challenges':[
            {'name':c['name'],'model_root_keV':c['model_root_keV'],
             'magnetic_screen':c['magnetic_screen'],
             'trajectory_end_keV':{name:traj['final_temperature_kev'] for name,traj in c['trajectories'].items()}}
            for c in raw['upper_root_challenges']],
            'toroidal_component_gate':raw['toroidal_component_gate'],
            'illustrative_ISS04':raw['illustrative_ISS04'],
            'physical_confinement_demonstrated':False,'fusion_ignition_measured':False} 
    elif args.command=='orbit-check':
        coils=next(cs for label,cs in candidates() if label=='nine-coil-staggered')
        result=nine_coil_axis_ion_screen(coils,[600.]*9)
    elif args.command=='fieldline-screen':
        coils=next(cs for label,cs in candidates() if label=='nine-coil-staggered')
        result=fieldline_screen(coils,[600.]*len(coils),CylindricalDomain(.25,.45),
                  seeds=[(.03,0.,0.),(.1,0.,0.),(.17,0.,0.)],max_arc_m=2.)
    elif args.command=='equilibrium-check':result={'refinement':[solovev_manufactured(FluxGrid(nr=n,nz=n)) for n in (17,33,65)]}
    elif args.command=='mhd-check':
        import numpy as np
        out=[]
        for n in (64,128,256):
            case=MHDCase(cells=n)
            x,u=rightward_acoustic_wave(case)
            t=.07
            run=evolve_periodic(case,u,t)
            expected=1.+1e-4*np.cos(2*np.pi*(x-np.sqrt(case.gamma)*t))
            out.append({'cells':n,'relative_l2_density_error':float(np.linalg.norm(run['state'][:,0]-expected)/np.sqrt(n)), 'conservation_error':run['conserved_relative_error']})
        result={'numerical_verification_only':True,'linear_acoustic_refinement':out}
    else:result=audit_experiment(args.manifest,args.base_dir)
    print(json.dumps(result,indent=2))
    return 0


if __name__=='__main__':sys.exit(main())
