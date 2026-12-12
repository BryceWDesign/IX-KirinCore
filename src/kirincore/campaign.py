"""Reproducible scientific regression campaign with explicit FAILED physical gates."""
from .model_credibility import credibility_campaign
from pathlib import Path
import json
import math
import numpy as np
from .magnetics import CircularCoil,filament_field,on_axis_field,field_fit,numerical_divergence
from .flux import FluxGrid,solovev_manufactured,grad_shafranov,vacuum_boundary
from .circuits import coupled_rl,copper_coil_screen
from .fusion import PlasmaAssumptions,uniform_dt_budget,transport_assumption_screen,electrical_gain_screen
from .inquiry import choose_probe,holdout_audit
from .evidence import audit_experiment,on_off_count_screen
from .geometry import compare_layouts,candidates
from .drives import quadrature_transverse_field
from .mhd1d import MHDCase,rightward_acoustic_wave,evolve_periodic,conservative_state
from .burn_dynamics import BurnCase, evolve_burn, power_terms
from .burn_stability import stationary_points, assumption_robustness, confinement_threshold_s, thermal_balance, interpolation_sensitivity, same_instantaneous_heating_alternative
from .fuel_depletion import depleted_power_terms,evolve_closed_box
from .fieldlines import CylindricalDomain,fieldline_screen
from .diagnostic_assurance import review_frame,SCHEMA
from .fault_campaign import run_fault_campaign
from .observability import burn_parameter_observability
from .plant_screen import FacilityAssumptions,facility_screen
from .neutron_screen import review_candidate_counts
from .orbits import nine_coil_axis_ion_screen
from .toroidal_reference import reference_campaign
from .feedback_research import synthetic_feedback_campaign,common_mode_bias_counterexample


def run_campaign():
    checks=[]
    def check(name,observed,limit,*,is_below=True):
        val=float(observed)
        passed=bool(math.isfinite(val) and (val<=limit if is_below else val>=limit))
        checks.append({'name':name,'observed':val,'bound':float(limit),'comparison':'<=' if is_below else '>=','pass':passed})

    coil=CircularCoil(.72,center_m=(0.,0.,.18),turns=3)
    b=filament_field(coil,np.array([[0,0,0.],[0,0,.13],[0,0,.3]]),segments=256)
    for z,actual in zip([0.,.13,.3],b[:,2]):
        expected=on_axis_field(coil.radius_m,z-.18,3)
        check(f'filament_on_axis_z={z}',abs(actual-expected)/abs(expected),1e-11)
    check('divergence_magnetic_field',abs(numerical_divergence(coil,[.12,.05,-.17],h=.0005)),1e-9)
    errors=[solovev_manufactured(FluxGrid(nr=n,nz=n))['relative_l2_error'] for n in (17,33,65)]
    check('GS_manufactured_fine_error',errors[-1],1e-5)
    check('GS_refinement_17_to_33',errors[1]/errors[0],.4)
    check('GS_refinement_33_to_65',errors[2]/errors[1],.4)
    g=FluxGrid(nr=21,nz=29)
    external=[CircularCoil(1.1,center_m=(0.,0.,-.7)),CircularCoil(1.1,center_m=(0.,0.,.7))]
    v=vacuum_boundary(g,external,[1200.,1200.],uniform_bz_t=.005)
    solution=grad_shafranov(g,v)
    check('vacuum_coil_dirichlet_rel_L2',np.linalg.norm(solution-v)/np.linalg.norm(v),.005)
    check('vacuum_boundary_preserved',np.max(np.abs(solution[[0,-1],:]-v[[0,-1],:])),1e-12)
    # B target is exactly realizable with synthetic coil contribution but no bound exceeds equipment assumptions.
    fit_coils=[CircularCoil(.55,center_m=(0,0,z)) for z in (-.24,.24)]
    train=np.array([[x,0,z] for x in (-.075,0.,.075) for z in (-.08,.0,.08)])
    withheld=np.array([[x,y,z] for x,y,z in ((.1,.03,-.11),(.02,.08,.11),(-.06,-.07,.02))])
    ref_currents=[160.,230.]
    def source_map(pts):return sum(filament_field(c,pts,current_a=i) for c,i in zip(fit_coils,ref_currents))
    fit=field_fit(fit_coils,train,source_map(train),max_abs_current_a=300,validation_points_m=withheld,validation_target_field_t=source_map(withheld))
    check('vacuum_current_fit_training',fit['training_rms_t'],1e-9)
    check('vacuum_current_fit_withheld',fit['withheld_rms_t'],1e-9)
    check('current_bound_respected',fit['max_abs_current_a'],300)
    # Impossible constrained fit must NOT infer that an exact field or plasma state was achieved.
    out_of_reach=field_fit(fit_coils,train,source_map(train)*1e4,max_abs_current_a=5)
    check('negative_control_bound_respected',out_of_reach['max_abs_current_a'],5.)
    check('negative_control_large_field_error',out_of_reach['training_rms_t'],1e-5,is_below=False)
    designs=compare_layouts()
    nine=next(x for x in designs['result'] if x['layout']=='nine-coil-staggered')
    triple=next(x for x in designs['result'] if x['layout']=='triple-r0.60-z0.42')
    check('geometry_19_layouts_evaluated',len(designs['result']),19,is_below=False)
    check('nine_ring_withheld_vacuum_field_less_error',nine['withheld_rms_t']/triple['withheld_rms_t'],.5)
    check('nine_ring_higher_copper_cost_exposed',nine['assumed_dc_copper_w']/triple['assumed_dc_copper_w'],2.,is_below=False)
    check('geometry_not_fusion_claim',float(designs['fusion_capability_inferred']),0.)
    drive=quadrature_transverse_field(np.linspace(0.,.002,60),amplitude_a=100.)
    fields=np.asarray(drive['field_t'])
    radii=np.linalg.norm(fields,axis=1)
    check('rotating_field_center_magnitude_stays_constant',np.std(radii)/np.mean(radii),1e-12)
    check('rotating_field_not_plasma_current_drive',float(drive['plasma_current_drive_demonstrated']),0.)
    nine_coils=next(cs for label,cs in candidates() if label=='nine-coil-staggered')
    lines=fieldline_screen(nine_coils,[600.]*len(nine_coils),CylindricalDomain(.25,.45),
              seeds=[(.03,0.,0.),(.1,0.,0.),(.17,0.,0.)],max_arc_m=2.)
    check('nine_coil_finite_domain_both_directions_exit',lines['open_both_directions_count'],3,is_below=False)
    check('nine_coil_vacuum_field_not_confinement',float(lines['plasma_confinement_demonstrated']),0.)
    check('nine_coil_all_seeds_exit',float(lines['all_lines_open_within_screen']),1,is_below=False)
    # Explicitly reduced 1D ideal MHD, tested against independent linear acoustics.
    acoustic_errors=[]
    for n in (64,128,256):
        case=MHDCase(cells=n)
        x,initial=rightward_acoustic_wave(case,amplitude=1e-4)
        final=evolve_periodic(case,initial,.07)
        analytic=1.+1e-4*np.cos(2*np.pi*(x-np.sqrt(case.gamma)*.07))
        acoustic_errors.append(float(np.linalg.norm(final['state'][:,0]-analytic)/np.sqrt(n)))
        check(f'MHD_acoustic_mass_energy_conservation_n{n}',final['conserved_relative_error'],1e-11)
    check('MHD_acoustic_first_order_convergence_64_128',acoustic_errors[1]/acoustic_errors[0],.7)
    check('MHD_acoustic_first_order_convergence_128_256',acoustic_errors[2]/acoustic_errors[1],.7)
    l=np.array([[.002,.0004],[.0004,.0015]])
    resist=np.diag([.04,.08])
    circuit=coupled_rl(l,resist,[1.,0.],dt_s=1e-4,steps=800)
    check('passive_circuit_energy_closure_j',abs(circuit['energy_closure_error_j']),1e-9)
    check('passive_induction_nonzero_second_branch_a',abs(circuit['final_current_a'][1]),.001,is_below=False)
    zero=coupled_rl(l,resist,[0.,0.],dt_s=1e-4,steps=300)
    check('no_driving_no_induced_current',max(abs(v) for v in zero['final_current_a']),1e-14)
    check('no_driving_no_heating',zero['joule_heat_j'],1e-14)
    copper=copper_coil_screen(radius_m=.35,turns=10,wire_radius_m=.002,current_a=250.)
    check('positive_DC_heating',copper['resistive_power_w'],0.,is_below=False)
    plasma=PlasmaAssumptions()
    dt=uniform_dt_budget(plasma,field_t=.032,tau_e_s=1e-5)
    check('DT_NRL_10_keV_reactivity',abs(dt['reactivity_m3_s']-1.1e-22),1e-35)
    check('DT_energy_partition',abs(dt['fusion_power_w']-dt['alpha_power_w']-dt['neutron_power_w']),1e-6)
    check('DT_magnetic_field_requirement_exceeds_nominal',dt['magnetic_pressure_screen_t']-.032, .2,is_below=False)
    check('short_tau_alpha_margin_negative',dt['alpha_balance_margin_w'],0)
    tr=transport_assumption_screen(plasma)
    check('assumed_short_tau_rejects_alpha_balance',float(tr['alpha_budget_positive']),0.)
    check('small_tau_fraction',tr['tau_fraction_of_requirement'],.01)
    gain=electrical_gain_screen(neutron_power_w=3000,thermal_conversion_fraction=.35,electrical_load_w=2000)
    check('negative_engineering_gain_control',gain['conditional_net_w'],0.)
    # Inquiry: three disagreeing hypotheses; holdout challenges, not selected using outcome.
    inquiry=choose_probe(['A','B','C'],[[1.,0.,1.],[2.,3.,1.],[1.1,6.,2.]],1.,budget=1)
    check('inquiry_selects_discriminating_B',float(inquiry['selected']==['B']),1,is_below=False)
    rejected=holdout_audit([1.,4.],[1.,2.],.1)
    check('failed_holdout_not_promoted',float(rejected['passed']),0.)
    evidence=audit_experiment({'diagnostics':{},'independent_review_completed':False},Path.cwd())
    check('empty_evidence_rejected',float(evidence['ready_for_human_fusion_evidence_review']),0.)
    count=on_off_count_screen(36,30,1,1)
    check('counting_statistics_not_certification',float(count['not_a_fusion_diagnostic_by_itself']),1,is_below=False)
    # Conditional time-evolution: positive model results must remain assumption-labeled.
    cooling=evolve_burn(BurnCase(alpha_deposition_fraction=0,duration_s=2.))
    check('no_alpha_retention_cools',cooling['end_temperature_keV']-10.,0.)
    low=evolve_burn(BurnCase(energy_confinement_s=5,alpha_deposition_fraction=.2,duration_s=5))
    high=evolve_burn(BurnCase(energy_confinement_s=5,alpha_deposition_fraction=.8,duration_s=5))
    check('burn_challenge_alpha_retention_sensitivity_keV',high['end_temperature_keV']-low['end_temperature_keV'],5.,is_below=False)
    check('burn_challenge_conditional_not_measured',float(high['energy_confinement_measured']),0.)
    check('burn_challenge_physical_ignition_stays_false',float(high['physical_fusion_ignition_demonstrated']),0.)
    short=evolve_burn(BurnCase(energy_confinement_s=.5,duration_s=5))
    check('short_confinement_reactivity_authority_stop',float(short['stop_reason']=='left_reactivity_range_low'),1.,is_below=False)
    check('stronger_transport_loss_deteriorates_retention',evolve_burn(BurnCase(duration_s=1,transport_loss_multiplier=4))['end_temperature_keV']-evolve_burn(BurnCase(duration_s=1))['end_temperature_keV'],0.)
    # Phase-root control: a self-heating trajectory is not necessarily a stable burn.
    refcase=BurnCase(energy_confinement_s=5,alpha_deposition_fraction=.8,duration_s=5)
    equilibria=stationary_points(refcase)
    check('thermal_screen_one_equilibrium',len(equilibria['equilibria']),1.)
    root=equilibria['equilibria'][0]
    check('thermal_screen_net_power_near_zero',abs(thermal_balance(refcase,root['temperature_kev'])),1e-6)
    check('thermal_screen_positive_feedback',root['derivative_w_m3_per_kev'],0.,is_below=False)
    check('thermal_screen_does_not_mark_physical_ignition',float(equilibria['fusion_ignition_demonstrated']),0.)
    check('thermal_no_alpha_control_has_no_equilibrium',len(stationary_points(BurnCase(alpha_deposition_fraction=0))['equilibria']),0.)
    grid=assumption_robustness(refcase)
    check('sensitivity_grid_has_negative_heating_cases',grid['positive_cases'],grid['total_cases']-1.)
    threshold=confinement_threshold_s(refcase,10.)
    check('thermal_tau_conditional_threshold_is_above_four_s',threshold,4.,is_below=False)
    interpolation=interpolation_sensitivity(refcase)
    check('shape_preserving_reactivity_one_root',len(interpolation['roots']),1.)
    check('shape_preserving_feedback_positive',interpolation['roots'][0]['slope_w_m3_per_kev'],0.,is_below=False)
    check('interp_root_difference_less_half_keV',abs(interpolation['roots'][0]['temperature_kev']-root['temperature_kev']),.5)
    degenerate=same_instantaneous_heating_alternative(refcase,10.)
    check('instant_power_cannot_identify_tau_alpha',float(degenerate['matched_alternative_exists']),1.,is_below=False)
    check('same_net_heating_with_distinct_assumptions',abs(degenerate['single_sample_heating_difference_w_m3']),1e-8)
    # Independent closed-box model: density no longer held constant during D-T burn.
    ash=evolve_closed_box(refcase)
    check('helium_ash_production_nonzero_assumed',ash['end_ash_density_m3'],0.,is_below=False)
    check('closed_box_charge_baryon_conserved',abs(ash['end_terms']['charge_balance_proxy_m3']/refcase.density_ions_m3-1),1e-12)
    check('closed_box_nucleon_conservation_including_neutrons',
          abs(ash['end_terms']['nucleon_inventory_including_neutrons_m3']/ash['end_terms']['initial_nucleon_inventory_proxy_m3']-1),1e-12)
    check('ash_depletion_reduces_conditional_final_temperature',ash['end_temperature_keV']-high['end_temperature_keV'],0.)
    check('closed_box_energy_accounting_relative_residual',
          abs(ash['numerical_energy_balance_residual_j_m3'])/max(1,abs(ash['thermal_energy_change_j_m3'])),1e-4)
    check('ash_is_not_fusion_evidence',float(ash['physical_fusion_ignition_demonstrated']),0.)
    # Extra integrity controls are entirely SYNTHETIC. No safe-operation authority.
    acquired='2026-12-11T00:00:00Z'
    fnames=['coil_temperature_k','vessel_strain_microstrain',
            'coolant_outlet_temperature_k','vacuum_pressure_pa']
    funits=['K','microstrain','K','Pa']
    fvalues=[310.,100.,315.,.0001];ferror=[1.,3.,2.,.00002]
    lb=[250.,-500.,250.,0.];ub=[400.,500.,400.,.001]
    frame={'schema':SCHEMA,'frame_id':'SYNTHETIC-CAMPAIGN','acquired_utc':acquired,
           'evidence_class':'SYNTHETIC', 'channels':[
              {'name':name,'sensor_id':f'SYN-S{i}','acquisition_group':f'SYN-G{i}',
               'unit':unit,'value':value,'absolute_uncertainty':uncert,
               'calibration_id':'NOT_CALIBRATED','acquired_utc':acquired,'healthy':True}
             for i,(name,unit,value,uncert) in enumerate(zip(fnames,funits,fvalues,ferror))]}
    policy={'limits':{name:{'unit':unit,'lower':lo,'upper':hi}
              for name,unit,lo,hi in zip(fnames,funits,lb,ub)},
            'required_channels':fnames,'max_age_s':1.,'minimum_independent_groups':3}
    r=review_frame(frame,policy)
    check('synthetic_integrity_control_in_range',float(not r['issues']),1,is_below=False)
    check('integrity_no_actuation_authority',float(r['device_operation_authorized']),0)
    faults=run_fault_campaign(frame,policy)
    check('six_injected_software_faults_detected',faults['software_checks_passed'],6,is_below=False)
    check('synthetic_fault_campaign_not_physical_qualification',float(faults['reactor_safety_qualified']),0)
    one=burn_parameter_observability(refcase,[10.])
    two=burn_parameter_observability(refcase,[5.,20.])
    check('single_model_heating_observation_rank_one',one['numerical_rank'],1)
    check('two_assumed_temperatures_model_rank_two',two['numerical_rank'],2,is_below=False)
    check('identifiability_does_not_create_experimental_evidence',float(two['experimental_fusion_evidence']),0)
    assumedplant=FacilityAssumptions(plasma_volume_m3=1.,neutron_capture_fraction=.4,
       alpha_heat_capture_fraction=.3,thermal_to_electric_fraction=.3,
       auxiliary_heating_electric_w=4e6,magnet_electric_w=2e6,cryogenic_electric_w=1e6,
       vacuum_electric_w=1e6,heat_removal_electric_w=1e6,diagnostics_electric_w=1e6)
    accounting=facility_screen(refcase,assumedplant)
    check('conditional_facility_loss_not_hidden',accounting['conditional_net_electric_w'],0)
    check('plant_omissions_not_hidden',float(accounting['fuel_cycle_power_accounted']),0)
    counts=[{'id':f'SYN-COUNT-{i}','acquisition_group':f'SYN-GRP-{i}',
             'calibration_id':'NOT_CALIBRATED','signal':100,'background':10,
             'signal_exposure_s':1.,'background_exposure_s':1.} for i in range(2)]
    nc=review_candidate_counts(counts)
    check('synthetic_exact_poisson_control',float(nc['candidate_count_screen_passed']),1,is_below=False)
    check('statistical_count_screen_not_nuclear_confirmation',float(nc['independent_nuclear_fusion_evidence']),0)
    counts[1]['acquisition_group']=counts[0]['acquisition_group']
    check('common_mode_neutron_candidate_rejected',float(review_candidate_counts(counts)['candidate_count_screen_passed']),0)
    orbit=nine_coil_axis_ion_screen(nine_coils,[600.]*9)
    check('axis_deuteron_vacuum_single_orbit_exits_positive_end',float(orbit['boundary_crossed']=='positive_end'),1,is_below=False)
    check('boris_single_orbit_energy_conserved',orbit['max_relative_energy_error'],1e-10)
    check('orbit_does_not_establish_energy_confinement',float(orbit['energy_confinement_time_predicted']),0)
    check('orbit_does_not_establish_fusion',float(orbit['fusion_ignition_demonstrated']),0)
    # An analytic toroidal nested-flux-surface reference deliberately not sourced
    # by the present Kirin coils or a plasma. This challenges the topology basis.
    topo=reference_campaign()
    check('manufactured_toroidal_field_divergence',abs(topo['math_divergence_t_per_m']),1e-8)
    for j,surf in enumerate(topo['surfaces']):
        check(f'manufactured_toroidal_surface_{j}_flux_drift',surf['max_flux_drift_wb_per_radian'],1e-10)
        check(f'manufactured_toroidal_surface_{j}_transform_error',abs(surf['rotational_transform_trace']-surf['rotational_transform_analytic']),.003)
    check('manufactured_field_unbalanced_force_control',topo['unbalanced_lorentz_force_n_m3'],100.,is_below=False)
    check('pure_toroidal_field_transform_negative_control',abs(topo['pure_toroidal_control']['rotational_transform_trace']),1e-15)
    check('toroidal_reference_not_real_confinement',float(topo['physical_fusion_gate_passed']),0)
    # Independent two-channel sensing and bounded proposed corrections, applied
    # exclusively to an idealized simulated magnetic field with frozen audit.
    feedback=synthetic_feedback_campaign()
    check('offline_feedback_reduces_frozen_holdout_error',
          feedback['healthy']['audit_before_rms_t']-feedback['healthy']['audit_after_rms_t'],1e-12,is_below=False)
    check('offline_feedback_respects_current_step',max(abs(v) for v in feedback['healthy']['requested_delta_a']),30.000001)
    check('offline_feedback_denies_four_faults',sum(v['proposal_status']=='BLOCKED' for v in feedback['faults'].values()),4,is_below=False)
    check('offline_feedback_no_hardware_authority',float(feedback['healthy']['hardware_actuation_authorized']),0)
    check('offline_feedback_not_fusion',float(feedback['healthy']['fusion_ignition_demonstrated']),0)
    common_mode=common_mode_bias_counterexample()
    check('common_mode_correlation_fools_pairwise_agreement',float(not common_mode['sensor_issues']),1,is_below=False)
    check('common_mode_frozen_audit_rejects_false_improvement',float(common_mode['proposal_status']=='FROZEN_AUDIT_NO_IMPROVEMENT'),1,is_below=False)
    check('common_mode_no_physical_actuation',float(common_mode['hardware_actuation_authorized']),0)
    # Upper-root falsification: stable 0D roots are not attainable coil targets.
    from .operating_point_audit import root_robustness_campaign
    challenge=root_robustness_campaign()
    check('upper_root_challenge_has_two_modes',len(challenge['upper_root_challenges']),2.)
    for mode in challenge['upper_root_challenges']:
        key=mode['name']
        mag=mode['magnetic_screen']
        check(f'{key}_bounded_coil_pressure_gap_factor',mag['field_ratio_required_to_axis'],300.,is_below=False)
        check(f'{key}_sealed_inventory_losses_temperature',mode['trajectories']['closed_fuel_20s']['final_temperature_kev']-mode['model_root_keV'],0.)
        check(f'{key}_root_not_hardware_verified',float(mode['root_proven_as_achievable_physical_plasma']),0.)
        depletion=mode['trajectories']['closed_fuel_20s']
        check(f'{key}_charge_baryon_accounting_relative',max(depletion['max_charge_density_error_m3'],
                  depletion['max_nucleon_density_error_m3'])/1e20,1e-12)
        check(f'{key}_energy_accounting_relative',abs(depletion['energy_balance_residual_j_m3'])/
              max(1,abs(depletion['numerical_energy_integral_j_m3'])),1e-4)
    check('coil_symmetry_cannot_supply_solovev_toroidal_component',
          abs(challenge['toroidal_component_gate']['nine_coaxial_ring_Bphi_t']),1e-11)
    check('ISS04_not_kirin_confinement_calibration',
          float(challenge['illustrative_ISS04']['not_a_Kirin_confinement_prediction']),1.,is_below=False)
    check('five_physical_gates_remain_open',float(challenge['all_five_physical_fusion_gates_open']),1.,is_below=False)
    # Independent Bosch-Hale fit and axisymmetric force-balanced mathematical reference.
    cred=credibility_campaign()
    bh_fixed=cred['fixed_5s_confinement_assumed_roots']
    bh_scaled=cred['toy_power_degraded_tau_roots']
    check('BH_validity_temperature_window',cred['model_authority_keV'][1],100.)
    check('BH_full_window_two_roots_fixed_tau',len(bh_fixed),2.)
    check('BH_upper_fixed_tau_locally_stable',float(bh_fixed[1]['classification']=='locally_stable_in_0D_model'),1.)
    check('BH_fixed_tau_high_root_in_range',abs(bh_fixed[1]['temperature_kev']-94.554837734),.01)
    check('BH_toy_scaling_two_roots',len(bh_scaled),2.)
    check('BH_toy_scaling_high_root_in_range',abs(bh_scaled[1]['temperature_kev']-23.409518965),.01)
    check('GS_balanced_analytic_reference',max(p['force_residual_n_m3'] for p in cred['Solovev_force_balanced_idealized_reference']['points']),1e-8)
    check('GS_manufactured_counterexample_not_equilibrium',float(cred['manufactured_field_inconsistency']['is_solved_equilibrium']),0.)
    check('BH_and_Solovev_not_physical_fusion',float(cred['physical_fusion_ignition_demonstrated']),0.)
    physical={'finite_length_stability':'NOT_DEMONSTRATED','full_plasma_coil_feedback':'NOT_DEMONSTRATED',
              'achieved_hot_dense_confined_plasma':'NOT_DEMONSTRATED','full_plant_net_energy':'NOT_DEMONSTRATED',
              'independent_nuclear_fusion_evidence':'NOT_PRESENT'}
    return {'project':'IX-KirinCore','version':'1.0.0',
            'checks':checks,'passed':sum(c['pass'] for c in checks),'total':len(checks),
            'acceptance_pass':all(c['pass'] for c in checks),
            'numerical_demonstrations':{'solovev_rel_l2_by_grid':errors,
               'vacuum_field_fit':fit,'impossible_field_negative_control':out_of_reach,
               'passive_surrogate_circuit':circuit,'conditional_dt_assumptions':dt,'vacuum_single_particle_axial_screen':orbit,'synthetic_integrity_faults':faults,'identifiability_one_measurement':one,'identifiability_multiple_temperatures':two,'conditional_facility_accounting':accounting,'synthetic_neutron_candidate_count_screen':nc,
               'assumed_transport':tr,'copper_dc_screen':copper,
               'acoustic_l2_error_by_grid':acoustic_errors,
               'falsification_probe':inquiry, 'thermal_stability_screen':equilibria, 'reactivity_interpolation_crosscheck':interpolation,'instant_power_parameter_degeneracy':degenerate, 'burn_assumption_grid':grid, 'closed_box_ash':ash, 'finite_domain_vacuum_fieldlines':lines,'conditional_burn_dynamics':{'low_alpha':{'end_T_keV':low['end_temperature_keV'],'stop':low['stop_reason']},'high_alpha':{'end_T_keV':high['end_temperature_keV'],'stop':high['stop_reason']}},'manufactured_toroidal_reference':topo,'model_credibility_crosscheck':cred,'operating_point_falsification':{'roots':[{'name':r['name'],'T_keV':r['model_root_keV'],'field_ratio':r['magnetic_screen']['field_ratio_required_to_axis'],'closed_fuel_final_T_keV':r['trajectories']['closed_fuel_20s']['final_temperature_kev']} for r in challenge['upper_root_challenges']],'toroidal_component_gate':challenge['toroidal_component_gate']},'offline_feedback_falsification':feedback,'common_mode_sensor_counterexample':common_mode,'layout_search':designs,'vacuum_rotating_drive':{'field_rms_t':drive['rms_field_t'],'plasma_current_drive_demonstrated':False}},
            'physical_fusion_gates':physical,
            'fusion_ignition_demonstrated':False,'hardware_validation':False,
            'interpretation':'Acceptance checks test code and bounded physics identities, NOT device viability.'}
