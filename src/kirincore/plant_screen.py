"""Conservative facility electricity accounting, conditional, not reactor design.

Only deposited fusion products are credited toward conversion. No hidden plant
auxiliary or coil power can be omitted by code defaults. All values caller-supplied.
"""
import math
from dataclasses import dataclass
from .burn_dynamics import BurnCase, power_terms


def _positive(v,name,allow_zero=True):
    if isinstance(v,bool) or not isinstance(v,(int,float)) or not math.isfinite(v) or (v<0 if allow_zero else v<=0):
        raise ValueError(f'{name} must be {"nonnegative" if allow_zero else "positive"} finite')
    return float(v)


@dataclass(frozen=True)
class FacilityAssumptions:
    plasma_volume_m3:float
    neutron_capture_fraction:float
    alpha_heat_capture_fraction:float
    thermal_to_electric_fraction:float
    auxiliary_heating_electric_w:float
    magnet_electric_w:float
    cryogenic_electric_w:float
    vacuum_electric_w:float
    heat_removal_electric_w:float
    diagnostics_electric_w:float

    def __post_init__(self):
        for name in ('plasma_volume_m3',):_positive(getattr(self,name),name,False)
        for name in ('neutron_capture_fraction','alpha_heat_capture_fraction','thermal_to_electric_fraction'):
            val=_positive(getattr(self,name),name)
            if val>1:raise ValueError('fraction outside [0,1]')
        for name in ('auxiliary_heating_electric_w','magnet_electric_w','cryogenic_electric_w',
                     'vacuum_electric_w','heat_removal_electric_w','diagnostics_electric_w'):
            _positive(getattr(self,name),name)


def facility_screen(case:BurnCase,plant:FacilityAssumptions, *,temperature_kev=10.):
    """Calculate a *hypothetical* facility wall-plug margin.

    Must not promote positive output to demonstrated physical power; does not
    compute actual coil cryogenic, blanket, neutron damage, capital cost, or
    suitable fusion plasma. No thermal storage or pumping model.
    """
    p=power_terms(case,float(temperature_kev),external_on=False)
    a=p['alpha_source_w_m3']*plant.plasma_volume_m3
    n=p['neutron_source_w_m3']*plant.plasma_volume_m3
    thermal=a*plant.alpha_heat_capture_fraction+n*plant.neutron_capture_fraction
    elec=thermal*plant.thermal_to_electric_fraction
    loads={name:getattr(plant,name) for name in
            ('auxiliary_heating_electric_w','magnet_electric_w','cryogenic_electric_w',
             'vacuum_electric_w','heat_removal_electric_w','diagnostics_electric_w')}
    consumed=sum(loads.values())
    return {'model_fusion_output_w':a+n,'modeled_alpha_source_w':a,'modeled_neutron_source_w':n,
            'credited_fusion_thermal_w':thermal,'conditional_electric_generation_w':elec,
            'declared_electrical_loads_w':loads,'total_declared_electrical_load_w':consumed,
            'conditional_net_electric_w':elec-consumed,
            'conditional_positive_wall_plug_margin':elec>consumed,
            'fuel_cycle_power_accounted':False,'neutron_blanket_qualified':False,
            'fusion_reactor_physically_demonstrated':False,
            'actual_net_electricity_demonstrated':False,
            'scope':'DECLARED_INPUTS_ONLY__NOT_COMPLETE_PLANT_ACCOUNTING'}
