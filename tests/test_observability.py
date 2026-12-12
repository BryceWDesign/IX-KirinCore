import numpy as np
import pytest
from dataclasses import replace
from kirincore.burn_dynamics import BurnCase,power_terms
from kirincore.observability import burn_parameter_observability


def test_one_power_reading_cannot_separate_unknowns():
    result=burn_parameter_observability(BurnCase(),[10.])
    assert result['numerical_rank']==1
    assert not result['both_unknowns_locally_distinguishable_in_model']
    assert not result['actual_confinement_time_measured']


def test_two_distinct_temperature_points_have_independent_local_sensitivities():
    result=burn_parameter_observability(BurnCase(),[5.,20.])
    assert result['numerical_rank']==2
    assert result['both_unknowns_locally_distinguishable_in_model']
    assert np.isfinite(result['relative_condition_number'])
    assert not result['experimental_fusion_evidence']


def test_analytic_parameter_sensitivity_agrees_finite_difference():
    c=BurnCase(); eps=1e-5
    out=burn_parameter_observability(c,[6.,12.])
    for i,t in enumerate((6.,12.)):
        plus=power_terms(replace(c,energy_confinement_s=c.energy_confinement_s*np.exp(eps)),t,external_on=False)['net_heating_w_m3']
        minus=power_terms(replace(c,energy_confinement_s=c.energy_confinement_s*np.exp(-eps)),t,external_on=False)['net_heating_w_m3']
        dtau=(plus-minus)/(2*eps)
        plus=power_terms(replace(c,alpha_deposition_fraction=c.alpha_deposition_fraction*np.exp(eps)),t,external_on=False)['net_heating_w_m3']
        minus=power_terms(replace(c,alpha_deposition_fraction=c.alpha_deposition_fraction*np.exp(-eps)),t,external_on=False)['net_heating_w_m3']
        da=(plus-minus)/(2*eps)
        base=power_terms(c,t,external_on=False)
        scale=max(1e-3,base['alpha_source_w_m3'],base['transport_w_m3'])
        assert np.allclose([dtau/scale,da/scale],out['normalized_log_parameter_sensitivity'][i],rtol=1e-7)


@pytest.mark.parametrize('xs',[[0.],[],[51.],[10.,float('nan')],[10.]*257])
def test_invalid_temperature_screen(xs):
    with pytest.raises(ValueError):burn_parameter_observability(BurnCase(),xs)
