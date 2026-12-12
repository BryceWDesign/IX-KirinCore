import pytest
from scipy.stats import binomtest
from kirincore.neutron_screen import count_channel,review_candidate_counts


def rows(signal=100,background=10):
    return [dict(id=f'counter-{i}',acquisition_group=f'daq-{i}',calibration_id=f'CAL-{i}',
                 signal=signal,background=background,signal_exposure_s=1.,background_exposure_s=1.) for i in range(2)]


def test_exact_conditional_equal_exposure_vs_scipy_reference():
    a=count_channel(20,10,1,1)
    assert a['one_sided_exact_null_p_value']==pytest.approx(binomtest(20,30,p=.5,alternative='greater').pvalue)
    assert a['observed_excess_rate_counts_per_s']==10
    assert not a['fusion_ignition_demonstrated']


def test_empty_counts_do_not_claim_discovery():
    assert count_channel(0,0,1,1)['one_sided_exact_null_p_value']==1.


def test_positive_synthetic_signal_is_not_fusion():
    result=review_candidate_counts(rows())
    assert result['candidate_count_screen_passed']
    assert not result['independent_nuclear_fusion_evidence']
    assert not result['spectral_or_isotopic_identity_confirmed']


def test_common_mode_is_rejected_despite_large_counts():
    a=rows()
    a[1]['acquisition_group']=a[0]['acquisition_group']
    result=review_candidate_counts(a)
    assert result['distinct_acquisition_groups']==1
    assert not result['candidate_count_screen_passed']


def test_no_signal_rejected():
    assert not review_candidate_counts(rows(8,10))['candidate_count_screen_passed']


@pytest.mark.parametrize('value',[-1,1.5,True,'5'])
def test_reject_invalid_counts(value):
    with pytest.raises(ValueError):count_channel(value,0,1.,1.)


def test_unequal_exposure_background():
    r=count_channel(20,10,2.,1.)
    assert r['one_sided_exact_null_p_value']==pytest.approx(binomtest(20,30,p=2/3,alternative='greater').pvalue)
    assert r['observed_excess_rate_counts_per_s']==0.


def test_malformed_count_campaign():
    with pytest.raises(ValueError):review_candidate_counts([])
    a=rows();a[1]['id']=a[0]['id']
    with pytest.raises(ValueError):review_candidate_counts(a)
    a=rows();a[1]['calibration_id']=''
    with pytest.raises(ValueError):review_candidate_counts(a)
    with pytest.raises(ValueError):review_candidate_counts(rows(),familywise_alpha=1.)
