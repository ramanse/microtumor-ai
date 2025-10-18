"""Unit tests for the Avanzini deterministic baseline."""

from __future__ import annotations

import math

import numpy as np

from microtumor_ai.simulation import AvanziniDeterministic, AvanziniParameters


def test_expected_total_hge_matches_reference() -> None:
    """The closed-form expectation should reproduce published values."""

    sim = AvanziniDeterministic(AvanziniParameters())
    total_hge = sim.expected_total_hge(1e9)  # ~1 cm^3 tumor mass
    assert math.isclose(total_hge, 572.2, rel_tol=0.02)


def test_expected_sample_hge_scales_with_volume() -> None:
    sim = AvanziniDeterministic(AvanziniParameters())
    baseline = sim.expected_sample_hge(1e9)

    custom = AvanziniParameters()
    custom.assay.sampling_plasma_ml = 10.0
    sim_custom = AvanziniDeterministic(custom)

    smaller = sim_custom.expected_sample_hge(1e9)
    expected_ratio = 10.0 / 15.0
    assert math.isclose(smaller / baseline, expected_ratio, rel_tol=1e-6)


def test_simulation_wrapper_returns_expected_series() -> None:
    sim = AvanziniDeterministic(AvanziniParameters())
    result = sim.simulate([0.0, 181.0 * 12])  # 12 doubling times (~12 years)

    assert math.isclose(result.peripheral_signal[0], 0.0, abs_tol=1e-5)
    assert result.peripheral_signal[-1] > result.peripheral_signal[0]
    assert result.sample_signal is not None
    assert result.metadata is not None
    assert "ctdna_elimination_rate_per_day" in result.metadata


def test_two_compartment_converges_to_single_when_well_mixed() -> None:
    base_params = AvanziniParameters()
    single = AvanziniDeterministic(base_params)
    single_result = single.simulate([0.0, 12.0])
    baseline = single_result.peripheral_signal[-1]

    params = AvanziniParameters()
    params.transport.use_two_compartment = True
    params.transport.v_region_ml = 200.0
    params.transport.v_peripheral_ml = 4800.0
    params.transport.flow_ml_per_hr = 1e4  # near-instantaneous mixing for numerical stability

    mixed = AvanziniDeterministic(params)
    result = mixed.simulate([0.0, 12.0])

    assert result.regional_signal is not None
    assert len(result.regional_signal) == len(result.peripheral_signal)

    approx_total = result.peripheral_signal[-1]
    assert math.isclose(approx_total, baseline, rel_tol=0.1)


def test_noise_sampling_respects_seed() -> None:
    params = AvanziniParameters()
    params.assay.enable_observation_noise = True
    params.assay.overdispersion_r = float("inf")
    params.sequencing.panel_sites_k = 2
    params.sequencing.mean_depth_per_site = 50
    params.sequencing.p_error_after_umi = 0.01
    params.sequencing.dedup_factor = 1
    params.random_seed = 2024

    sim = AvanziniDeterministic(params)
    result = sim.simulate([30.0])

    assert result.ctdna_counts is not None
    assert result.background_counts is not None

    ref_rng = np.random.default_rng(2024)
    expected_ctdna = ref_rng.poisson(result.sample_signal[0])
    trials = params.sequencing.panel_sites_k * params.sequencing.mean_depth_per_site
    expected_background = ref_rng.binomial(trials, params.sequencing.p_error_after_umi)

    assert result.ctdna_counts[0] == expected_ctdna
    assert result.background_counts[0] == expected_background


def test_fragmentomics_and_exosome_proxies_scale_with_size() -> None:
    params = AvanziniParameters()
    params.fragmentomics.enabled = True
    params.fragmentomics.n_features = 4
    params.fragmentomics.mean_shift_per_mm = 0.05
    params.fragmentomics.shared_cov_sd = 0.0

    params.exosomes.enabled = True
    params.exosomes.log_mu_per_mm = -0.1
    params.exosomes.log_sd = 0.0
    params.random_seed = 11

    sim = AvanziniDeterministic(params)
    result = sim.simulate([0.0, 1000.0])

    assert result.fragmentomic_features is not None
    assert len(result.fragmentomic_features) == 2
    assert result.exosome_counts is not None
    assert len(result.exosome_counts) == 2

    small_features = np.array(result.fragmentomic_features[0])
    large_features = np.array(result.fragmentomic_features[1])

    assert np.all(large_features > small_features)
    assert np.isclose(np.ptp(large_features - small_features), 0.0)

    small_exo, large_exo = result.exosome_counts
    assert large_exo < small_exo  # negative log_mu_per_mm -> decreases with size
