from __future__ import annotations

import numpy as np

from microtumor_ai.simulation import AssayConfig, AssaySimulator, SequencingConfig


def test_poisson_sampling_matches_rng() -> None:
    cfg = AssayConfig(overdispersion_r=float("inf"), enable_observation_noise=True)
    seq_cfg = SequencingConfig()
    seed = 123
    rng = np.random.default_rng(seed)
    simulator = AssaySimulator(cfg, seq_cfg, rng=rng)

    ref_rng = np.random.default_rng(seed)
    expected = ref_rng.poisson(5.0)

    assert simulator.sample_ctdna_counts(5.0) == expected


def test_negative_binomial_sampling_uses_gamma_poisson() -> None:
    cfg = AssayConfig(overdispersion_r=10.0, enable_observation_noise=True)
    seq_cfg = SequencingConfig()
    seed = 456
    rng = np.random.default_rng(seed)
    simulator = AssaySimulator(cfg, seq_cfg, rng=rng)

    ref_rng = np.random.default_rng(seed)
    lam = ref_rng.gamma(10.0, 5.0 / 10.0)
    expected = ref_rng.poisson(lam)

    assert simulator.sample_ctdna_counts(5.0) == expected


def test_sequencing_background_matches_binomial() -> None:
    cfg = AssayConfig(enable_observation_noise=True)
    seq_cfg = SequencingConfig(panel_sites_k=4, mean_depth_per_site=100, p_error_after_umi=1e-4, dedup_factor=2)
    seed = 789
    rng = np.random.default_rng(seed)
    simulator = AssaySimulator(cfg, seq_cfg, rng=rng)

    ref_rng = np.random.default_rng(seed)
    trials = 4 * int(round(100 / 2))
    expected = ref_rng.binomial(trials, 1e-4)

    assert simulator.sample_background_mutant_reads() == expected
