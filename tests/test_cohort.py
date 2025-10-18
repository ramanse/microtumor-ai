from __future__ import annotations

import numpy as np

from analysis.detectability_curve import build_diameters
from microtumor_ai.simulation import CohortSimulator, PriorConfig


def test_detection_rate_monotonic_with_diameter() -> None:
    priors = PriorConfig(
        enable_observation_noise=False,
        use_two_compartment=False,
        enable_fragmentomics=False,
        enable_exosomes=False,
    )
    simulator = CohortSimulator(priors=priors, rng=np.random.default_rng(123))

    small = simulator.simulate_diameter(2.0, n_patients=30)
    large = simulator.simulate_diameter(8.0, n_patients=30)

    assert 0.0 <= small["detection_rate"] <= 1.0
    assert 0.0 <= large["detection_rate"] <= 1.0
    assert small["detection_rate"] <= large["detection_rate"]


def test_curve_returns_entries_for_each_diameter() -> None:
    priors = PriorConfig(enable_observation_noise=False, use_two_compartment=False)
    simulator = CohortSimulator(priors=priors, rng=np.random.default_rng(321))

    diameters = [3.0, 5.0, 7.0]
    results = simulator.simulate_curve(diameters, n_patients=5)

    assert len(results) == len(diameters)
    returned_diameters = [entry["diameter_mm"] for entry in results]
    assert returned_diameters == [float(d) for d in diameters]


def test_build_diameters_generates_expected_span() -> None:
    arr = build_diameters(2.0, 6.0, steps=5)
    assert arr[0] == 2.0
    assert arr[-1] == 6.0
    assert len(arr) == 5
