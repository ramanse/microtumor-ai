"""Cohort-level simulation utilities for detectability studies."""

from __future__ import annotations

from dataclasses import dataclass, field
from math import pi
from typing import Iterable, Sequence

import numpy as np
from numpy.random import Generator, default_rng

from .avanzini import AvanziniDeterministic
from .base import AvanziniParameters, PriorConfig


CELLS_PER_CM3 = 1e9


def _volume_cm3_from_diameter_mm(diameter_mm: float) -> float:
    diameter_cm = max(diameter_mm, 0.0) / 10.0
    radius_cm = diameter_cm / 2.0
    return (4.0 / 3.0) * pi * radius_cm**3


def _cells_from_diameter_mm(diameter_mm: float) -> float:
    return _volume_cm3_from_diameter_mm(diameter_mm) * CELLS_PER_CM3


@dataclass(slots=True)
class ParameterSampler:
    """Sample patient-specific parameter sets from priors."""

    priors: PriorConfig
    rng: Generator

    def sample(self) -> AvanziniParameters:
        params = AvanziniParameters()

        self._apply_growth_priors(params)
        self._apply_blood_volume(params)
        self._apply_assay_settings(params)
        self._apply_toggle_settings(params)

        params.random_seed = int(self.rng.integers(0, 2**32 - 1))
        return params

    # ------------------------------------------------------------------ helpers

    def _apply_growth_priors(self, params: AvanziniParameters) -> None:
        growth = params.growth
        priors = self.priors

        # Shedding probability per cell death
        if self.rng.random() < priors.shedding.zero_shedder_prob:
            growth.shedding_probability_per_death = 0.0
        else:
            log10_value = self.rng.normal(priors.shedding.log10_mu, priors.shedding.log10_sigma)
            growth.shedding_probability_per_death = 10.0 ** log10_value

        # Birth/death rates
        turnover = priors.turnover
        birth = self.rng.gamma(turnover.birth_shape, turnover.birth_scale)
        death = self.rng.gamma(turnover.death_shape, turnover.death_scale)

        if birth - death < turnover.min_net_growth_per_day:
            death = max(birth - turnover.min_net_growth_per_day, 1e-6)

        growth.birth_rate_per_day = birth
        growth.death_rate_per_day = death

        # ctDNA half-life (convert hours to minutes)
        half_prior = priors.ctdna_half_life
        log_mean = np.log(max(half_prior.mu_hr, 1e-6))
        half_life_hr = max(
            self.rng.lognormal(mean=log_mean, sigma=half_prior.sigma_hr),
            half_prior.min_hr,
        )
        growth.ctdna_half_life_min = half_life_hr * 60.0

    def _apply_blood_volume(self, params: AvanziniParameters) -> None:
        priors = self.priors
        volume_l = self.rng.normal(priors.blood_volume.mean_l, priors.blood_volume.sd_l)
        while volume_l < priors.blood_volume.min_l:
            volume_l = self.rng.normal(priors.blood_volume.mean_l, priors.blood_volume.sd_l)
        params.blood_volume_ml = volume_l * 1000.0

    def _apply_assay_settings(self, params: AvanziniParameters) -> None:
        priors = self.priors
        assay = params.assay
        assay.enable_observation_noise = priors.enable_observation_noise
        assay.overdispersion_r = priors.assay_overdispersion
        assay.sampling_plasma_ml = priors.sampling_plasma_ml

        panel_prior = priors.panel_sites
        params.sequencing.panel_sites_k = int(
            self.rng.choice(panel_prior.choices, p=panel_prior.probs)
        )

    def _apply_toggle_settings(self, params: AvanziniParameters) -> None:
        priors = self.priors

        params.transport.use_two_compartment = priors.use_two_compartment
        params.assay.enable_observation_noise = priors.enable_observation_noise

        params.fragmentomics.enabled = priors.enable_fragmentomics
        params.exosomes.enabled = priors.enable_exosomes


@dataclass(slots=True)
class CohortSimulator:
    """Simulate detectability across a cohort of sampled patients."""

    priors: PriorConfig = field(default_factory=PriorConfig)
    rng: Generator | None = None
    _sampler: ParameterSampler | None = field(init=False, default=None)

    def __post_init__(self) -> None:
        if self.rng is None:
            object.__setattr__(self, "rng", default_rng())
        object.__setattr__(self, "_sampler", ParameterSampler(self.priors, self.rng))

    def simulate_diameter(self, diameter_mm: float, n_patients: int) -> dict[str, float]:
        detections = 0
        sample_signals: list[float] = []
        count_signals: list[float] = []

        target_cells = _cells_from_diameter_mm(diameter_mm)

        for _ in range(n_patients):
            params = self._sampler.sample()
            sim = AvanziniDeterministic(params)
            time_days = sim.time_to_reach_cells(target_cells)
            result = sim.simulate([time_days])

            detected = self._apply_decision(params, result)
            detections += int(detected)

            sample_value = result.sample_signal[0] if result.sample_signal else 0.0
            sample_signals.append(sample_value)

            if result.ctdna_counts is not None:
                count_signals.append(float(result.ctdna_counts[0]))

        detection_rate = detections / n_patients if n_patients else 0.0

        summary: dict[str, float | int] = {
            "diameter_mm": float(diameter_mm),
            "detection_rate": detection_rate,
            "n_patients": int(n_patients),
            "mean_sample_hge": float(np.mean(sample_signals)) if sample_signals else 0.0,
        }

        if count_signals:
            summary["mean_ctdna_counts"] = float(np.mean(count_signals))

        return summary

    def simulate_curve(self, diameters_mm: Sequence[float], n_patients: int) -> list[dict[str, float]]:
        return [self.simulate_diameter(d, n_patients) for d in diameters_mm]

    # ------------------------------------------------------------------ helpers

    def _apply_decision(self, params: AvanziniParameters, result) -> bool:
        decision = params.decision

        if result.ctdna_counts is not None:
            return result.ctdna_counts[0] >= decision.min_fragments_k

        sample_value = result.sample_signal[0] if result.sample_signal else 0.0
        return sample_value >= decision.min_fragments_k


__all__ = ["CohortSimulator", "ParameterSampler"]
