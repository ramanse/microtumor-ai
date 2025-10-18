"""Proxy signal generators for fragmentomics and exosome channels."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.random import Generator, default_rng

from .base import ExosomeConfig, FragmentomicsConfig


@dataclass(slots=True)
class FragmentomicsProxy:
    """Generate fragmentomic feature vectors conditioned on tumor size."""

    config: FragmentomicsConfig
    rng: Generator | None = None

    def __post_init__(self) -> None:
        if self.rng is None:
            object.__setattr__(self, "rng", default_rng())

    def sample(self, diameter_mm: float) -> np.ndarray:
        shift = max(diameter_mm, 0.0) * self.config.mean_shift_per_mm
        loc = np.full(self.config.n_features, shift, dtype=float)
        scale = max(self.config.shared_cov_sd, 1e-9)
        return self.rng.normal(loc=loc, scale=scale, size=self.config.n_features)


@dataclass(slots=True)
class ExosomeProxy:
    """Generate exosome counts using a log-normal abundance model."""

    config: ExosomeConfig
    rng: Generator | None = None

    def __post_init__(self) -> None:
        if self.rng is None:
            object.__setattr__(self, "rng", default_rng())

    def sample(self, diameter_mm: float) -> float:
        log_mean = max(diameter_mm, 0.0) * self.config.log_mu_per_mm
        log_sd = max(self.config.log_sd, 1e-9)
        return float(self.rng.lognormal(mean=log_mean, sigma=log_sd))


__all__ = ["FragmentomicsProxy", "ExosomeProxy"]
