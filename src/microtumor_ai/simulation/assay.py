"""Assay-level sampling noise models for ctDNA and sequencing background."""

from __future__ import annotations

from dataclasses import dataclass
from math import isinf
from typing import Optional

import numpy as np
from numpy.random import Generator, default_rng

from .base import AssayConfig, SequencingConfig


def _effective_depth(mean_depth: int, dedup_factor: int) -> int:
    depth = max(mean_depth, 0)
    factor = max(dedup_factor, 1)
    return int(round(depth / factor))


@dataclass(slots=True)
class AssaySimulator:
    """Generate noisy assay observations from expected ctDNA fragments."""

    assay_cfg: AssayConfig
    sequencing_cfg: SequencingConfig
    rng: Generator | None = None

    def __post_init__(self) -> None:
        if self.rng is None:
            object.__setattr__(self, "rng", default_rng())

    def sample_ctdna_counts(self, expected_fragments: float) -> int:
        """Sample ctDNA fragment counts with optional overdispersion."""

        mu = max(expected_fragments, 0.0)
        if mu == 0.0:
            return 0

        r = self.assay_cfg.overdispersion_r
        if r <= 0:
            r = float("inf")

        if isinf(r):
            return int(self.rng.poisson(mu))

        shape = r
        scale = mu / r
        lam_tilde = self.rng.gamma(shape, scale)
        return int(self.rng.poisson(lam_tilde))

    def sample_background_mutant_reads(
        self,
        panel_sites: Optional[int] = None,
        depth_per_site: Optional[int] = None,
    ) -> int:
        """Sample background mutant reads from sequencing noise."""

        cfg = self.sequencing_cfg
        n_sites = panel_sites if panel_sites is not None else cfg.panel_sites_k
        depth = depth_per_site if depth_per_site is not None else cfg.mean_depth_per_site
        effective_depth = _effective_depth(depth, cfg.dedup_factor)

        total_trials = max(n_sites * effective_depth, 0)
        if total_trials == 0:
            return 0

        p = min(max(cfg.p_error_after_umi, 0.0), 1.0)
        return int(self.rng.binomial(total_trials, p))


__all__ = ["AssaySimulator"]
