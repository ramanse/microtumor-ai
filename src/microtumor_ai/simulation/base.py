"""Base structures for simulation components."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Mapping, Sequence


@dataclass(slots=True)
class GrowthConfig:
    """Parameters controlling deterministic tumor growth and shedding."""

    initial_cells: float = 1.0
    birth_rate_per_day: float = 0.14
    death_rate_per_day: float = 0.136
    shedding_probability_per_death: float = 1.4e-4
    ctdna_half_life_min: float = 30.0

    @property
    def net_growth_rate_per_day(self) -> float:
        """Return r = b - d (per day)."""

        return self.birth_rate_per_day - self.death_rate_per_day


@dataclass(slots=True)
class TransportConfig:
    """Configuration for regional to peripheral transport."""

    use_two_compartment: bool = False
    v_region_ml: float = 200.0
    v_peripheral_ml: float = 3000.0
    flow_ml_per_hr: float = 3000.0
    half_life_hr: float = 0.5
    initial_region_hge: float = 0.0
    initial_peripheral_hge: float = 0.0


@dataclass(slots=True)
class AssayConfig:
    """Configuration for ctDNA sampling noise."""

    sampling_plasma_ml: float = 15.0
    overdispersion_r: float = float("inf")
    enable_observation_noise: bool = False


@dataclass(slots=True)
class SequencingConfig:
    """Configuration for sequencing background noise."""

    panel_sites_k: int = 50
    mean_depth_per_site: int = 30000
    p_error_after_umi: float = 1e-6
    dedup_factor: int = 8


@dataclass(slots=True)
class FragmentomicsConfig:
    """Configuration for fragmentomic proxy features."""

    enabled: bool = False
    n_features: int = 16
    mean_shift_per_mm: float = 0.02
    shared_cov_sd: float = 1.0


@dataclass(slots=True)
class ExosomeConfig:
    """Configuration for exosome proxy channel."""

    enabled: bool = False
    half_life_hr: float = 6.0
    log_mu_per_mm: float = -2.5
    log_sd: float = 0.7


@dataclass(slots=True)
class DecisionConfig:
    """Detection rule configuration."""

    fpr_target: float = 0.001
    min_fragments_k: int = 3
    min_distinct_sites_m: int = 2
    fusion_weights: tuple[float, float, float] = (1.0, 0.4, 0.3)


@dataclass(slots=True)
class AvanziniParameters:
    """Bundle of parameters matching Avanzini et al. baseline."""

    growth: GrowthConfig = field(default_factory=GrowthConfig)
    transport: TransportConfig = field(default_factory=TransportConfig)
    assay: AssayConfig = field(default_factory=AssayConfig)
    sequencing: SequencingConfig = field(default_factory=SequencingConfig)
    fragmentomics: FragmentomicsConfig = field(default_factory=FragmentomicsConfig)
    exosomes: ExosomeConfig = field(default_factory=ExosomeConfig)
    decision: DecisionConfig = field(default_factory=DecisionConfig)
    blood_volume_ml: float = 5000.0
    plasma_fraction: float = 0.55
    random_seed: int | None = None


@dataclass(slots=True)
class SimulationConfig:
    """Capture high-level parameters for a tumor shedding simulation."""

    name: str
    description: str | None = None
    parameters: Mapping[str, float] | None = None


@dataclass(slots=True)
class SimulationResult:
    """Standardized wrapper for simulation outputs."""

    config: SimulationConfig
    times: Sequence[float]
    regional_signal: Sequence[float] | None
    peripheral_signal: Sequence[float]
    sample_signal: Sequence[float] | None = None
    ctdna_counts: Sequence[int] | None = None
    background_counts: Sequence[int] | None = None
    fragmentomic_features: Sequence[Sequence[float]] | None = None
    exosome_counts: Sequence[float] | None = None
    metadata: Mapping[str, float] | None = field(default=None)
@dataclass(slots=True)
class SheddingPrior:
    """Log-normal shedding prior with optional zero-shedder probability."""

    log10_mu: float = -3.85
    log10_sigma: float = 0.5
    zero_shedder_prob: float = 0.1


@dataclass(slots=True)
class TurnoverPrior:
    """Gamma priors for cell birth and death rates (per day)."""

    birth_shape: float = 30.0
    birth_scale: float = 0.0047
    death_shape: float = 30.0
    death_scale: float = 0.0045
    min_net_growth_per_day: float = 5e-4


@dataclass(slots=True)
class HalfLifePrior:
    """Log-normal prior for ctDNA half-life in hours."""

    mu_hr: float = 0.5
    sigma_hr: float = 0.25
    min_hr: float = 0.1


@dataclass(slots=True)
class BloodVolumePrior:
    """Normal prior for total blood volume (liters)."""

    mean_l: float = 5.0
    sd_l: float = 0.8
    min_l: float = 3.0


@dataclass(slots=True)
class PanelPrior:
    """Discrete prior over sequencing panel site counts."""

    choices: tuple[int, ...] = (16, 32, 50, 100)
    probs: tuple[float, ...] = (0.2, 0.3, 0.3, 0.2)


@dataclass(slots=True)
class PriorConfig:
    """Aggregate prior configuration for cohort simulation."""

    shedding: SheddingPrior = field(default_factory=SheddingPrior)
    turnover: TurnoverPrior = field(default_factory=TurnoverPrior)
    ctdna_half_life: HalfLifePrior = field(default_factory=HalfLifePrior)
    blood_volume: BloodVolumePrior = field(default_factory=BloodVolumePrior)
    panel_sites: PanelPrior = field(default_factory=PanelPrior)
    use_two_compartment: bool = True
    enable_observation_noise: bool = True
    assay_overdispersion: float = 50.0
    sampling_plasma_ml: float = 15.0
    enable_fragmentomics: bool = False
    enable_exosomes: bool = False
