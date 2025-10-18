"""Deterministic reproduction of the Avanzini et al. ctDNA shedding baseline."""

from __future__ import annotations

from dataclasses import dataclass
from math import exp, log, pi
from typing import Sequence

from numpy.random import Generator, default_rng

from .assay import AssaySimulator
from .base import AvanziniParameters, SimulationConfig, SimulationResult
from .proxies import ExosomeProxy, FragmentomicsProxy
from .transport import TwoCompartmentTransport


def _half_life_minutes_to_rate_per_day(half_life_min: float) -> float:
    """Convert a half-life in minutes to a first-order elimination rate (per day)."""

    if half_life_min <= 0:
        raise ValueError("half_life_min must be positive")
    minutes_per_day = 60.0 * 24.0
    return (log(2.0) / half_life_min) * minutes_per_day


def _volume_cm3_from_cells(cells: float, cells_per_cm3: float = 1e9) -> float:
    """Translate a cell count into an approximate volume in cubic centimeters."""

    if cells <= 0:
        return 0.0
    return cells / cells_per_cm3


def _diameter_cm_from_volume(volume_cm3: float) -> float:
    """Convert a spherical volume (cm^3) into a diameter in centimeters."""

    if volume_cm3 <= 0:
        return 0.0
    return (6.0 * volume_cm3 / pi) ** (1.0 / 3.0)


@dataclass(slots=True)
class AvanziniDeterministic:
    """Deterministic simulator anchored to Avanzini et al. parameters."""

    params: AvanziniParameters
    rng: Generator | None = None

    def __post_init__(self) -> None:
        if self.rng is None:
            object.__setattr__(self, "rng", default_rng(self.params.random_seed))

    @property
    def _growth(self):
        return self.params.growth

    @property
    def _assay(self):
        return self.params.assay

    @property
    def net_growth_rate_per_day(self) -> float:
        return self._growth.net_growth_rate_per_day

    @property
    def ctdna_elimination_rate_per_day(self) -> float:
        return _half_life_minutes_to_rate_per_day(self._growth.ctdna_half_life_min)

    def tumor_cells(self, time_days: float) -> float:
        """Deterministic tumor cell count at the specified time (days)."""

        initial = self._growth.initial_cells
        r = self.net_growth_rate_per_day
        if r <= 0:
            return initial
        return initial * exp(r * time_days)

    def time_to_reach_cells(self, target_cells: float) -> float:
        """Days required to reach ``target_cells`` from the initial population."""

        if target_cells <= self._growth.initial_cells:
            return 0.0
        r = self.net_growth_rate_per_day
        if r <= 0:
            raise ValueError("Net growth rate must be positive to reach a higher cell count")
        return log(target_cells / self._growth.initial_cells) / r

    def expected_total_hge(self, cells: float) -> float:
        """Closed-form expectation for circulating ctDNA hGE in the bloodstream."""

        d = self._growth.death_rate_per_day
        q_d = self._growth.shedding_probability_per_death
        r = self.net_growth_rate_per_day
        epsilon = self.ctdna_elimination_rate_per_day
        return cells * d * q_d / (epsilon + r)

    def expected_sample_hge(self, cells: float) -> float:
        """Expected hGE in a single blood draw of ``sampling_plasma_ml`` volume."""

        total = self.expected_total_hge(cells)
        return total * (self._assay.sampling_plasma_ml / self.params.blood_volume_ml)

    def shedding_rate_total_hge_per_day(self, cells: float) -> float:
        """Total ctDNA shed per day (hGE/day)."""

        d = self._growth.death_rate_per_day
        q_d = self._growth.shedding_probability_per_death
        return cells * d * q_d

    def shedding_rate_total_hge_per_hour(self, cells: float) -> float:
        return self.shedding_rate_total_hge_per_day(cells) / 24.0

    def _simulate_two_compartment(self, times_days: Sequence[float]) -> tuple[list[float], list[float], list[float]]:
        cfg = self.params.transport
        transport = TwoCompartmentTransport(cfg)

        max_time_days = max(times_days)
        if max_time_days < 0:
            raise ValueError("times must be non-negative")

        v_region = cfg.v_region_ml
        v_peripheral = cfg.v_peripheral_ml

        target_times_hr = [t_day * 24.0 for t_day in times_days]
        if any(t < 0 for t in target_times_hr):
            raise ValueError("times must be non-negative")

        dt_hr = transport.stable_dt()
        c_region = cfg.initial_region_hge
        c_peripheral = cfg.initial_peripheral_hge
        current_time_hr = 0.0

        regional_out: list[float] = []
        peripheral_out: list[float] = []
        sample_out: list[float] = []

        for target_hr in target_times_hr:
            # advance in steps up to the target time
            while current_time_hr < target_hr:
                step = min(dt_hr, target_hr - current_time_hr)
                cells = self.tumor_cells(current_time_hr / 24.0)
                shedding = self.shedding_rate_total_hge_per_hour(cells)
                c_region, c_peripheral = transport.step(c_region, c_peripheral, shedding, step)
                current_time_hr += step

            total_hge = c_peripheral * v_peripheral + c_region * v_region
            regional_out.append(c_region)
            peripheral_out.append(total_hge)
            sample_out.append(c_peripheral * self._assay.sampling_plasma_ml)

        return regional_out, peripheral_out, sample_out

    def simulate(self, times_days: Sequence[float]) -> SimulationResult:
        """Produce a deterministic time-series across ``times_days``."""

        blood_volume = self.params.blood_volume_ml

        if self.params.transport.use_two_compartment:
            regional_signal, peripheral_signal, sample_signal = self._simulate_two_compartment(times_days)
        else:
            peripheral_signal = []
            sample_signal = []
            for t in times_days:
                cells = self.tumor_cells(t)
                total = self.expected_total_hge(cells)
                peripheral_signal.append(total)
                sample_signal.append(total * (self._assay.sampling_plasma_ml / blood_volume))
            regional_signal = None

        ctdna_counts = None
        background_counts = None
        if self._assay.enable_observation_noise:
            assay_sim = AssaySimulator(self.params.assay, self.params.sequencing, self.rng)
            ctdna_counts = []
            background_counts = []
            for expected in sample_signal:
                ctdna_counts.append(assay_sim.sample_ctdna_counts(expected))
                background_counts.append(assay_sim.sample_background_mutant_reads())

        fragmentomic_features = None
        if self.params.fragmentomics.enabled:
            frag_proxy = FragmentomicsProxy(self.params.fragmentomics, self.rng)
            fragmentomic_features = []
            for t in times_days:
                diameter_mm = self.tumor_diameter_cm(self.tumor_cells(t)) * 10.0
                fragmentomic_features.append(frag_proxy.sample(diameter_mm).tolist())

        exosome_counts = None
        if self.params.exosomes.enabled:
            exo_proxy = ExosomeProxy(self.params.exosomes, self.rng)
            exosome_counts = []
            for t in times_days:
                diameter_mm = self.tumor_diameter_cm(self.tumor_cells(t)) * 10.0
                exosome_counts.append(exo_proxy.sample(diameter_mm))

        parameters = {
            "birth_rate_per_day": self._growth.birth_rate_per_day,
            "death_rate_per_day": self._growth.death_rate_per_day,
            "shedding_probability": self._growth.shedding_probability_per_death,
            "ctdna_half_life_min": self._growth.ctdna_half_life_min,
            "blood_volume_ml": blood_volume,
            "plasma_fraction": self.params.plasma_fraction,
        }

        if self.params.transport.use_two_compartment:
            parameters.update(
                {
                    "transport_half_life_hr": self.params.transport.half_life_hr,
                    "transport_flow_ml_per_hr": self.params.transport.flow_ml_per_hr,
                    "transport_v_region_ml": self.params.transport.v_region_ml,
                    "transport_v_peripheral_ml": self.params.transport.v_peripheral_ml,
                }
            )

        config = SimulationConfig(
            name="avanzini_deterministic",
            parameters=parameters,
        )

        metadata = {
            "initial_cells": self._growth.initial_cells,
            "net_growth_rate_per_day": self.net_growth_rate_per_day,
            "ctdna_elimination_rate_per_day": self.ctdna_elimination_rate_per_day,
            "transport_mode": "two_compartment" if self.params.transport.use_two_compartment else "single_compartment",
        }

        return SimulationResult(
            config=config,
            times=list(times_days),
            regional_signal=regional_signal,
            peripheral_signal=peripheral_signal,
            sample_signal=sample_signal,
            ctdna_counts=ctdna_counts,
            background_counts=background_counts,
            fragmentomic_features=fragmentomic_features,
            exosome_counts=exosome_counts,
            metadata=metadata,
        )

    def tumor_volume_cm3(self, cells: float) -> float:
        """Approximate tumor volume assuming 1e9 cells per cm^3."""

        return _volume_cm3_from_cells(cells)

    def tumor_diameter_cm(self, cells: float) -> float:
        """Approximate spherical diameter from cell count."""

        volume = self.tumor_volume_cm3(cells)
        return _diameter_cm_from_volume(volume)


__all__ = ["AvanziniDeterministic"]
