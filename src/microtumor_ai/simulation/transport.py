"""Transport models for ctDNA between regional and peripheral compartments."""

from __future__ import annotations

from dataclasses import dataclass, field
from math import log
from typing import Sequence

from .base import TransportConfig


def _half_life_to_rate_per_hour(half_life_hr: float) -> float:
    """Convert a half-life (hours) to a first-order elimination rate (per hour)."""

    if half_life_hr <= 0.0:
        raise ValueError("half_life_hr must be positive")
    return log(2.0) / half_life_hr


@dataclass(slots=True)
class TwoCompartmentTransport:
    """Forward-Euler solver for ctDNA transport between regional and peripheral blood."""

    config: TransportConfig
    _rate_clr: float = field(init=False)
    _flow_region: float = field(init=False)
    _flow_peripheral: float = field(init=False)

    def __post_init__(self) -> None:
        object.__setattr__(self, "_rate_clr", _half_life_to_rate_per_hour(self.config.half_life_hr))
        object.__setattr__(self, "_flow_region", self.config.flow_ml_per_hr / self.config.v_region_ml)
        object.__setattr__(self, "_flow_peripheral", self.config.flow_ml_per_hr / self.config.v_peripheral_ml)

    def stable_dt(self) -> float:
        """Return a heuristic time step (hours) for numerical stability."""

        max_rate = max(self._rate_clr, self._flow_region, self._flow_peripheral)
        if max_rate <= 0.0:
            return 1.0
        return min(1.0, 0.25 / max_rate)

    def step(
        self,
        c_region: float,
        c_peripheral: float,
        shedding_hge_per_hr: float,
        dt_hr: float,
    ) -> tuple[float, float]:
        """Advance the state by ``dt_hr`` hours using Euler integration."""

        cfg = self.config
        k = self._rate_clr
        flow_r = self._flow_region
        flow_p = self._flow_peripheral

        d_region_dt = (
            shedding_hge_per_hr / cfg.v_region_ml
            - k * c_region
            - flow_r * (c_region - c_peripheral)
        )
        d_peripheral_dt = -k * c_peripheral + flow_p * (c_region - c_peripheral)

        next_region = c_region + d_region_dt * dt_hr
        next_peripheral = c_peripheral + d_peripheral_dt * dt_hr

        return max(next_region, 0.0), max(next_peripheral, 0.0)

    def simulate(
        self,
        times_hr: Sequence[float],
        shedding_hge_per_hr: Sequence[float],
        dt_hr: float = 1.0,
    ) -> tuple[list[float], list[float]]:
        """Simulate concentrations over ``times_hr`` given shedding inputs."""

        if len(times_hr) != len(shedding_hge_per_hr):
            raise ValueError("times_hr and shedding_hge_per_hr must have equal length")

        cfg = self.config
        c_region = cfg.initial_region_hge
        c_peripheral = cfg.initial_peripheral_hge

        region_series: list[float] = []
        peripheral_series: list[float] = []

        last_time = times_hr[0]
        region_series.append(c_region)
        peripheral_series.append(c_peripheral)

        for current_time, shedding in zip(times_hr[1:], shedding_hge_per_hr[1:]):
            steps = max(1, int(round((current_time - last_time) / dt_hr)))
            step_size = (current_time - last_time) / steps

            for _ in range(steps):
                c_region, c_peripheral = self.step(c_region, c_peripheral, shedding, step_size)

            region_series.append(c_region)
            peripheral_series.append(c_peripheral)
            last_time = current_time

        return region_series, peripheral_series


__all__ = ["TwoCompartmentTransport"]
