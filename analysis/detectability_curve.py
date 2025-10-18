"""Generate a cohort-level detectability curve plot."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from microtumor_ai.simulation import CohortSimulator, PriorConfig


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot ctDNA detectability vs tumor diameter.")
    parser.add_argument(
        "--min-mm",
        type=float,
        default=2.0,
        help="Minimum tumor diameter in millimetres (default: 2.0)",
    )
    parser.add_argument(
        "--max-mm",
        type=float,
        default=8.0,
        help="Maximum tumor diameter in millimetres (default: 8.0)",
    )
    parser.add_argument(
        "--steps",
        type=int,
        default=9,
        help="Number of diameter steps between min and max (default: 9)",
    )
    parser.add_argument(
        "--patients",
        type=int,
        default=50,
        help="Number of simulated patients per diameter (default: 50)",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("analysis/outputs/detectability_curve.png"),
        help="Where to save the plot image.",
    )
    return parser.parse_args()


def build_diameters(min_mm: float, max_mm: float, steps: int) -> np.ndarray:
    return np.linspace(min_mm, max_mm, num=max(2, steps))


def main() -> None:
    args = parse_args()

    diameters = build_diameters(args.min_mm, args.max_mm, args.steps)
    priors = PriorConfig(use_two_compartment=False)
    simulator = CohortSimulator(priors=priors)
    results = simulator.simulate_curve(diameters, n_patients=args.patients)

    detection_rates = [entry["detection_rate"] for entry in results]

    args.output.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(diameters, detection_rates, marker="o", color="#1f77b4")
    ax.set_xlabel("Tumor diameter (mm)")
    ax.set_ylabel("Detection rate")
    ax.set_ylim(0.0, 1.0)
    ax.set_title("ctDNA Detection Probability vs Tumor Diameter")
    ax.grid(True, linestyle="--", alpha=0.4)

    fig.tight_layout()
    fig.savefig(args.output, dpi=200)
    plt.close(fig)

    print(f"Saved detectability curve to {args.output}")


if __name__ == "__main__":
    main()
