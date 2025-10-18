"""Generate a lightweight compartment flow diagram for MicroTumor-AI."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


BOX_STYLE = dict(boxstyle="round,pad=0.02", linewidth=1.5, edgecolor="#1f77b4", facecolor="#e6f2ff")
ARROW_STYLE = dict(arrowstyle="->", mutation_scale=20, linewidth=1.4, color="#333333")


def _add_box(ax, xy: tuple[float, float], text: str, width: float = 1.6, height: float = 0.9) -> None:
    """Draw a labeled box at the specified coordinates."""
    box = FancyBboxPatch(xy, width, height, **BOX_STYLE)
    ax.add_patch(box)
    ax.text(
        xy[0] + width / 2,
        xy[1] + height / 2,
        text,
        fontsize=11,
        ha="center",
        va="center",
        color="#1f3b63",
        wrap=True,
    )


def _add_arrow(
    ax,
    start: tuple[float, float],
    end: tuple[float, float],
    text: str | None = None,
    text_offset: tuple[float, float] = (0.0, 0.15),
) -> None:
    """Draw an arrow and optional annotation."""
    arrow = FancyArrowPatch(start, end, **ARROW_STYLE)
    ax.add_patch(arrow)
    if text:
        ax.text(
            (start[0] + end[0]) / 2 + text_offset[0],
            (start[1] + end[1]) / 2 + text_offset[1],
            text,
            fontsize=10,
            ha="center",
            va="center",
            color="#333333",
        )


def build_diagram(output_path: Path) -> Path:
    """Create the compartment diagram and save it to output_path."""
    output_path.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(9, 4))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 4)
    ax.axis("off")

    _add_box(ax, (0.6, 1.6), "Microtumor\n(shedding source)")
    _add_box(ax, (3.2, 1.6), "Regional Vein\n(high-content sample)")
    _add_box(ax, (5.8, 1.6), "Systemic Mixing\n(peripheral blood)")
    _add_box(ax, (8.4, 1.6), "Clearance\n(organs / decay)")

    _add_arrow(ax, (2.2, 2.05), (3.2, 2.05), "shedding rate")
    _add_arrow(ax, (4.8, 2.05), (5.8, 2.05), "dilution")
    _add_arrow(ax, (7.4, 2.05), (8.4, 2.05), "clearance")

    _add_arrow(ax, (3.6, 1.5), (3.6, 0.6), "Sample A")
    _add_arrow(ax, (6.4, 1.5), (6.4, 0.6), "Sample B", text_offset=(0.0, -0.2))

    ax.text(
        3.6,
        0.4,
        "Tumor-draining draw",
        fontsize=9,
        ha="center",
        color="#555555",
    )
    ax.text(
        6.4,
        0.4,
        "Peripheral draw",
        fontsize=9,
        ha="center",
        color="#555555",
    )

    fig.tight_layout()
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)

    return output_path


def main() -> None:
    """Entry point for CLI usage."""
    default_path = Path("docs/assets/compartment_diagram.png")
    path = build_diagram(default_path)
    print(f"Saved compartment diagram to {path}")


if __name__ == "__main__":
    main()
