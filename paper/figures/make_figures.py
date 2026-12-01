"""Generate the paper's transfer-comparison schematic and coefficient-bound plot."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from math import sqrt


OUT = Path(__file__).resolve().parent
BLUE = "#0072B2"
SKY = "#56B4E9"
ORANGE = "#E69F00"
GREEN = "#009E73"
INK = "#253746"
PALE = "#F4F8FA"
LOW = 0.0407176402
HIGH = 0.0407176581


def set_style():
    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["DejaVu Serif"],
            "mathtext.fontset": "cm",
            "font.size": 10,
            "axes.labelcolor": INK,
            "text.color": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "savefig.facecolor": "white",
            "figure.facecolor": "white",
        }
    )


def schematic():
    fig, ax = plt.subplots(figsize=(8.1, 2.65))
    ax.set_xlim(0, 8.1)
    ax.set_ylim(0, 2.65)
    ax.axis("off")
    ax.text(
        4.05,
        2.38,
        "One comparison controls the full transfer sequence",
        ha="center",
        va="center",
        fontsize=13,
        fontweight="bold",
    )

    boxes = [
        (0.15, 0.86, 1.7, 1.0, BLUE, "Continuum saddle\nall transfers\nfinite coupling"),
        (2.2, 0.86, 1.7, 1.0, SKY, "Transfer envelope\n$K_j < F_j/(1+d j)$"),
        (4.25, 0.86, 1.7, 1.0, ORANGE, "Scalar gamma model\ncomparison\ncoefficient $C_1$"),
        (6.3, 0.86, 1.7, 1.0, GREEN, "Strict ceiling\nfor finite $\\lambda$\nlimit as $\\lambda\\to\\infty$"),
    ]
    for x, y, width, height, color, label in boxes:
        patch = FancyBboxPatch(
            (x, y),
            width,
            height,
            boxstyle="round,pad=0.08,rounding_size=0.10",
            linewidth=1.2,
            edgecolor=color,
            facecolor=PALE,
        )
        ax.add_patch(patch)
        ax.text(x + width / 2, y + height / 2, label, ha="center", va="center", fontsize=8.7)
    for x0, x1 in ((1.87, 2.18), (3.92, 4.23), (5.97, 6.28)):
        ax.add_patch(
            FancyArrowPatch(
                (x0, 1.36),
                (x1, 1.36),
                arrowstyle="-|>",
                mutation_scale=12,
                linewidth=1.2,
                color=INK,
            )
        )
    fig.savefig(OUT / "ceiling_schematic.pdf", bbox_inches="tight")
    fig.savefig(OUT / "ceiling_schematic.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


def finite_coupling_bound():
    fig, (ax, ax_interval) = plt.subplots(
        1,
        2,
        figsize=(8.2, 3.5),
        gridspec_kw={"width_ratios": [1.75, 1]},
    )
    x_values = [10 ** (-3 + 6 * i / 300) for i in range(301)]
    alpha = HIGH
    bound = [2 * alpha / (1 + sqrt(1 + 4 * alpha / x)) for x in x_values]
    ax.semilogx(
        x_values,
        bound,
        color=BLUE,
        linewidth=2.4,
        label="Conservative envelope",
    )
    ax.axhline(
        HIGH,
        color=GREEN,
        linewidth=1.2,
        linestyle="--",
        label="Certified upper endpoint",
    )
    ax.set_xlim(1e-3, 1e3)
    ax.set_ylim(0, 0.045)
    ax.set_xlabel(r"Dimensionless coupling, $x=\lambda(\omega_D/E)^2$", labelpad=7)
    ax.set_ylabel(r"Upper envelope for $k_BT_{\rm lin}/E$", labelpad=7)
    ax.grid(color="#D9E2E8", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#8193A0")
    ax.spines["bottom"].set_color("#8193A0")
    ax.legend(loc="lower right", frameon=False, fontsize=8.5)

    ax_interval.set_xlim(LOW - 3e-9, HIGH + 3e-9)
    ax_interval.set_ylim(-0.55, 0.55)
    ax_interval.set_yticks([])
    ax_interval.set_title("Certified interval", fontsize=9.5, pad=8)
    ax_interval.fill_between([LOW, HIGH], [-0.10, -0.10], [0.10, 0.10], color=GREEN, alpha=0.20)
    ax_interval.hlines(0, LOW, HIGH, color=GREEN, linewidth=2)
    ax_interval.scatter([LOW, HIGH], [0, 0], color=GREEN, s=24, zorder=3)
    ax_interval.set_xticks([LOW, HIGH], labels=[f"{LOW:.10f}", f"{HIGH:.10f}"])
    ax_interval.tick_params(axis="x", length=0, pad=7, labelsize=7.5)
    ax_interval.set_xlabel(r"Ceiling coefficient, $C_1/(2\pi)$", labelpad=7, fontsize=9)
    ax_interval.grid(axis="x", color="#D9E2E8", linewidth=0.8)
    ax_interval.set_axisbelow(True)
    ax_interval.spines["top"].set_visible(False)
    ax_interval.spines["right"].set_visible(False)
    ax_interval.spines["left"].set_visible(False)
    ax_interval.spines["bottom"].set_color("#8193A0")
    fig.tight_layout()
    fig.savefig(OUT / "coefficient_bound.pdf", bbox_inches="tight")
    fig.savefig(OUT / "coefficient_bound.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


def main():
    set_style()
    schematic()
    finite_coupling_bound()


if __name__ == "__main__":
    main()
