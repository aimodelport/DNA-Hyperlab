"""3D DNA double-helix visualization for educational use."""

from __future__ import annotations

from math import cos, pi, sin

import matplotlib.pyplot as plt

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
BASE_COLORS = {
    "A": "#1f77b4",
    "T": "#ff7f0e",
    "C": "#2ca02c",
    "G": "#d62728",
}


def plot_dna_helix(
    sequence: str,
    save_path: str | None = None,
    show_plot: bool = True,
    label_every: int = 1,
) -> None:
    """Create a richer 3D DNA helix with base-pair labels and rails."""
    if not sequence:
        raise ValueError("Sequence cannot be empty.")

    sequence = sequence.upper()
    invalid = {base for base in sequence if base not in COMPLEMENT}
    if invalid:
        bad = ", ".join(sorted(invalid))
        raise ValueError(f"Invalid DNA base(s): {bad}")

    radius = 1.2
    rise_per_base = 0.34
    bases_per_turn = 10.5
    twist = (2 * pi) / bases_per_turn

    x1, y1, z1 = [], [], []
    x2, y2, z2 = [], [], []
    colors1, colors2 = [], []

    for i, base in enumerate(sequence):
        angle = i * twist
        z = i * rise_per_base

        x_a = radius * cos(angle)
        y_a = radius * sin(angle)
        x_b = radius * cos(angle + pi)
        y_b = radius * sin(angle + pi)

        x1.append(x_a)
        y1.append(y_a)
        z1.append(z)
        x2.append(x_b)
        y2.append(y_b)
        z2.append(z)
        colors1.append(BASE_COLORS[base])
        colors2.append(BASE_COLORS[COMPLEMENT[base]])

    fig = plt.figure(figsize=(12, 8))
    ax = fig.add_subplot(111, projection="3d")

    # Backbone splines.
    ax.plot(x1, y1, z1, color="#3b7dd8", linewidth=2.4, alpha=0.95, label="Backbone 5'->3'")
    ax.plot(x2, y2, z2, color="#f48b33", linewidth=2.4, alpha=0.95, label="Backbone 3'->5'")

    # Base "atoms" as colored spheres.
    ax.scatter(x1, y1, z1, c=colors1, s=36, depthshade=True)
    ax.scatter(x2, y2, z2, c=colors2, s=36, depthshade=True)

    for i, base in enumerate(sequence):
        # Hydrogen-bond connector line between paired bases.
        bond_color = "#6e6e6e" if i % 2 == 0 else "#8a8a8a"
        ax.plot(
            [x1[i], x2[i]],
            [y1[i], y2[i]],
            [z1[i], z2[i]],
            color=bond_color,
            alpha=0.55,
            linewidth=1.1,
        )

        # Label base pairs; skip labels for long sequences to avoid unreadable clutter.
        if label_every > 0 and i % label_every == 0:
            base_l = base
            base_r = COMPLEMENT[base]
            pair_color = BASE_COLORS[base_l]
            pair_text = f"{i + 1}:{base_l}-{base_r}"
        else:
            pair_text = None

        mid_x = (x1[i] + x2[i]) / 2
        mid_y = (y1[i] + y2[i]) / 2
        mid_z = z1[i]
        if pair_text:
            ax.text(mid_x, mid_y, mid_z, pair_text, fontsize=7.5, color=pair_color)

    ax.set_title("DNA Double Helix Model (Enhanced)")
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_zlabel("Z (nm scale)")
    ax.legend(loc="upper right")
    ax.grid(True, alpha=0.3)
    ax.view_init(elev=22, azim=42)

    if save_path:
        plt.savefig(save_path, dpi=200, bbox_inches="tight")

    if show_plot:
        plt.show()
    else:
        plt.close(fig)

