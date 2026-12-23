"""Recreate the README figure from the distributed enthalpy table."""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from benchmark import compare, read_points

ROOT = Path(__file__).resolve().parent
COLORS = {"2H": "#e9ab44", "3R": "#167f88", "3H_b": "#424785", "tie": "#b9c3cf"}
INK = "#16263f"
MUTED = "#485e75"


def draw():
    scores, comparisons = compare(read_points(ROOT / "data" / "relative_enthalpies.tsv"))
    scores.sort(key=lambda s: (-s["hits"], s["mae_meV_atom"]))
    pressures = sorted({r["pressure_GPa"] for r in comparisons})
    choices = {(r["model"], r["pressure_GPa"]): r["model_min"] for r in comparisons}
    choices.update({("DFT", r["pressure_GPa"]): r["dft_min"] for r in comparisons})

    fig, ax = plt.subplots(figsize=(13.2, 6.65))
    fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
    ax.set(xlim=(-8.0, 38.7), ylim=(-2.1, 15.6))
    ax.axis("off")

    def label(x, y, text, size=11, weight="normal", color=INK, align="left"):
        ax.text(x, y, text, color=color, ha=align, va="center",
                fontsize=size, fontweight=weight)

    label(-7.3, 14.5, "Lowest-enthalpy MoS₂ structure by pressure", 19, "bold")
    for x, name in [(27.3, "2H"), (30.7, "3R"), (33.95, "3H_b")]:
        ax.add_patch(Rectangle((x, 14.28), 0.63, 0.47, color=COLORS[name]))
        label(x + 0.92, 14.5, name, 11, "bold")

    label(-7.3, 13.25, "Model", 11, "bold", MUTED)
    label(0, 13.25, "Pressure (GPa)", 11, "bold", MUTED)
    label(31.3, 13.25, "Matches", 11, "bold", MUTED, "center")
    label(36, 13.25, "ΔH MAE", 11, "bold", MUTED, "center")
    label(36, 12.53, "meV/atom", 10, color=MUTED, align="center")
    label(31.3, 12.53, "with DFT", 10, color=MUTED, align="center")

    for i, p in enumerate(pressures):
        label(i + 0.5, 12.53, f"{p:g}", 9, color=MUTED, align="center")

    for index, row in enumerate([{"model": "DFT"}] + scores):
        model = row["model"]
        y = 11.57 if index == 0 else 11.03 - index * 0.96
        label(-7.3, y, model, 11, "bold" if index == 0 else "normal")
        for i, p in enumerate(pressures):
            color = COLORS[choices[model, p]]
            ax.add_patch(Rectangle((i + 0.025, y - 0.397), 0.95, 0.794, fc=color))
        if index:
            best_hits = row["hits"] == max(s["hits"] for s in scores)
            best_mae = row["mae_meV_atom"] == min(s["mae_meV_atom"] for s in scores)
            for x, text, best in [(31.3, f"{row['hits']}/{row['pressures']}", best_hits),
                                  (36, f"{row['mae_meV_atom']:.2f}", best_mae)]:
                label(x, y, text, 11, "bold" if best else "normal",
                      "#086b70" if best else INK, "center")
    ax.hlines([10.82, -0.46], -7.3, 37.75, colors="#c6d2dc", linewidth=1)
    label(-7.3, -1.26,
          "One column per sampled pressure. Spacing is categorical. MAE uses both enthalpy differences relative to 2H.",
          10.6, color=MUTED)
    output = ROOT / "figures" / "phase_choices.png"
    output.parent.mkdir(exist_ok=True)
    fig.savefig(output, dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    draw()
