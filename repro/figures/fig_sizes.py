#!/usr/bin/env python3
"""Kernel and wall-clock time against catalog size on the H100, full ChEMBL 36. The paper's Figure 4, redrawn from results/ of this repository.

Run: python repro/figures/fig_sizes.py [--out DIR]   (default DIR: repro/figures/out)
Writes fig_sizes.pdf and fig_sizes.json (the plotted values). With pdflatex on the PATH the text is set as in the paper
(Helvetica through pgf); without it matplotlib's default fonts are used."""
import argparse
import csv
import json
import shutil
from pathlib import Path

import matplotlib
TEX = shutil.which("pdflatex") is not None
matplotlib.use("pgf" if TEX else "Agg")
if TEX:
    matplotlib.rcParams.update({
        "pgf.texsystem": "pdflatex",
        "pgf.rcfonts": False,
        "pgf.preamble": (
            r"\usepackage[scaled]{helvet}"
            r"\usepackage[helvet]{sfmath}"
            r"\renewcommand{\familydefault}{\sfdefault}"
        ),
    })
matplotlib.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 9,
    "axes.labelsize": 9,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.5,
    "axes.linewidth": 0.7,
    "text.color": "black",
    "axes.labelcolor": "black",
    "axes.edgecolor": "black",
    "xtick.color": "black",
    "ytick.color": "black",
})
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
BASE = REPO / "results" / "exp-020" / "pod4_h100s1b" / "rc4"
_ap = argparse.ArgumentParser()
_ap.add_argument("--out", default=str(REPO / "repro" / "figures" / "out"))
OUT = Path(_ap.parse_args().out)
OUT.mkdir(parents=True, exist_ok=True)

CELLS = [
    (300, "n300"),
    (600, "n600"),
    (1155, "union1155"),
    (3000, "n3000"),
    (7605, "n7605_a"),
]

# Curated F.40 palette (#dc8969, #1b76d2, black)
ARMS = [
    ("gpu_perpair", "per-pair", "#dc8969", "o"),
    ("gpu_countfilter", "+CountFilter", "#1b76d2", "^"),
    ("gpu_trie", "+Trie", "#000000", "D"),
]

# Small horizontal offset at 7,605 in wall-time panel so min-max bars do not overlap
JITTER_7605 = {
    "gpu_perpair": 7605,
    "gpu_countfilter": 7400,
    "gpu_trie": 7820,
}


def load_data():
    records = {}
    for m, cell in CELLS:
        csv_path = BASE / cell / "R" / "summary.csv"
        with csv_path.open() as f:
            for r in csv.DictReader(f):
                records.setdefault(r["arm"], []).append({
                    "m": m,
                    "kern": float(r["info_kernel_ms"]) / 1000.0,
                    "wall": float(r["median_s"]),
                    "lo": float(r["min_s"]),
                    "hi": float(r["max_s"]),
                })
    return records


def main():
    records = load_data()

    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.55), gridspec_kw={"wspace": 0.28})

    for ax, key, ylab in [
        (axes[0], "kern", "Kernel time (s)"),
        (axes[1], "wall", "Wall-clock time (s)"),
    ]:
        for arm, label, color, mk in ARMS:
            pts = sorted(records[arm], key=lambda d: d["m"])
            xs = [
                JITTER_7605[arm] if (key == "wall" and p["m"] == 7605) else p["m"]
                for p in pts
            ]
            ys = [p[key] for p in pts]
            ax.plot(
                xs, ys, color=color, marker=mk, markersize=4.6,
                linestyle="-", linewidth=1.2, label=label, zorder=3,
            )
            if key == "wall":
                ax.vlines(
                    xs, [p["lo"] for p in pts], [p["hi"] for p in pts],
                    color=color, linewidth=0.85, zorder=2,
                )

        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(240, 10200)
        ax.set_xticks([300, 600, 1155, 3000, 7605])
        ax.set_xticklabels(["300", "600", "1,155", "3,000", "7,605"])
        ax.minorticks_off()
        if key == "kern":
            ax.set_ylim(0.82, 140)
            ticks = [1, 3, 10, 30, 100]
        else:
            ax.set_ylim(1.5, 320)
            ticks = [3, 10, 30, 100, 300]
        ax.set_yticks(ticks)
        ax.set_yticklabels([str(t) for t in ticks])
        ax.set_xlabel("Catalog size (patterns)")
        ax.set_ylabel(ylab)
        ax.grid(True, linestyle="--", linewidth=0.45, alpha=0.45, color="#888888", zorder=0)

    axes[0].legend(
        frameon=False, loc="upper left",
        handlelength=1.8, labelspacing=0.3, borderaxespad=0.35,
    )

    out_pdf = OUT / "fig_sizes.pdf"
    fig.savefig(out_pdf, bbox_inches="tight", pad_inches=0.02)
    (OUT / "fig_sizes.json").write_text(json.dumps({a: records[a] for a, _, _, _ in ARMS}, indent=1))
    print(f"Wrote {out_pdf}")


if __name__ == "__main__":
    main()
