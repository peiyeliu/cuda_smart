#!/usr/bin/env python3
"""Wall-time speed-up of the GPU arms over our CPU engine on the A100. The paper's Figure 5, redrawn from results/ of this repository.

Run: python repro/figures/fig_gpu_gain.py [--out DIR]   (default DIR: repro/figures/out)
Writes fig_gpu_gain.pdf and fig_gpu_gain.json (the plotted values). With pdflatex on the PATH the text is set as in the paper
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
    "legend.fontsize": 8,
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
BASE = REPO / "results" / "exp-020" / "pod2_a100"
_ap = argparse.ArgumentParser()
_ap.add_argument("--out", default=str(REPO / "repro" / "figures" / "out"))
OUT = Path(_ap.parse_args().out)
OUT.mkdir(parents=True, exist_ok=True)


def med(cell, arm):
    with (BASE / cell / "summary.csv").open() as f:
        for r in csv.DictReader(f):
            if r["arm"] == arm and r["cell"] not in ("cold_w1a_probe", "cold_w1b_probe"):
                return float(r["median_s"])
    raise KeyError((cell, arm))


def main():
    rows = []
    c = med("R1c_chembl100k_19arms", "cpu_d2")
    rows.append((
        "ChEMBL, 100k molecules",
        c / med("R1c_chembl100k_19arms", "gpu_countfilter"),
        c / med("R1c_chembl100k_19arms", "gpu_perpair"),
        None,
    ))
    c = med("R2_zinc_1155", "cpu_d2")
    rows.append((
        "Drug-like ZINC20, 10M, 1,155 patterns",
        c / med("R2_zinc_1155", "gpu_countfilter"),
        c / med("R2_zinc_1155", "gpu_perpair"),
        None,
    ))
    c = med("R2_zinc_pains", "cpu_d2")
    rows.append((
        "Drug-like ZINC20, 10M, 480 PAINS",
        c / med("R2_zinc_pains", "gpu_countfilter"),
        c / med("R2_zinc_pains", "gpu_perpair"),
        None,
    ))
    c = med("R2_er", "cpu_d2")
    rows.append((
        "Ehrlich and Rarey, 115k",
        c / med("R2_er", "gpu_countfilter"),
        c / med("R2_er", "gpu_perpair"),
        None,
    ))
    rows.append((
        "Cold start, medchem",
        None,
        None,
        med("R4_cold_w1a_ph3", "h_CE_d2_w1a") / med("R4_cold_w1a_ph3", "h_G_w1a"),
    ))
    rows.append((
        "Cold start, rd_filters",
        None,
        None,
        med("R4_cold_w1b", "h_CE_d2_w1b") / med("R4_cold_w1b", "h_G_w1b"),
    ))
    # Warm settings first (descending +CountFilter speed-up), then cold starts
    rows.sort(key=lambda r: -(r[1] if r[1] is not None else r[3] - 100))

    fig, ax = plt.subplots(figsize=(5.7, 2.85))
    n = len(rows)

    # Subtle background tint for CPU-faster region (x < 1) per F.13
    ax.axvspan(0.5, 1.0, color="#f2f3f5", zorder=0)
    ax.axvline(1.0, color="black", linewidth=0.85, zorder=2)

    for i, (lab, cf, pp, cold) in enumerate(rows):
        y = n - 1 - i
        if cf is not None:
            ax.plot(
                cf, y + 0.14, "o", color="#1b76d2", markersize=5.2,
                label="+CountFilter" if i == 0 else None, zorder=4,
            )
            ha_cf = "right" if cf < 1.0 else "left"
            x_cf = cf / 1.08 if cf < 1.0 else cf * 1.08
            ax.text(x_cf, y + 0.14, f"{cf:.2f}x", va="center", ha=ha_cf, fontsize=8.2, color="black")

            ax.plot(
                pp, y - 0.16, "s", color="#dc8969", markersize=4.8,
                label="per-pair" if i == 0 else None, zorder=4,
            )
            ha_pp = "right" if pp < 1.0 else "left"
            x_pp = pp / 1.08 if pp < 1.0 else pp * 1.08
            ax.text(x_pp, y - 0.16, f"{pp:.2f}x", va="center", ha=ha_pp, fontsize=8.2, color="black")
        else:
            ax.plot(
                cold, y, "D", color="#483e8c", markersize=5.0,
                label="GPU pipeline (cold start)" if lab.endswith("medchem") else None,
                zorder=4,
            )
            ax.text(cold * 1.08, y, f"{cold:.2f}x", va="center", ha="left", fontsize=8.2, color="black")

    # Subtle separator between prepared-library and cold-start rows
    ax.axhline(1.5, color="#888888", linestyle=":", linewidth=0.6, zorder=1)

    ax.set_yticks(range(n))
    ax.set_yticklabels([r[0] for r in rows][::-1])
    ax.set_xscale("log")
    ax.set_xlim(0.5, 7.2)
    ax.set_xticks([0.5, 1, 2, 4])
    ax.set_xticklabels(["0.5", "1", "2", "4"])
    ax.minorticks_off()
    ax.set_xlabel("GPU speed-up over compiled CPU engine (A100, CPU wall time / GPU wall time)")
    ax.grid(True, axis="x", linestyle="--", linewidth=0.45, alpha=0.45, color="#888888", zorder=1)
    ax.set_ylim(-0.6, n - 0.35)

    # Clear directional cue at top of axis (F.1)
    ax.text(0.71, n - 0.18, "CPU faster", ha="center", va="bottom", fontsize=8, color="black")
    ax.text(2.6, n - 0.18, "GPU faster", ha="center", va="bottom", fontsize=8, color="black")

    h, l = ax.get_legend_handles_labels()
    order = [l.index(k) for k in ("+CountFilter", "per-pair", "GPU pipeline (cold start)")]
    ax.legend(
        [h[i] for i in order], [l[i] for i in order],
        frameon=False, loc="lower right", handletextpad=0.4, labelspacing=0.3,
    )

    out_pdf = OUT / "fig_gpu_gain.pdf"
    fig.savefig(out_pdf, bbox_inches="tight", pad_inches=0.02)
    (OUT / "fig_gpu_gain.json").write_text(json.dumps([list(r) for r in rows], indent=1))
    print(f"Wrote {out_pdf}")


if __name__ == "__main__":
    main()
