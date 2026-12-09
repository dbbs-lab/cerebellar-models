"""Compare the SNN response-curve targets of the Z- and Z+ networks.

Reads snn_targets_Z-.json and snn_targets_Z+.json (built by
``tune_mfm.py --step targets --microzone <Z-|Z+>``). The shared upstream
populations (GrC/GoC/MLI) are identical between microzones, so they are drawn
once (in their population colour); only the Purkinje cell differs, so PC shows
both Z- and Z+ in their own microzone colours. -> snn_targets_Zpm_compare.png
"""

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = "4_tuning_MFM/output_SNN_targets"
SHARED = ["GrC", "GoC", "MLI"]  # identical between microzones
# population colours as in plot_paper/fig_suppl_TFs.py (MLI yellow, not orange)
POP_COL = {"GrC": "#c62828", "GoC": "#1565c0", "MLI": (1.00, 0.7435, 0.00)}
# microzone colours as in the paper figures (Z- green, Z+ orange)
ZCOL = {"Z-": "#5cb85c", "Z+": "#f0912b"}


def _draw(ax, t, col, label):
    mf = np.array(t["mf"])
    mean = np.array(t["fr_mean"])
    std = np.array(t["fr_std"])
    ax.fill_between(mf, np.maximum(mean - std, 0.0), mean + std, color=col, alpha=0.15, lw=0)
    ax.plot(mf, t["slope"] * mf + t["intercept"], "-", color=col, lw=1.6, zorder=2)
    ax.plot(mf, mean, "o", color=col, ms=4.5, mec="white", mew=0.5, zorder=3, label=label)


def main():
    zt = {z: json.load(open(os.path.join(OUT, f"snn_targets_{z}.json"))) for z in ZCOL}

    fig, axes = plt.subplots(
        1, len(SHARED) + 1, figsize=(3.2 * (len(SHARED) + 1), 3.3), sharex=True
    )
    axes = np.atleast_1d(axes)
    # shared populations: drawn once (Z- == Z+), in their population colour
    for ax, pop in zip(axes, SHARED):
        t = zt["Z-"][pop]
        _draw(ax, t, POP_COL[pop], f"m={t['slope']:.2f}, q={t['intercept']:.0f}")
        ax.set_title(f"{pop}  (Z−=Z+)", color=POP_COL[pop], fontweight="bold")
        ax.set_xlabel("mossy drive [Hz]")
        ax.legend(fontsize=7, frameon=False, loc="upper left")
        ax.spines[["top", "right"]].set_visible(False)
    # Purkinje cell: the only microzone-dependent population, both overlaid
    axpc = axes[-1]
    for z, col in ZCOL.items():
        t = zt[z]["PC"]
        _draw(axpc, t, col, f"{z}  (m={t['slope']:.2f}, q={t['intercept']:.0f})")
    axpc.set_title("PC", fontweight="bold")
    axpc.set_xlabel("mossy drive [Hz]")
    axpc.legend(fontsize=7, frameon=False, loc="upper left")
    axpc.spines[["top", "right"]].set_visible(False)

    axes[0].set_ylabel("firing rate [Hz]")
    fig.suptitle("SNN response-curve targets — Z− vs Z+ network", fontweight="bold")
    fig.tight_layout()
    out = os.path.join(OUT, "snn_targets_Zpm_compare.png")
    fig.savefig(out, dpi=150)
    print(f"saved {out}")


if __name__ == "__main__":
    main()
