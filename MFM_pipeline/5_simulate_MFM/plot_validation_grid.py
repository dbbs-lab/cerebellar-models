"""
Single paper-style validation figure: the three stimulation protocols side by side.

Columns are the protocols, rows are the mossy drive + each population (GrC, GoC, MLI, PC).
Every row shares a common y-axis across the three protocols so the same population can be
read at one glance; within each panel the tuned-MFM trace (mean +- std band) is overlaid on
the SNN PSTH, with RMSE / Pearson r / mean-rate metrics.

Reads back the already-simulated SNN protocols (no NEST run by default); only the MFM time
series and the PSTH are recomputed. Example::

    python 5_simulate_MFM/plot_validation_grid.py \
        --gains 4_tuning_MFM/output_MFM_tuning/MFM_Z-_tuned/tuned_gains.json
"""

import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from cerebellar_models.MFM.simulate_mfm import (
    _PLOT_COLOR,
    SimulateforValidation,
    band_label,
)
from cerebellar_models.MFM.utils import cfg, pop_colors

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# self-contained dirs shared with the orchestrator (canonical dirs when the env is unset)
TF_DIR = os.environ.get("MFM_AN_DIR", "3_analytical_TFs/output_analytical_TFs")
TUNE_DIR = os.environ.get("MFM_TUNE_DIR", "4_tuning_MFM/output_MFM_tuning")
VAL_DIR = os.environ.get("MFM_VAL_DIR", "5_simulate_MFM/output_MFM_sims")

# populations compared (top -> bottom), each with an SNN PSTH and an MFM time series
TS_POPS = ["GrC", "GoC", "MLI", "PC"]

# (name, protocol, rate, extra params, short paper column title)
PROTOCOLS = [
    ("poisson4", "poisson_step", 4.0, {}, "Tonic drive\n4 Hz"),
    (
        "sinusoidal",
        "sinusoidal_poisson",
        20.0,
        {"amplitude": 10.0, "frequency": 10.0},
        "Oscillatory drive\n10 Hz",
    ),
    ("poisson50", "poisson_step", 50.0, {}, "Sustained step\n50 Hz"),
]


def gather(args, name, protocol, rate, kw):
    """Build the validator, (optionally) run the SNN, and return everything the grid needs."""
    out_dir = os.path.join(args.out_dir, f"{args.microzone}_{name}")
    v = SimulateforValidation(
        gains_path=args.gains,
        config_path=cfg.circuit(args.microzone),
        scaffold_path=args.scaffold,
        rate=rate,
        protocol=protocol,
        microzone=args.microzone,
        tf_dir=args.tf_dir,
        stim_duration=args.sim_duration,
        transient=args.transient,
        order=args.order,
        sim_len=args.sim_duration / 1e3,
        output_dir=out_dir,
        **kw,
    )
    if not args.no_simulate:
        v.snn.simulate()
    _, start, stop = v.snn.windows[0]
    psth = v.snn_psth(bin_ms=args.bin_ms)
    t_ms, rates, sd = v.run_mfm_timeseries()
    mask = t_ms >= start
    return dict(v=v, start=start, stop=stop, psth=psth, t=t_ms, rates=rates, sd=sd, mask=mask)


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument(
        "--gains",
        default=None,
        help="tuned_gains.json from tuning_MFM "
        "(default {MFM_TUNE_DIR}/MFM_{microzone}_tuned/tuned_gains.json)",
    )
    ap.add_argument("--microzone", default="Z-", choices=("Z-", "Z+"))
    ap.add_argument("--scaffold", default=cfg.scaffold)
    ap.add_argument("--tf-dir", default=TF_DIR, help="analytical-TF dir (env MFM_AN_DIR)")
    ap.add_argument("--sim-duration", type=float, default=3000.0)
    ap.add_argument("--transient", type=float, default=500.0)
    ap.add_argument("--bin-ms", type=float, default=20.0)
    ap.add_argument("--order", type=int, default=1, choices=(1, 2))
    ap.add_argument(
        "--no-simulate",
        action="store_true",
        default=True,
        help="read back the saved SNN (default); pass --simulate to re-run",
    )
    ap.add_argument("--simulate", dest="no_simulate", action="store_false")
    ap.add_argument(
        "--out-dir",
        default=os.path.join(VAL_DIR, "validation"),
        help="parent dir of the per-protocol SNN data (read back)",
    )
    ap.add_argument(
        "--out",
        default=None,
        help="figure path (default {MFM_VAL_DIR}/validation_grid_{microzone}.png)",
    )
    args = ap.parse_args()
    os.chdir(REPO_ROOT)
    args.gains = args.gains or os.path.join(
        TUNE_DIR, f"MFM_{args.microzone}_tuned", "tuned_gains.json"
    )
    out = args.out or os.path.join(VAL_DIR, f"validation_grid_{args.microzone}.png")

    data = [gather(args, *p[:4]) for p in PROTOCOLS]
    titles = [p[4] for p in PROTOCOLS]

    nrow, ncol = len(TS_POPS) + 1, len(PROTOCOLS)
    fig, axes = plt.subplots(
        nrow,
        ncol,
        figsize=(3.2 * ncol, 1.7 * nrow),
        sharex="col",
        sharey="row",
        constrained_layout=True,
    )
    colors = pop_colors(args.microzone)  # Z- PC green / Z+ PC orange, MLI yellow

    for j, (d, title) in enumerate(zip(data, titles)):
        t, mask = d["t"], d["mask"]
        # top row: shared mossy drive envelope
        ax = axes[0, j]
        ax.plot(t[mask], d["v"].mossy_envelope(t)[mask], color=_PLOT_COLOR["mossy"], lw=1.1)
        ax.set_title(title, fontsize=11, fontweight="bold", pad=8)
        ax.spines[["top", "right"]].set_visible(False)

        for i, pop in enumerate(TS_POPS, start=1):
            ax = axes[i, j]
            col = colors[pop]
            c_ms, c_rate = d["psth"][pop]
            r, sd = d["rates"][pop], d["sd"][pop]
            ax.fill_between(
                t[mask],
                (r - sd)[mask],
                (r + sd)[mask],
                color=col,
                alpha=0.2,
                lw=0,
                label=band_label(args.order),
            )
            ax.plot(t[mask], r[mask], color=col, lw=1.5, label="MFM")
            ax.step(c_ms, c_rate, where="mid", color=col, lw=1.0, alpha=0.5, label="SNN")
            m = SimulateforValidation.similarity(t[mask], r[mask], c_ms, c_rate)
            ax.annotate(
                f"RMSE {m['rmse']:.1f} Hz",
                xy=(0.03, 0.96),
                xycoords="axes fraction",
                va="top",
                ha="left",
                fontsize=7.5,
                color=col,
            )
            ax.set_xlim(d["start"], d["stop"])
            ax.spines[["top", "right"]].set_visible(False)

    # y labels only on the leftmost column, x labels only on the bottom row
    axes[0, 0].set_ylabel("mossy\n[Hz]")
    for i, pop in enumerate(TS_POPS, start=1):
        axes[i, 0].set_ylabel(f"{pop}\n[Hz]")
    for j in range(ncol):
        axes[-1, j].set_xlabel("time [ms]")
    axes[1, 0].legend(fontsize=8, frameon=False, loc="upper right")

    fig.suptitle(f"MFM vs SNN validation  |  {args.microzone}", fontsize=13, fontweight="bold")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"saved {out}", flush=True)


if __name__ == "__main__":
    main()
