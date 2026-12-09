"""
Paper comparison of the Purkinje-cell validation across microzones: column 1 = PC Z+, column
2 = PC Z-, rows = the three stimulation protocols, all sharing a common y-axis so the two
microzones can be read side by side. Each panel overlays the tuned-MFM PC trace (mean +- std
band) on the SNN PSTH, with the RMSE metric.

Reads back the already-simulated SNN protocols for both microzones (run
``run_validation_protocol.py`` / ``plot_validation_grid.py --simulate`` first). Example::

    python 5_simulate_MFM/plot_pc_comparison.py
"""

import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cerebellar_models.MFM.simulate_mfm import SimulateforValidation, band_label
from cerebellar_models.MFM.utils import cfg, pop_colors

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# self-contained dirs shared with the orchestrator (canonical dirs when the env is unset)
TF_DIR = os.environ.get("MFM_AN_DIR", "3_analytical_TFs/output_analytical_TFs")
TUNE_DIR = os.environ.get("MFM_TUNE_DIR", "4_tuning_MFM/output_MFM_tuning")
VAL_DIR = os.environ.get("MFM_VAL_DIR", "5_simulate_MFM/output_MFM_sims")

# columns: microzone -> default tuned gains
MICROZONES = ["Z+", "Z-"]
DEFAULT_GAINS = {
    mz: os.path.join(TUNE_DIR, f"MFM_{mz}_tuned", "tuned_gains.json") for mz in MICROZONES
}

# rows: (name, protocol, rate, extra params, short label)
PROTOCOLS = [
    ("poisson4", "poisson_step", 4.0, {}, "Tonic 4 Hz"),
    (
        "sinusoidal",
        "sinusoidal_poisson",
        20.0,
        {"amplitude": 10.0, "frequency": 10.0},
        "Oscillatory 10 Hz",
    ),
    ("poisson50", "poisson_step", 50.0, {}, "Step 50 Hz"),
]


def gather(args, mz, name, protocol, rate, kw):
    """Read back the SNN protocol + run the tuned MFM, returning the PC traces."""
    out_dir = os.path.join(args.out_dir, f"{mz}_{name}")
    v = SimulateforValidation(
        gains_path=args.gains[mz],
        config_path=cfg.circuit(mz),
        scaffold_path=args.scaffold,
        rate=rate,
        protocol=protocol,
        microzone=mz,
        tf_dir=args.tf_dir,
        stim_duration=args.sim_duration,
        transient=args.transient,
        order=args.order,
        sim_len=args.sim_duration / 1e3,
        output_dir=out_dir,
        **kw,
    )
    _, start, stop = v.snn.windows[0]
    c_ms, c_rate = v.snn_psth(bin_ms=args.bin_ms)["PC"]
    t_ms, rates, sd = v.run_mfm_timeseries()
    mask = t_ms >= start
    return dict(
        v=v,
        start=start,
        stop=stop,
        t=t_ms,
        mask=mask,
        r=rates["PC"],
        sd=sd["PC"],
        c_ms=c_ms,
        c_rate=c_rate,
    )


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--gains-zp", default=DEFAULT_GAINS["Z+"], help="Z+ tuned_gains.json")
    ap.add_argument("--gains-zm", default=DEFAULT_GAINS["Z-"], help="Z- tuned_gains.json")
    ap.add_argument("--scaffold", default=cfg.scaffold)
    ap.add_argument("--tf-dir", default=TF_DIR, help="analytical-TF dir (env MFM_AN_DIR)")
    ap.add_argument("--sim-duration", type=float, default=3000.0)
    ap.add_argument("--transient", type=float, default=500.0)
    ap.add_argument("--bin-ms", type=float, default=20.0)
    ap.add_argument("--order", type=int, default=1, choices=(1, 2))
    ap.add_argument(
        "--out-dir",
        default=os.path.join(VAL_DIR, "validation"),
        help="parent dir of the per-protocol SNN data (read back)",
    )
    ap.add_argument("--out", default=os.path.join(VAL_DIR, "validation_PC_Zpm.png"))
    args = ap.parse_args()
    args.gains = {"Z+": args.gains_zp, "Z-": args.gains_zm}
    os.chdir(REPO_ROOT)

    nrow, ncol = len(PROTOCOLS), len(MICROZONES)
    fig, axes = plt.subplots(
        nrow,
        ncol,
        figsize=(3.4 * ncol, 1.9 * nrow),
        sharex="col",
        sharey=True,
        constrained_layout=True,
    )

    for j, mz in enumerate(MICROZONES):
        col = pop_colors(mz)["PC"]  # Z+ orange, Z- green
        axes[0, j].set_title(f"PC {mz}", fontsize=12, fontweight="bold", pad=8)
        for i, (name, protocol, rate, kw, label) in enumerate(PROTOCOLS):
            d = gather(args, mz, name, protocol, rate, kw)
            ax = axes[i, j]
            t, mask = d["t"], d["mask"]
            ax.fill_between(
                t[mask],
                (d["r"] - d["sd"])[mask],
                (d["r"] + d["sd"])[mask],
                color=col,
                alpha=0.2,
                lw=0,
                label=band_label(args.order),
            )
            ax.plot(t[mask], d["r"][mask], color=col, lw=1.5, label="MFM")
            ax.step(d["c_ms"], d["c_rate"], where="mid", color=col, lw=1.0, alpha=0.5, label="SNN")
            m = SimulateforValidation.similarity(t[mask], d["r"][mask], d["c_ms"], d["c_rate"])
            ax.annotate(
                f"RMSE {m['rmse']:.1f} Hz",
                xy=(0.03, 0.96),
                xycoords="axes fraction",
                va="top",
                ha="left",
                fontsize=8,
                color=col,
            )
            ax.set_xlim(d["start"], d["stop"])
            ax.spines[["top", "right"]].set_visible(False)

    # row labels (protocol) on the left column, x labels on the bottom row
    for i, (*_, label) in enumerate(PROTOCOLS):
        axes[i, 0].set_ylabel(f"{label}\nPC rate [Hz]")
    for j in range(ncol):
        axes[-1, j].set_xlabel("time [ms]")
    axes[0, 0].legend(fontsize=8, frameon=False, loc="upper right")

    fig.suptitle("Purkinje-cell validation  |  Z+ vs Z-", fontsize=13, fontweight="bold")
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    fig.savefig(args.out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"saved {args.out}", flush=True)


if __name__ == "__main__":
    main()
