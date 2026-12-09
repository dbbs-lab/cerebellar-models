"""
Dynamic validation of a tuned MFM against the SNN on three stimulation protocols. Each
protocol is run in BOTH the SNN and the mean-field model via
:class:`~cerebellar_models.MFM.simulate_mfm.SimulateforValidation`: the SNN protocol drives
the network, and the MFM is driven by the *same* mossy envelope. For every protocol one
figure is saved comparing, per population, the MFM firing-rate time series (mean ± std)
against the SNN PSTH, with quantitative similarity metrics (RMSE, Pearson r, mean rate).

Protocols (all: 500 ms transient discarded):
  - poisson4       poisson_step          @ 4 Hz
  - sinusoidal     sinusoidal_poisson    @ 20 Hz, amplitude 10, frequency 10
  - poisson50      poisson_step          @ 50 Hz

Run the SNN under MPI (plotting on rank 0 only)::

    mpirun -n 8 python 5_simulate_MFM/run_validation_protocol.py \
        --gains 4_tuning_MFM/output_MFM_tuning/MFM_Z-_tuned/tuned_gains.json
"""

import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from bsb import MPI

from cerebellar_models.MFM.simulate_mfm import (
    _PLOT_COLOR,
    SimulateforValidation,
    band_label,
)
from cerebellar_models.MFM.utils import cfg, pop_colors

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# self-contained dirs (shared with the orchestrator): analytical TFs, tuned gains and the
# validation outputs come from the same env vars steps 3-4 use, canonical dirs when unset.
TF_DIR = os.environ.get("MFM_AN_DIR", "3_analytical_TFs/output_analytical_TFs")
TUNE_DIR = os.environ.get("MFM_TUNE_DIR", "4_tuning_MFM/output_MFM_tuning")
VAL_DIR = os.environ.get("MFM_VAL_DIR", "5_simulate_MFM/output_MFM_sims")

# populations compared (bottom -> top), each with an SNN PSTH and an MFM time series
TS_POPS = ["GrC", "GoC", "MLI", "PC"]

# (name, protocol, rate, extra protocol params) -- the three requested protocols
PROTOCOLS = [
    ("poisson4", "poisson_step", 4.0, {}),
    ("sinusoidal", "sinusoidal_poisson", 20.0, {"amplitude": 10.0, "frequency": 10.0}),
    ("poisson50", "poisson_step", 50.0, {}),
]


def plot_validation(v, bin_ms, title, out, colors):
    """Rank-0: MFM time series (mean ± std) vs SNN PSTH per population + metrics.

    Merges the former plot_validation.py: the top panel is the mossy drive envelope, then
    one panel per population overlaying the SNN PSTH and the tuned-MFM trace. ``colors`` is
    the microzone-aware population colour map (``pop_colors(microzone)``)."""
    _, start, stop = v.snn.windows[0]  # post-transient analysis window [ms]
    blabel = band_label(v.sim_kwargs["order"])  # what the MFM ±std band represents
    psth = v.snn_psth(bin_ms=bin_ms)
    t_ms, rates, sd = v.run_mfm_timeseries()
    mask = t_ms >= start  # discard the MFM leading transient

    fig, axes = plt.subplots(
        len(TS_POPS) + 1, 1, figsize=(10, 2.0 * (len(TS_POPS) + 1)), sharex=True
    )
    # mossy drive envelope (the shared stimulus)
    axes[0].plot(t_ms[mask], v.mossy_envelope(t_ms)[mask], color=_PLOT_COLOR["mossy"], lw=1.0)
    axes[0].set_ylabel("mossy\n[Hz]")
    axes[0].set_title(title)
    axes[0].spines[["top", "right"]].set_visible(False)

    for ax, p in zip(axes[1:], TS_POPS):
        col = colors[p]
        c_ms, c_rate = psth[p]
        r = rates[p]
        ax.fill_between(
            t_ms[mask],
            (r - sd[p])[mask],
            (r + sd[p])[mask],
            color=col,
            alpha=0.2,
            lw=0,
            label=blabel,
        )
        ax.plot(t_ms[mask], r[mask], color=col, lw=1.4, label="MFM")
        ax.step(c_ms, c_rate, where="mid", color=col, lw=1.0, alpha=0.55, label="SNN PSTH")
        m = SimulateforValidation.similarity(t_ms[mask], r[mask], c_ms, c_rate)
        ax.annotate(
            f"RMSE {m['rmse']:.1f} Hz | r {m['pearson']:.2f} | "
            f"MFM {m['mfm_mean']:.0f} vs SNN {m['snn_mean']:.0f} Hz",
            xy=(0.01, 0.97),
            xycoords="axes fraction",
            va="top",
            ha="left",
            fontsize=8,
            color=col,
        )
        ax.set_ylabel(f"{p}\n[Hz]")
        ax.set_xlim(start, stop)
        ax.spines[["top", "right"]].set_visible(False)
    axes[1].legend(fontsize=7, frameon=False, loc="upper right")
    axes[-1].set_xlabel("time [ms]")
    fig.tight_layout()
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"[rank0] saved {out}", flush=True)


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
    ap.add_argument("--sim-duration", type=float, default=3000.0, help="run length [ms]")
    ap.add_argument("--transient", type=float, default=500.0, help="discarded transient [ms]")
    ap.add_argument("--bin-ms", type=float, default=20.0, help="PSTH bin width [ms]")
    ap.add_argument(
        "--order",
        type=int,
        default=1,
        choices=(1, 2),
        help="MFM order for the time series (1 = fast, default)",
    )
    ap.add_argument("--no-simulate", action="store_true", help="skip the SNN run, only (re)plot")
    ap.add_argument("--out-dir", default=os.path.join(VAL_DIR, "validation"))
    args = ap.parse_args()
    os.chdir(REPO_ROOT)
    gains = args.gains or os.path.join(TUNE_DIR, f"MFM_{args.microzone}_tuned", "tuned_gains.json")
    config_path = cfg.circuit(args.microzone)

    for name, protocol, rate, kw in PROTOCOLS:
        out_dir = os.path.join(args.out_dir, f"{args.microzone}_{name}")
        v = SimulateforValidation(
            gains_path=gains,
            config_path=config_path,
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
            if MPI.get_rank() == 0:
                print(f"[all] SNN protocol '{name}' ({protocol} @ {rate:g} Hz, {kw})", flush=True)
            v.snn.simulate()  # collective across ranks

        if MPI.get_rank() == 0:
            try:
                params = ", ".join(f"{k}={val:g}" for k, val in kw.items())
                title = (
                    f"Validation — {protocol} @ {rate:g} Hz"
                    + (f" ({params})" if params else "")
                    + f"  |  {args.microzone}, {args.transient:g} ms transient"
                )
                plot_validation(
                    v,
                    args.bin_ms,
                    title,
                    os.path.join(out_dir, f"validation_{name}.png"),
                    pop_colors(args.microzone),
                )
            except Exception as e:  # never leave the other ranks hanging at the barrier
                print(f"[rank0] plot failed for '{name}': {e}", flush=True)
        MPI.barrier()


if __name__ == "__main__":
    main()
