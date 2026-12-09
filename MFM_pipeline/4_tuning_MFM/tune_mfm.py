"""Build (optionally) the SNN response-curve targets and tune the MFM per-connection
gains for one microzone, then plot the tuned MFM vs the SNN. Flag-driven, no CLI:

  GENERATE_TARGETS  rebuild the SNN targets (+ plot) from the SNN recordings, then tune
  N_CORE            parallel workers for the NSGA-II tuning
  MICROZONE         "Z-" = full 9-gain tune (Z+ is PC-only -> selective_tuning.py)

Final no-PLV recipe: objective rmse_intercepts, subcritical GrC_to_GoC<=1.35, L2 gain
regularisation, 1st-order MFM. Outputs -> output_MFM_tuning/MFM_<mz>_tuned/.
Dynamic validation lives in 5_simulate_MFM (not here).
"""

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from cerebellar_models.MFM.simulate_mfm import MeanFieldSimulation
from cerebellar_models.MFM.tuning_MFM import (
    DEFAULT_CI_VEC,
    DEFAULT_NETWORK_SIZES,
    MFM_POPS,
    BuildTargetsSNN,
    TuningMFM,
    default_cell_names,
)
from cerebellar_models.MFM.utils import cfg, pop_colors

# ------------------------------- config (edit; no CLI) ---------------------- #
GENERATE_TARGETS = os.environ.get("MFM_GENERATE_TARGETS", "1") not in ("0", "false", "False")
N_CORE = 14  # parallel workers for the tuning
MICROZONE = os.environ.get("MFM_MICROZONE", "Z-")
POP_SIZE = int(os.environ.get("MFM_POP_SIZE", 32))  # NSGA population (denser front = larger)
N_GEN = int(os.environ.get("MFM_N_GEN", 120))

# Runs from ANY cwd: I/O dirs are anchored (absolute) to MFM_pipeline/ via __file__, the
# shared data come from cfg (absolute), and the scaffold bootstrap is handled inside the
# package by build_models_cwd() -- so no os.chdir here.
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # MFM_pipeline/
TF_DIR = os.environ.get("MFM_AN_DIR", os.path.join(BASE, "3_analytical_TFs/output_analytical_TFs"))
OUT = os.environ.get("MFM_TUNE_DIR", os.path.join(BASE, "4_tuning_MFM/output_MFM_tuning"))
# SNN targets (json + plots) live in their own folder
TARGETS_DIR = os.environ.get(
    "MFM_TARGETS_DIR", os.path.join(BASE, "4_tuning_MFM/output_SNN_targets")
)

# final no-PLV tuning recipe
GAIN_LO, GAIN_HI = 0.2, 3.0
SUBCRITICAL_CAP = 1.35
REG_LAMBDA = 0.02
EVAL_DRIVES = (4,) + tuple(range(8, 81, 8))  # include the 4 Hz knee so the intercept is seen
MF_MIN, MF_MAX, MF_STEP = 4, 80, 4


def plot_solution(run_dir, tf_dir, microzone="Z-", title=None, targets=None, use_plv=False):
    """Tuned MFM (solid, cell colour) vs SNN (light mean line + continuous std band in
    the same colour), one panel per population. Returns the per-pop RMSE dict."""
    targets = targets or os.path.join(TARGETS_DIR, f"snn_targets_{microzone}.json")
    tg = json.load(open(targets))
    drives = np.arange(4, 84, 4.0)
    col = pop_colors(microzone)

    gpath = os.path.join(run_dir, "tuned_gains.json")
    apath = os.path.join(run_dir, "tuned_alphas.json")
    is_gain = os.path.exists(gpath)
    data = json.load(open(gpath if is_gain else apath))
    params = data.get("gains" if is_gain else "alphas", data)

    s = MeanFieldSimulation.from_analytical_tfs(
        default_cell_names(microzone),
        DEFAULT_NETWORK_SIZES,
        DEFAULT_CI_VEC,
        tf_dir=tf_dir,
        order=1,
        sim_len=0.5,
        dt=1e-4,
        seed=0,
    )
    for tf in s.tfs.values():
        tf.use_plv = use_plv
    (s.set_gains if is_gain else s.set_alphas)(params)
    c = s.response_curve(drives)

    fig, ax = plt.subplots(1, 4, figsize=(15, 3.4), sharex=True, sharey=True)
    rmses = {}
    ymax = 0.0
    for axk, p in zip(ax, MFM_POPS):
        cp = col[p]
        mfx = np.array(tg[p]["mf"])
        snn = np.array(tg[p]["fr_mean"])
        sd = np.array(tg[p]["fr_std"])
        rmse = float(np.sqrt(np.mean((np.interp(mfx, drives, c[p]) - snn) ** 2)))
        rmses[p] = rmse
        ymax = max(ymax, float((snn + sd).max()), float(np.max(c[p])))
        # SNN: mean ± std as points (low alpha, same cell colour)
        axk.errorbar(
            mfx,
            snn,
            yerr=sd,
            fmt="o",
            color=cp,
            alpha=0.35,
            ms=4.5,
            mec="white",
            mew=0.5,
            ecolor=cp,
            elinewidth=1.0,
            capsize=2,
            label="SNN",
        )
        # MFM tuned: solid, same colour
        axk.plot(drives, c[p], "-", color=cp, lw=2.4, label="MFM")
        axk.set_title(f"{p} (RMSE {rmse:.1f})", color=cp, fontweight="bold")
        axk.set_xlabel("mossy drive [Hz]")
        axk.spines[["top", "right"]].set_visible(False)
        print(f"    RMSE {p} = {rmse:.1f}", flush=True)
    ax[0].set_ylabel("firing [Hz]")
    ax[0].legend(fontsize=7, frameon=False)
    # shared y-lim on all panels + x-lim tight between min and max mossy drive
    mf0 = np.array(tg[MFM_POPS[0]]["mf"])
    ax[0].set_ylim(0, ymax * 1.05)
    ax[0].set_xlim(mf0.min(), mf0.max())
    fig.suptitle(title or f"MFM {microzone} tuned vs SNN")
    fig.tight_layout()
    out = os.path.join(run_dir, "tuned_vs_snn.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print("saved -> " + out, flush=True)
    return rmses


if __name__ == "__main__":
    targets_path = os.path.join(TARGETS_DIR, f"snn_targets_{MICROZONE}.json")

    if GENERATE_TARGETS:
        print(f"[targets] building SNN targets {MICROZONE} (+ plot) -> {TARGETS_DIR}", flush=True)
        os.makedirs(TARGETS_DIR, exist_ok=True)
        mf = np.arange(MF_MIN, MF_MAX + 1, MF_STEP)
        b = BuildTargetsSNN(
            config_path=cfg.circuit(MICROZONE),
            scaffold_path=cfg.scaffold,
            snn_output_path=cfg.snn_dir(MICROZONE),
            mf_stims=mf,
            tf_json=cfg.tf_dict,
            stim_duration=5000.0,
            transient=500.0,
            output_dir=TARGETS_DIR,
        )
        b.save(targets_path)

    print(f"[tune] {MICROZONE} full 9-gain (N_CORE={N_CORE})", flush=True)
    out_dir = os.path.join(OUT, f"MFM_{MICROZONE}_tuned")
    t = TuningMFM(
        targets_path,
        tf_dir=TF_DIR,
        microzone=MICROZONE,
        mode="gains",
        objective="rmse_intercepts",
        use_plv=False,
        eval_drives=EVAL_DRIVES,
        gain_bounds=(GAIN_LO, GAIN_HI),
        gain_bounds_override={"GrC_to_GoC": (GAIN_LO, SUBCRITICAL_CAP)},
        reg_lambda=REG_LAMBDA,
        order=1,
        sim_len=0.5,
        n_cpu=N_CORE,
        output_dir=out_dir,
    )
    path, gains = t.run(
        pop_size=POP_SIZE, n_gen=N_GEN, period=10, ftol=0.005, plot_every=N_GEN, seed=1
    )
    print("tuned gains:", {k: round(v, 3) for k, v in gains.items()}, flush=True)

    rmses = plot_solution(out_dir, TF_DIR, microzone=MICROZONE, targets=targets_path)
    print("RMSE:", {k: round(v, 1) for k, v in rmses.items()}, flush=True)
    print("ALL DONE", flush=True)
