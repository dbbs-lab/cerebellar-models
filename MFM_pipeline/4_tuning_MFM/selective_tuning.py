"""Re-tune ONLY the Purkinje gains (GrC_to_PC, MLI_to_PC) for a microzone, fixing the
upstream gains to those of a reference microzone.

Rationale: GrC/GoC/MLI TFs are microzone-independent, so their gains should be shared;
only the PC TF differs between Z-/Z+, so only the PC-input gains should be re-tuned.
This keeps GrC/GoC/MLI identical (and well-fit) across microzones and avoids the
multi-objective knee sacrificing MLI when the PC target changes.

Flag-driven (no CLI): GENERATE_TARGETS rebuilds the SNN targets (+ plot) for MICROZONE,
then re-tunes. Needs the reference microzone already tuned (REF_GAINS).

Usage:  python 4_tuning_MFM/selective_tuning.py          # defaults Z+ sharing Z-
"""

import json
import os

import numpy as np

# plot_solution is incorporated in tune_mfm (single plotting implementation)
from tune_mfm import plot_solution

from cerebellar_models.MFM.tuning_MFM import BuildTargetsSNN, TuningMFM
from cerebellar_models.MFM.utils import cfg

# ------------------------------- config (edit; no CLI) ---------------------- #
GENERATE_TARGETS = os.environ.get("MFM_GENERATE_TARGETS", "1") not in ("0", "false", "False")
N_CORE = 14
MICROZONE = os.environ.get("MFM_MICROZONE", "Z+")  # PC-only microzone
REF = os.environ.get("MFM_REF_MICROZONE", "Z-")  # upstream shared from here

# runs from ANY cwd: I/O anchored (absolute) to MFM_pipeline/, scaffold via build_models_cwd()
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # MFM_pipeline/
TF_DIR = os.environ.get("MFM_AN_DIR", os.path.join(BASE, "3_analytical_TFs/output_analytical_TFs"))
TUNE = os.environ.get("MFM_TUNE_DIR", os.path.join(BASE, "4_tuning_MFM/output_MFM_tuning"))
TARGETS_DIR = os.environ.get(
    "MFM_TARGETS_DIR", os.path.join(BASE, "4_tuning_MFM/output_SNN_targets")
)

UPSTREAM = [
    "mf_to_GrC",
    "GoC_to_GrC",
    "mf_to_GoC",
    "GrC_to_GoC",
    "GoC_to_GoC",
    "GrC_to_MLI",
    "MLI_to_MLI",
]  # microzone-independent -> fixed to REF
# free: GrC_to_PC, MLI_to_PC  (the only gains that should depend on the PC microzone)


if __name__ == "__main__":
    TARGETS = f"{TARGETS_DIR}/snn_targets_{MICROZONE}.json"
    OUT = f"{TUNE}/MFM_{MICROZONE}_tuned"
    REF_GAINS = f"{TUNE}/MFM_{REF}_tuned/tuned_gains.json"

    if GENERATE_TARGETS:
        print(f"[targets] building SNN targets {MICROZONE} (+ plot) -> {TARGETS_DIR}", flush=True)
        os.makedirs(TARGETS_DIR, exist_ok=True)
        mf = np.arange(4, 81, 4)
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
        b.save(TARGETS)

    ref = json.load(open(REF_GAINS))["gains"]
    override = {k: (ref[k] * 0.999, ref[k] * 1.001) for k in UPSTREAM}  # pin upstream to REF
    print(
        f"[{MICROZONE}] upstream fixed from {REF}:",
        {k: round(ref[k], 2) for k in UPSTREAM},
        flush=True,
    )

    t = TuningMFM(
        TARGETS,
        tf_dir=TF_DIR,
        microzone=MICROZONE,
        mode="gains",
        objective="rmse_intercepts",
        use_plv=False,
        eval_drives=(4,) + tuple(range(8, 81, 8)),
        gain_bounds=(0.2, 3.0),
        gain_bounds_override=override,
        reg_lambda=0.0,
        order=1,
        sim_len=0.5,
        n_cpu=N_CORE,
        output_dir=OUT,
    )  # no L2 on PC gains
    path, gains = t.run(pop_size=32, n_gen=60, period=10, ftol=0.005, plot_every=60, seed=1)
    print("tuned gains:", {k: round(v, 2) for k, v in gains.items()}, flush=True)

    rmses = plot_solution(OUT, TF_DIR, microzone=MICROZONE, targets=TARGETS)
    print("RMSE:", {k: round(v, 1) for k, v in rmses.items()}, flush=True)
    print("ALL DONE", flush=True)
