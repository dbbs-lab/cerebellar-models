"""Full MFM construction pipeline (no-PLV), both microzones (Z- and Z+), end to end.

Everything runs with use_plv=False (aligned no-PLV):
  1) numerical TFs  -> 2_numerical_TFs/output_TFs
       GrC, GoC, BC, SC (circuit_Z-, microzone-independent) + PC_Z- (circuit_Z-)
       and PC_Z+ (circuit_Z+, $imports Z- and overrides PC EGLIF)
  2) MLI = count-weighted basket + stellate
  3) analytical TFs -> 3_analytical_TFs/output_analytical_TFs
       delegated to the per-cell fitting_*.py scripts (single source of truth for
       the per-cell POLY_ORDER config: GrC order 1, the rest order 2)
  4) gain tuning    -> 4_tuning_MFM/output_MFM_tuning/MFM_{Z-,Z+}_tuned
       Z-: full 9-gain tuning (tune_mfm.py); Z+: PC-only, upstream shared from Z-
       (selective_tuning.py). Each script rebuilds its SNN targets (GENERATE_TARGETS)
       and plots the tuned-vs-SNN result.
  5) validation     -> output/validation (RUN_VALIDATION)
       For each microzone, run the three stimulation protocols (poisson 4 Hz, sinusoidal
       10 Hz, poisson 50 Hz) in the SNN and the tuned MFM (run_validation_protocol.py:
       per-protocol figures + SNN data), then the combined grid (plot_validation_grid.py,
       validation_grid_{mz}.png) and the cross-microzone Purkinje comparison
       (plot_pc_comparison.py, validation_PC_Zpm.png). All figures use the shared colour
       convention (mossy fuchsia, PC Z- green / Z+ orange).

Prerequisite: the SNN response-curve recordings must exist; their location is read from
config.json (cfg.snn_dir, default 1_snn_simulations/snn_sims_mfm_<mz>). The targets are
rebuilt by the tuning scripts, not required upfront.

Set REGEN_NUMERICAL=False to reuse the existing no-PLV numerical TFs (fast: only
re-fit analytical + re-tune); they are deterministic so this reproduces the saved
state, while regenerating the numerical TFs re-measures them from the SNN (~hours).
Set RUN_VALIDATION=False to skip step 5 (it runs fresh SNN protocols, ~slow); for speed
it can be launched under MPI standalone (see 5_simulate_MFM/run_validation_protocol.py).

Run from anywhere:  python MFM_pipeline/run_mfm_construction_full.py
"""

import os
import subprocess
import sys

import numpy as np

# Runs from ANY cwd: this file is MFM_pipeline/run_mfm_construction_full.py, so BASE is its
# own folder. All step paths are anchored (absolute) to BASE and shared data come from cfg;
# the scaffold bootstrap is handled inside the package by build_models_cwd() -- no chdir.
BASE = os.path.dirname(os.path.abspath(__file__))  # MFM_pipeline/

from cerebellar_models.MFM.numerical_tf import (
    NumericalTransferFunction,
    NumericalTransferFunctionSimulator,
)
from cerebellar_models.MFM.utils import cfg

REGEN_NUMERICAL = True
RUN_VALIDATION = True  # step 5: validate the tuned MFM vs the SNN on the three protocols
# The SNN response-curve recordings (prerequisite) are read via config.json (cfg.snn_dir);
# the tuning scripts rebuild their targets themselves (their GENERATE_TARGETS flag).

# --- OUTPUTS: self-contained under this folder (MFM_pipeline/output/). Absolute so
#     the delegated subprocesses (different cwds) resolve them correctly. ---
OUTROOT = os.path.join(BASE, "output")
NUMOUT = os.path.join(OUTROOT, "numerical_TFs")
ANOUT = os.path.join(OUTROOT, "analytical_TFs")
TUNEOUT = os.path.join(OUTROOT, "tuning")
TARGETSOUT = os.path.join(OUTROOT, "snn_targets")
FIGSOUT = os.path.join(OUTROOT, "figs")
VALOUT = os.path.join(OUTROOT, "validation")
for _d in (NUMOUT, ANOUT, TUNEOUT, TARGETSOUT, FIGSOUT, VALOUT):
    os.makedirs(_d, exist_ok=True)

# the delegated scripts (fitting_*.py, tune_mfm.py, selective_tuning.py, and the step-5
# validation scripts) read their I/O dirs from the environment; defaults (when unset) are
# the canonical per-step dirs.
ENV = os.environ.copy()
ENV.update(
    MFM_NUM_DIR=NUMOUT,
    MFM_AN_DIR=ANOUT,
    MFM_TUNE_DIR=TUNEOUT,
    MFM_TARGETS_DIR=TARGETSOUT,
    MFM_FIGS_DIR=FIGSOUT,
    MFM_VAL_DIR=VALOUT,
)

SCAF = cfg.scaffold  # shared root-data files resolved via config.json
TFD = cfg.tf_dict
YAML_ZM, YAML_ZP = cfg.circuit("Z-"), cfg.circuit("Z+")

# (cell_name, save/template name, yaml)
NUM_CELLS = [
    ("granule_cell", "granule_cell", YAML_ZM),
    ("golgi_cell", "golgi_cell", YAML_ZM),
    ("basket_cell", "basket_cell", YAML_ZM),
    ("stellate_cell", "stellate_cell", YAML_ZM),
    ("purkinje_cell", "purkinje_cell_Z-", YAML_ZM),
    ("purkinje_cell", "purkinje_cell_Z+", YAML_ZP),
]
# analytical fits are delegated to the per-cell fitting_*.py scripts (single source
# of truth for the per-cell POLY_ORDER config); they run from inside 3_analytical_TFs.
FIT_SCRIPTS = ["GrC", "GoC", "BC", "SC", "MLI", "PC_Z-", "PC_Z+"]

if REGEN_NUMERICAL:
    for cell, save, yaml in NUM_CELLS:
        sim = NumericalTransferFunctionSimulator(
            scaffold_path=SCAF,
            yaml_path=yaml,
            tf_dict_path=TFD,
            cell_name=cell,
            n_workers=14,
            use_plv=False,
        )
        sim.n_reps = 50
        tf = sim.compute_tf(save=False)
        tf.cell_name = save
        tf.save(NUMOUT)
        print(f"[1] NUM {save} done (no plv)", flush=True)

    tf_bc = NumericalTransferFunction.load("basket_cell", NUMOUT)
    tf_sc = NumericalTransferFunction.load("stellate_cell", NUMOUT)
    n_bc, n_sc = 150.0, 300.0
    w_bc, w_sc = n_bc / (n_bc + n_sc), n_sc / (n_bc + n_sc)
    tf_mean = w_bc * tf_bc.tf_mean + w_sc * tf_sc.tf_mean
    tf_std = np.sqrt(w_bc**2 * tf_bc.tf_std**2 + w_sc**2 * tf_sc.tf_std**2)
    NumericalTransferFunction("MLI", tf_mean, tf_std, tf_bc.tags, tf_bc.freq_axes).save(NUMOUT)
    print("[2] NUM MLI combined (no plv)", flush=True)

# 3) analytical fits: run the per-cell scripts (each carries its own POLY_ORDER:
#    GrC order 1 / the rest order 2), so the pipeline and the standalone fits never
#    diverge. They use paths relative to 3_analytical_TFs, hence cwd=that dir.
print("[3] analytical fits via fitting_*.py (per-cell POLY_ORDER)", flush=True)
for s in FIT_SCRIPTS:
    subprocess.run(
        [sys.executable, f"fitting_{s}.py"],
        cwd=os.path.join(BASE, "3_analytical_TFs"),
        env=ENV,
        check=True,
    )
    print(f"[3] FIT {s} done", flush=True)

# 4) gain tuning. Each script rebuilds its own SNN targets (GENERATE_TARGETS) and plots
#    the tuned-vs-SNN result. Z- = full 9-gain (tune_mfm); Z+ = PC-only, upstream shared
#    from Z- (selective_tuning). Microzone is passed via MFM_MICROZONE.
print("[4] tuning Z- (full 9-gain, builds its own targets)", flush=True)
subprocess.run(
    [sys.executable, os.path.join(BASE, "4_tuning_MFM/tune_mfm.py")],
    env={**ENV, "MFM_MICROZONE": "Z-"},
    check=True,
)
print("[4] tuning Z+ (PC-only, upstream shared from Z-)", flush=True)
subprocess.run(
    [sys.executable, os.path.join(BASE, "4_tuning_MFM/selective_tuning.py")],
    env={**ENV, "MFM_MICROZONE": "Z+", "MFM_REF_MICROZONE": "Z-"},
    check=True,
)

# 5) validation. Per microzone: run the three protocols in SNN + MFM (per-protocol figures
#    + SNN data) and the combined grid; then the cross-microzone PC comparison. The scripts
#    resolve the tuned gains / analytical TFs / outputs from the shared env (MFM_TUNE_DIR,
#    MFM_AN_DIR, MFM_VAL_DIR) and self-chdir, so no cwd is needed.
if RUN_VALIDATION:
    SIM = os.path.join(BASE, "5_simulate_MFM")
    for mz in ("Z-", "Z+"):
        print(f"[5] validation {mz} (3 protocols: SNN + MFM, per-protocol figs)", flush=True)
        subprocess.run(
            [sys.executable, os.path.join(SIM, "run_validation_protocol.py"), "--microzone", mz],
            env=ENV,
            check=True,
        )
        print(f"[5] validation grid {mz}", flush=True)
        subprocess.run(
            [sys.executable, os.path.join(SIM, "plot_validation_grid.py"), "--microzone", mz],
            env=ENV,
            check=True,
        )
    print("[5] Purkinje Z+/Z- comparison", flush=True)
    subprocess.run(
        [sys.executable, os.path.join(SIM, "plot_pc_comparison.py")], env=ENV, check=True
    )
print("ALL DONE", flush=True)
