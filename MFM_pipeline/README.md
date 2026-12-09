# MFM_pipeline

Construction of the cerebellar **mean-field model (MFM)** from the spiking network
(SNN), **no-PLV**, for both microzones (Z- and Z+). Everything lives here: the 5
numbered step folders, example figures, the shared-path config, and the
orchestrator.

`run_mfm_construction_full.py` runs **all the construction modules end to end**, but
the pipeline is **conceived in steps**: each numbered folder is a self-contained
module you can also run on its own. The steps, in order:

```
MFM_pipeline/
├── run_mfm_construction_full.py   # orchestrator: runs steps 1→4 in order
├── config.json                    # central paths (shared root-data files)
├── 1_snn_simulations/             # step 1  (input / prerequisite)
├── 2_numerical_TFs/               # step 2
├── 3_analytical_TFs/              # step 3
├── 4_tuning_MFM/                  # step 4
├── 5_simulate_MFM/               # step 5  (use the model)
```

## The steps, one by one (in order)

### 1 — `1_snn_simulations/`  (input, prerequisite)
Spiking-network simulations. Produces the SNN response-curve recordings
`snn_sims_mfm_<mz>/` that the rest of the pipeline **reads** (it is a prerequisite:
the construction pipeline does not re-run it). `run_snn_sims.py` runs the network
over a sweep of mossy-fiber drives; `control_json.py` reconciles the per-label
`rate_range`s in `TF_dict.json`.

### 2 — `2_numerical_TFs/`
The **numerical** transfer function (TF) of each population, *measured* from
single-cell NEST simulations (`<cell>_TF.py`, via `NumericalTransferFunctionSimulator`):
GrC, GoC, BC, SC, PC_Z-, PC_Z+. `MLI_TF.py` builds MLI as the count-weighted fusion of
basket + stellate. → `output_TFs/`.

### 3 — `3_analytical_TFs/`
Fit the **analytical** (Zerlaut–Destexhe EGLIF) TF to each numerical template
(`fitting_<cell>.py`): fluctuation moments μ_V, σ_V, τ_V from the EGLIF parameters +
a phenomenological threshold polynomial. The per-cell threshold order is set by each
script's `POLY_ORDER` (GrC order 1, the rest order 2). `PC_tf_diff.py` compares the two
Purkinje microzones; `overfit_analysis.py` is the model-selection / overfitting check.
→ `output_analytical_TFs/` (+ `figs/`).

### 4 — `4_tuning_MFM/`
Tune the per-connection **synaptic gains** so the mean-field response curves match the
SNN. `tune_mfm.py` has three steps: `--step targets` (build the SNN targets),
`--step tune` (NSGA-II gain tuning, final recipe: `rmse_intercepts`, subcritical
`GrC_to_GoC≤1.35`, L2 reg, 1st order), `--step validate`. `retune_pc_only.py` re-tunes
only the Purkinje gains for Z+ sharing the upstream from Z-. `plot_tuning_vs_snn.py` /
`compare_targets_zpm.py` are the diagnostics. → `output_MFM_tuning/MFM_<mz>_tuned/`.

### 5 — `5_simulate_MFM/`  (use the model)
Run the tuned mean-field model. `simulate_mfm.py` integrates the MFM under a mossy
protocol (dynamic time series); `run_validation_protocol.py` runs three protocols
(poisson 4 Hz, sinusoidal 20 Hz, poisson 50 Hz) in both the SNN and the MFM (via
`SimulateforValidation`) and compares, per population, the MFM time series against the
SNN PSTH with similarity metrics (RMSE, Pearson r, mean rate). The SNN rate shown is the
PSTH (`snn_psth`: pooled spikes in 20 ms bins / `n_cells·bin`, MLI = basket+stellate); the
MFM band is `std()` — at order 1 the finite-size shot-noise `√(ν·(1/T−ν)/N)` (small-N pops
get wider bands), at order 2 the integrated covariances.

Two figures read those protocols back (no re-simulation):
`plot_validation_grid.py` lays the three protocols out as columns and the mossy drive +
each population as rows, sharing the y-axis per row → `validation_grid_{mz}.png`;
`plot_validation_grid.py --simulate` runs the SNN first. `plot_pc_comparison.py` compares
the Purkinje cell across microzones (column 1 PC Z+, column 2 PC Z-, rows = the three
protocols, common y-axis) → `validation_PC_Zpm.png`. The mossy drive is drawn in fuchsia;
all other colours come from the shared source `cerebellar_models.MFM.utils`
(`CELL_COLORS` / `pop_colors`).

## Orchestrator

```bash
python MFM_pipeline/run_mfm_construction_full.py
```

Runs step 1 output assumed present → **2 numerical → 3 analytical → (3b targets) →
4 tuning → 5 validation**, for both microzones. The delegated scripts resolve their I/O
from the environment (`MFM_NUM_DIR`, `MFM_AN_DIR`, `MFM_TUNE_DIR`, `MFM_TARGETS_DIR`,
`MFM_FIGS_DIR`, `MFM_VAL_DIR`), so all outputs go under `MFM_pipeline/output/`
(`numerical_TFs/`, `analytical_TFs/`, `tuning/`, `figs/`, `validation/`) and a full run is
self-contained (defaults, when the env is unset, are the canonical per-step dirs).

Flags (top of the script): `REGEN_NUMERICAL` (re-measure numerical TFs vs reuse),
`RUN_VALIDATION` (run step 5 — fresh SNN protocols, slow; for speed run
`5_simulate_MFM/run_validation_protocol.py` standalone under MPI instead).

## Paths — `config.json` + `cfg`

The shared input data files stay in the **repo root** (`mouse_cerebellum.hdf5`,
`TF_dict.json`, `circuit_Z±.yaml`). Their locations are declared once in
`MFM_pipeline/config.json` and resolved by `cerebellar_models.MFM.paths.cfg`
(`cfg.scaffold`, `cfg.tf_dict`, `cfg.circuit(mz)`, `cfg.snn_dir(mz)`), which finds the
config by walking up / in `MFM_pipeline/`, so scripts work from any cwd and nothing
breaks when the folders move. Set `$MFM_CONFIG` to use a different config.

Output directories are passed to the delegated scripts via env vars (`MFM_NUM_DIR`,
`MFM_AN_DIR`, `MFM_TUNE_DIR`, `MFM_FIGS_DIR`, `MFM_SNN_DIR`); when unset (manual runs)
each script falls back to its own `output_*` folder.

## Design notes

- **No duplicated fitting logic**: the orchestrator's step 3 calls the standalone
  `3_analytical_TFs/fitting_*.py` scripts (single source of truth for per-cell order).
- **No-PLV** everywhere (`use_plv=False`), master equation **1st order** (TVB target).
- `1_snn_simulations/plv_test/` holds legacy PLV diagnostics (outside the pipeline).
