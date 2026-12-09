import os
from pathlib import Path

import numpy as np

from cerebellar_models.MFM.snn_for_mfm import SNNSimulate_forMFM
from cerebellar_models.MFM.utils import cfg

SIMULATE = False
COMPUTE_PLV = True

STIM_DURATION = 5000.0

REPO_ROOT = Path(__file__).resolve().parent.parent
os.chdir(REPO_ROOT)

PLV_OUTPUT = "1_snn_simulations/plv.json"
PLV_SEED = 1234


if __name__ == "__main__":
    mf_stims = np.arange(start=4, stop=84, step=4)

    snn_sims_mfm = SNNSimulate_forMFM(
        mf_stims=mf_stims,
        config_path=cfg.circuit("Z-"),
        scaffold_path=cfg.scaffold,
        tf_json=cfg.tf_dict,
        output_path="1_snn_simulations/snn_sims_mfm_Z-",
        stim_duration=STIM_DURATION,
    )

    if SIMULATE:
        # one short 5 s simulation per mf rate, each saved under 1_snn_simulations/snn_sims_mfm/<rate>Hz/
        snn_sims_mfm.simulate()

        snn_sims_mfm.print_results(pdf_dir="1_snn_simulations/snn_sims_mfm_Z-_pdf")
        results = snn_sims_mfm.compute_firing_rates(save_spiketrains=False)
        # post: unify per-label rate_ranges in TF_dict (basket/stellate -> MLI, ...)
        # so fused-label connections share one axis — no hand-editing (rank-0 guarded)
        from control_json import reconcile_label_ranges

        reconcile_label_ranges(snn_sims_mfm.tf_json)
        # snn_sims_mfm.plot_raster()

    if COMPUTE_PLV:
        # default: all connections in TF_dict.json (snn_sims_mfm.tf_connections()) and all mf_stims.
        # restrict with `connections=[...]` and/or `frequencies=[...]`, e.g. a single conn & freq:
        #   plv = snn_sims_mfm.compute_plv(
        #       connections=["parallel_fiber_to_purkinje"],
        #       frequencies=[40],
        #       output_path=PLV_OUTPUT, seed=PLV_SEED, n_jobs=8,
        #   )
        plv = snn_sims_mfm.compute_plv(
            output_path=PLV_OUTPUT,
            seed=PLV_SEED,
            n_jobs=7,
            dt=1.0,  # rate sampling: T=5000 (not 50000) -> ~0.5 GB/worker, ~10x faster, PLV unchanged
            min_spikes=1,  # exclude silent neurons (no phase) -> no silent-pair inflation
            detrend=True,  # remove DC -> no tonic spurious PLV~1
            n_post=10,  # average over 10 postsynaptic cells -> removes single-sample variance
            max_pre=None,
        )
        print(f"PLV saved → {PLV_OUTPUT}")
