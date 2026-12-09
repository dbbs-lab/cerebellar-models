import time

import matplotlib.pyplot as plt

from cerebellar_models.MFM.numerical_tf import (
    NumericalTransferFunction,
    NumericalTransferFunctionSimulator,
)
from cerebellar_models.MFM.utils import cfg

if __name__ == "__main__":

    SIMULATE = True
    CELL_NAME = "stellate_cell"
    YAML_PATH = cfg.circuit("Z-")
    TF_DICT_PATH = cfg.tf_dict
    SCAFFOLD_PATH = cfg.scaffold
    USE_PLV = False  # no-PLV -> output_TFs; True -> output_TFs (PLV)
    OUTPUT_DIR = "output_TFs"

    if SIMULATE:
        sim = NumericalTransferFunctionSimulator(
            scaffold_path=SCAFFOLD_PATH,
            yaml_path=YAML_PATH,
            tf_dict_path=TF_DICT_PATH,
            cell_name=CELL_NAME,
            n_workers=8,
            use_plv=USE_PLV,
            **(
                dict(plv_path="../1_snn_simulations/plv.json", plv_metric="plv_mid")
                if USE_PLV
                else {}
            ),
        )

        sim.n_reps = 50

        print(f"Summary parameters: {sim.sim_info}")
        print("Running TF simulation...")
        t_start = time.time()

        tf = sim.compute_tf()

        elapsed = time.time() - t_start
        print(f"\nRun duration: {elapsed:.1f}s ({elapsed/60:.1f} min)")
    else:
        tf = NumericalTransferFunction.load(cell_name=CELL_NAME, output_dir=OUTPUT_DIR)

    tf.summary()
    tf.plot_tf()
    plt.show()
