import os

import matplotlib.pyplot as plt

from cerebellar_models.MFM.analytical_tf import (
    AnalyticalTransferFunction,
    AnalyticalTransferFunctionFitting,
)
from cerebellar_models.MFM.numerical_tf import NumericalTransferFunction
from cerebellar_models.MFM.utils import cfg

if __name__ == "__main__":
    FIT = True

    # Golgi cell: 3D numerical template (2 excitatory inputs mf + pf, 1 inhibitory GoC)
    CELL_NAME = "golgi_cell"
    TEMPLATE_NAME = "golgi_cell"
    USE_PLV = False  # no-PLV -> *_noplv dirs; True -> PLV dirs
    POLY_ORDER = (
        2  # 2nd-order threshold (10-term): GoC/MLI need it; others stay ntmf-EGLIF linear (1)
    )
    NUMERICAL_TFS_PATH = os.environ.get("MFM_NUM_DIR", "../2_numerical_TFs/output_TFs")
    YAML_PATH = cfg.circuit("Z-")
    TF_DICT_PATH = cfg.tf_dict
    SCAFFOLD_PATH = cfg.scaffold
    OUTPUT_DIR = os.environ.get("MFM_AN_DIR", "./output_analytical_TFs")
    FIGS_DIR = os.environ.get("MFM_FIGS_DIR", "figs")

    num_tf = NumericalTransferFunction.load(cell_name=TEMPLATE_NAME, output_dir=NUMERICAL_TFS_PATH)

    if FIT:
        fitter = AnalyticalTransferFunctionFitting(
            scaffold_path=SCAFFOLD_PATH,
            yaml_path=YAML_PATH,
            tf_dict_path=TF_DICT_PATH,
            cell_name=CELL_NAME,
            numerical_tf=num_tf,
            cut=0,
        )
        an_tf = fitter.optimize_alpha(output_dir=OUTPUT_DIR, poly_order=POLY_ORDER)
        fitter.plot_fit(output_dir=FIGS_DIR)
        fitter.plot_tf(output_dir=FIGS_DIR)  # surface over mf × GoC, pf held at mid
        print("Metrics:", an_tf.metrics(fitter.MEAN))
    else:
        an_tf = AnalyticalTransferFunction.load(cell_name=TEMPLATE_NAME, output_dir=OUTPUT_DIR)
        an_tf.plot_tf(numerical_tf=num_tf, output_dir=FIGS_DIR)

    an_tf.summary()
    plt.show()
