"""Analytical TF for the MLI population, fitted to its numerical template.

MLI is the count-weighted fusion of basket + stellate cells, so it has no standalone
entry in the circuit/TF_dict. We build the fit with the basket-cell config as a
representative membrane/synapse proxy (inputs GrC exc + MLI inh, same as the MLI
template) and let the phenomenological P absorb the rest; the result is relabelled
and saved as analyticalTF_MLI.json."""

import os

import matplotlib.pyplot as plt

from cerebellar_models.MFM.analytical_tf import AnalyticalTransferFunctionFitting
from cerebellar_models.MFM.numerical_tf import NumericalTransferFunction
from cerebellar_models.MFM.utils import cfg

if __name__ == "__main__":
    USE_PLV = False  # no-PLV -> *_noplv dirs; True -> PLV dirs
    POLY_ORDER = (
        2  # 2nd-order threshold (10-term): GoC/MLI need it; others stay ntmf-EGLIF linear (1)
    )
    NUMERICAL_TFS_PATH = os.environ.get("MFM_NUM_DIR", "../2_numerical_TFs/output_TFs")
    TF_DICT_PATH = cfg.tf_dict
    SCAFFOLD_PATH = cfg.scaffold
    YAML_PATH = cfg.circuit("Z-")
    OUTPUT_DIR = os.environ.get("MFM_AN_DIR", "./output_analytical_TFs")
    FIGS_DIR = os.environ.get("MFM_FIGS_DIR", "figs")

    num_tf = NumericalTransferFunction.load(cell_name="MLI", output_dir=NUMERICAL_TFS_PATH)

    fitter = AnalyticalTransferFunctionFitting(
        scaffold_path=SCAFFOLD_PATH,
        yaml_path=YAML_PATH,
        tf_dict_path=TF_DICT_PATH,
        cell_name="basket_cell",  # representative membrane+synapse params for MLI
        numerical_tf=num_tf,  # result is auto-named "MLI" from the template
        cut=0,
    )
    an_tf = fitter.optimize_alpha(output_dir=OUTPUT_DIR, poly_order=POLY_ORDER)
    fitter.plot_fit(output_dir=FIGS_DIR)
    fitter.plot_tf(output_dir=FIGS_DIR)
    print("MLI metrics:", an_tf.metrics(fitter.MEAN))
    an_tf.summary()
    plt.show()
