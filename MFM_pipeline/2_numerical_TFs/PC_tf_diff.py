"""Heatmap of the numerical-TF mean-rate difference between the two Purkinje
microzones (purkinje_cell_Z+ − purkinje_cell_Z-). Saves TF_diff_*.png."""

import matplotlib

matplotlib.use("Agg")

from cerebellar_models.MFM.numerical_tf import NumericalTransferFunction

if __name__ == "__main__":
    OUTPUT_DIR = "output_TFs"
    NumericalTransferFunction.plot_difference(
        "purkinje_cell_Z-",
        "purkinje_cell_Z+",
        output_dir=OUTPUT_DIR,
        save=True,
        save_dir="figs",
    )
