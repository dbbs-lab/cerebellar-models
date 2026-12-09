"""Compare the fitted Purkinje-cell analytical TFs of the two microzones (Z+ vs Z-).

Plot-only: LOADS the already-fitted analytical TFs from output_analytical_TFs (no
re-fitting) and overlays them vs the numerical templates on one figure
(analytical lines + numerical diamonds + P-coefficient bars). -> figs/
"""

import matplotlib

matplotlib.use("Agg")
import os

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

from cerebellar_models.MFM.analytical_tf import (
    _CELL_COLORS,
    AnalyticalTransferFunction,
    plot_pc_zpm_fit,
)
from cerebellar_models.MFM.numerical_tf import NumericalTransferFunction

# canonical per-cell colours: Z+ orange, Z- green (MLI yellow, GoC blue elsewhere)
C_ZP = tuple(_CELL_COLORS["purkinje_cell_Z+"][:3])
C_ZM = tuple(_CELL_COLORS["purkinje_cell_Z-"][:3])


class _LoadedFit:
    """Minimal fitter-like wrapper so plot_pc_zpm_fit can use LOADED TFs (no re-fit):
    exposes ._fit (analytical), .MEAN (numerical mean), .Fe_axes/.Fi_axes (its axes)."""

    def __init__(self, an, num):
        self._fit = an
        ig, im = num.tags.index(an.tags[0]), num.tags.index(an.tags[1])
        self.MEAN = np.moveaxis(np.asarray(num.tf_mean), (ig, im), (0, 1))
        self.Fe_axes = [num.freq_axes[ig]]
        self.Fi_axes = [num.freq_axes[im]]


def plot_pc_zpm_3d(fit_zp, fit_zm, save=True, output_dir="figs", n=60):
    """3D surfaces of the two Purkinje analytical TFs (Z+ vs Z-) on one axes, with
    their numerical templates as dots. x = GrC exc, y = MLI inh, z = PC rate."""
    an_zp, an_zm = fit_zp._fit, fit_zm._fit
    exc_tag, inh_tag = an_zm.tags[0], an_zm.tags[1]
    ex = np.r_[fit_zp.Fe_axes[0], fit_zm.Fe_axes[0]]
    ih = np.r_[fit_zp.Fi_axes[0], fit_zm.Fi_axes[0]]
    FE, FI = np.meshgrid(np.linspace(ex.min(), ex.max(), n), np.linspace(ih.min(), ih.max(), n))
    Zp, Zm = an_zp.evaluate(FE, FI), an_zm.evaluate(FE, FI)

    fig = plt.figure(figsize=(8, 6.5))
    ax = fig.add_subplot(111, projection="3d")
    for Z, col in ((Zm, C_ZM), (Zp, C_ZP)):
        ax.plot_surface(
            FE,
            FI,
            Z,
            color=col,
            alpha=0.55,
            rstride=2,
            cstride=2,
            linewidth=0,
            antialiased=True,
            shade=True,
        )
        ax.plot_wireframe(FE, FI, Z, rstride=8, cstride=8, color=col, lw=0.3, alpha=0.4)
    for fit, col in ((fit_zm, C_ZM), (fit_zp, C_ZP)):
        nFE, nFI = np.meshgrid(fit.Fe_axes[0], fit.Fi_axes[0], indexing="ij")
        ax.scatter(nFE, nFI, fit.MEAN, c=col, s=10, edgecolor="k", linewidth=0.2, depthshade=False)

    ax.set_xlabel(f"{exc_tag} [Hz]", labelpad=6)
    ax.set_ylabel(f"{inh_tag} [Hz]", labelpad=6)
    ax.set_zlabel("PC [Hz]", labelpad=6)
    ax.set_zlim(0, max(Zp.max(), Zm.max()))
    ax.view_init(elev=18, azim=-135)
    ax.set_title("Purkinje analytical TF: Z+ vs Z-  (surfaces = fit, dots = SNN)")
    ax.legend(
        handles=[
            Patch(facecolor=C_ZP, alpha=0.7, label="Z+"),
            Patch(facecolor=C_ZM, alpha=0.7, label="Z-"),
        ],
        loc="upper left",
        frameon=False,
    )
    try:
        ax.set_box_aspect(None, zoom=1.25)
    except TypeError:
        pass
    fig.subplots_adjust(left=0.0, right=0.98, bottom=0.03, top=0.93)
    if save:
        os.makedirs(output_dir, exist_ok=True)
        fig.savefig(os.path.join(output_dir, "analyticalTF_PC_Zpm_3d.png"), dpi=140)
    return fig


if __name__ == "__main__":
    ANALYTICAL_DIR = "./output_analytical_TFs"
    NUMERICAL_DIR = "../2_numerical_TFs/output_TFs"

    def loaded(template):
        an = AnalyticalTransferFunction.load(template, ANALYTICAL_DIR)
        num = NumericalTransferFunction.load(template, NUMERICAL_DIR)
        return _LoadedFit(an, num)

    fit_zp, fit_zm = loaded("purkinje_cell_Z+"), loaded("purkinje_cell_Z-")
    plot_pc_zpm_fit(fit_zp, fit_zm, save=True, output_dir="figs")
    print("saved -> figs/analyticalTF_fit_PC_Zpm.png")
    plot_pc_zpm_3d(fit_zp, fit_zm, save=True, output_dir="figs")
    print("saved -> figs/analyticalTF_PC_Zpm_3d.png")
