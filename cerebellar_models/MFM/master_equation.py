"""
Second-order mean-field master equation of the cerebellar microcircuit
(El Boustani & Destexhe 2009 formalism), with four populations driven by the
mossy-fiber input: granule (GrC), Golgi (GoC, three-input TF), molecular-layer
interneurons (MLI) and Purkinje cells (PC).

State vector (length 20)::

    V = [Vgrc, Vgoc, Cgrcgrc, Cgrcgoc, Cgrcm, Cmgoc, Cgocgoc, Cmm, Vm, Vmli,
         Vpc, Cmlimli, Cmlipc, Cgrcpc, Cgrcmli, Cpcpc, Cmligoc, Cmlimossy,
         Cpcgoc, Cpcmossy]

so the population rates live at indices 0 (GrC), 1 (GoC), 8 (mossy), 9 (MLI),
10 (PC). ``integrate_second_order`` integrates it with explicit Euler by default (aligned
with the reference TVB implementation; ``method="rk4"`` opts into 4th-order Runge-Kutta),
clamping the mossy state to the external drive at every step.
"""

import numpy as np


# ---- transfer-function derivatives (finite differences) ------------------- #
# two-input TFs (GrC, MLI, PC): TF(fe, fi, w)
def diff_fe(TF, fe, fi, w=0, df=1e-4):
    return (TF(fe + df / 2.0, fi, w) - TF(fe - df / 2.0, fi, w)) / df


def diff_fi(TF, fe, fi, w=0, df=1e-4):
    return (TF(fe, fi + df / 2.0, w) - TF(fe, fi - df / 2.0, w)) / df


def diff2_fe_fe(TF, fe, fi, w=0, df=1e-4):
    return (diff_fe(TF, fe + df / 2.0, fi, w) - diff_fe(TF, fe - df / 2.0, fi, w)) / df


def diff2_fi_fe(TF, fe, fi, w=0, df=1e-4):
    return (diff_fi(TF, fe + df / 2.0, fi, w) - diff_fi(TF, fe - df / 2.0, fi, w)) / df


def diff2_fe_fi(TF, fe, fi, w=0, df=1e-4):
    return (diff_fe(TF, fe, fi + df / 2.0, w) - diff_fe(TF, fe, fi - df / 2.0, w)) / df


def diff2_fi_fi(TF, fe, fi, w=0, df=1e-4):
    return (diff_fi(TF, fe, fi + df / 2.0, w) - diff_fi(TF, fe, fi - df / 2.0, w)) / df


# three-input Golgi TF: TF_goc(fm, fgrc, fgoc, w)
def diff_fm_goc(TF_goc, fm, fgrc, fgoc, w=0, df=1e-4):
    return (TF_goc(fm + df / 2.0, fgrc, fgoc, w) - TF_goc(fm - df / 2.0, fgrc, fgoc, w)) / df


def diff_fgrc_goc(TF_goc, fm, fgrc, fgoc, w=0, df=1e-4):
    return (TF_goc(fm, fgrc + df / 2.0, fgoc, w) - TF_goc(fm, fgrc - df / 2.0, fgoc, w)) / df


def diff_fgoc_goc(TF_goc, fm, fgrc, fgoc, w=0, df=1e-4):
    return (TF_goc(fm, fgrc, fgoc + df / 2.0, w) - TF_goc(fm, fgrc, fgoc - df / 2.0, w)) / df


def diff2_fm_fm_goc(TF_goc, fm, fgrc, fgoc, w=0, df=1e-4):
    return (
        diff_fm_goc(TF_goc, fm + df / 2.0, fgrc, fgoc, w)
        - diff_fm_goc(TF_goc, fm - df / 2.0, fgrc, fgoc, w)
    ) / df


def diff2_fgrc_fgrc_goc(TF_goc, fm, fgrc, fgoc, w=0, df=1e-4):
    return (
        diff_fgrc_goc(TF_goc, fm, fgrc + df / 2.0, fgoc, w)
        - diff_fgrc_goc(TF_goc, fm, fgrc - df / 2.0, fgoc, w)
    ) / df


def diff2_fgoc_fgoc_goc(TF_goc, fm, fgrc, fgoc, w=0, df=1e-4):
    return (
        diff_fgoc_goc(TF_goc, fm, fgrc, fgoc + df / 2.0, w)
        - diff_fgoc_goc(TF_goc, fm, fgrc, fgoc - df / 2.0, w)
    ) / df


def diff2_fm_fgrc_goc(TF_goc, fm, fgrc, fgoc, w=0, df=1e-4):
    return (
        diff_fm_goc(TF_goc, fm, fgrc + df / 2.0, fgoc, w)
        - diff_fm_goc(TF_goc, fm, fgrc - df / 2.0, fgoc, w)
    ) / df


def diff2_fgrc_fm_goc(TF_goc, fm, fgrc, fgoc, w=0, df=1e-4):
    return (
        diff_fgrc_goc(TF_goc, fm + df / 2.0, fgrc, fgoc, w)
        - diff_fgrc_goc(TF_goc, fm - df / 2.0, fgrc, fgoc, w)
    ) / df


def diff2_fm_fgoc_goc(TF_goc, fm, fgrc, fgoc, w=0, df=1e-4):
    return (
        diff_fm_goc(TF_goc, fm, fgrc, fgoc + df / 2.0, w)
        - diff_fm_goc(TF_goc, fm, fgrc, fgoc - df / 2.0, w)
    ) / df


def diff2_fgoc_fm_goc(TF_goc, fm, fgrc, fgoc, w=0, df=1e-4):
    return (
        diff_fgoc_goc(TF_goc, fm + df / 2.0, fgrc, fgoc, w)
        - diff_fgoc_goc(TF_goc, fm - df / 2.0, fgrc, fgoc, w)
    ) / df


def diff2_fgrc_fgoc_goc(TF_goc, fm, fgrc, fgoc, w=0, df=1e-4):
    return (
        diff_fgrc_goc(TF_goc, fm, fgrc, fgoc + df / 2.0, w)
        - diff_fgrc_goc(TF_goc, fm, fgrc, fgoc - df / 2.0, w)
    ) / df


def diff2_fgoc_fgrc_goc(TF_goc, fm, fgrc, fgoc, w=0, df=1e-4):
    return (
        diff_fgoc_goc(TF_goc, fm, fgrc + df / 2.0, fgoc, w)
        - diff_fgoc_goc(TF_goc, fm, fgrc - df / 2.0, fgoc, w)
    ) / df


def build_up_differential_operator(TFgrc, TFgoc, TFmli, TFpc, w, Ngrc, Ngoc, Nmossy, Nmli, Npc, T):
    """Second-order differential operator ``dV/dt = Diff_OP(V)`` (El Boustani &
    Destexhe 2009, Eq. 3.16); ``T`` is the Markovian bin."""

    def A0(V, inh_aff=0, pure_exc_aff=0):  # dVgrc/dt
        return (
            1.0
            / T
            * (
                0.5 * V[7] * diff2_fe_fe(TFgrc, V[8] + pure_exc_aff, V[1] + inh_aff)
                + 0.5 * V[5] * diff2_fe_fi(TFgrc, V[8] + pure_exc_aff, V[1] + inh_aff)
                + 0.5 * V[5] * diff2_fi_fe(TFgrc, V[8] + pure_exc_aff, V[1] + inh_aff)
                + 0.5 * V[6] * diff2_fi_fi(TFgrc, V[8] + pure_exc_aff, V[1] + inh_aff)
                + TFgrc(V[8] + pure_exc_aff, V[1] + inh_aff, w)
                - V[0]
            )
        )

    def A1(V, inh_aff=0, pure_exc_aff=0):  # dVgoc/dt
        return (
            1.0
            / T
            * (
                0.5 * V[2] * diff2_fgrc_fgrc_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + 0.5 * V[7] * diff2_fm_fm_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + 0.5 * V[4] * diff2_fgrc_fm_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + 0.5 * V[3] * diff2_fgrc_fgoc_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + 0.5 * V[3] * diff2_fgoc_fgrc_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + 0.5 * V[5] * diff2_fgoc_fm_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + 0.5 * V[4] * diff2_fm_fgrc_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + 0.5 * V[5] * diff2_fm_fgoc_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + 0.5 * V[6] * diff2_fgoc_fgoc_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + TFgoc(V[8] + pure_exc_aff, V[0], V[1] + inh_aff, w)
                - V[1]
            )
        )

    def A2(V, inh_aff=0, pure_exc_aff=0):  # dCgrcgrc/dt
        return (
            1.0
            / T
            * (
                1.0
                / Ngrc
                * TFgrc(V[8] + pure_exc_aff, V[1] + inh_aff, w)
                * (1.0 / T - TFgrc(V[8] + pure_exc_aff, V[1] + inh_aff, w))
                + (TFgrc(V[8] + pure_exc_aff, V[1] + inh_aff, w) - V[0]) ** 2
                + 2.0 * V[4] * diff_fe(TFgrc, V[8] + pure_exc_aff, V[1] + inh_aff)
                + 2.0 * V[3] * diff_fi(TFgrc, V[8] + pure_exc_aff, V[1] + inh_aff)
                + -2.0 * V[2]
            )
        )

    def A3(V, inh_aff=0, pure_exc_aff=0):  # dCgrcgoc/dt
        return (
            1.0
            / T
            * (
                (TFgrc(V[8] + pure_exc_aff, V[1] + inh_aff, w) - V[0])
                * (TFgoc(V[8] + pure_exc_aff, V[0], V[1] + inh_aff, w) - V[1])
                + V[2] * diff_fgrc_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + V[3] * diff_fe(TFgrc, V[8] + pure_exc_aff, V[1] + inh_aff)
                + V[3] * diff_fgoc_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + V[6] * diff_fi(TFgrc, V[8] + pure_exc_aff, V[1] + inh_aff)
                + V[5] * diff_fe(TFgrc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + V[4] * diff_fm_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + -2.0 * V[3]
            )
        )

    def A4(V, inh_aff=0, pure_exc_aff=0):  # dCgrcm/dt
        return (
            1
            / T
            * (
                V[5] * diff_fi(TFgrc, V[8] + pure_exc_aff, V[1] + inh_aff)
                + V[7] * diff_fe(TFgrc, V[8] + pure_exc_aff, V[1] + inh_aff)
                - 2.0 * V[4]
            )
        )

    def A5(V, inh_aff=0, pure_exc_aff=0):  # dCgocm/dt
        return (
            1
            / T
            * (
                V[4] * diff_fgrc_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + V[5] * diff_fgoc_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + V[7] * diff_fm_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                - 2.0 * V[5]
            )
        )

    def A6(V, inh_aff=0, pure_exc_aff=0):  # dCgocgoc/dt
        return (
            1.0
            / T
            * (
                1.0
                / Ngoc
                * TFgoc(V[8] + pure_exc_aff, V[0], V[1] + inh_aff, w)
                * (1.0 / T - TFgoc(V[8] + pure_exc_aff, V[0], V[1] + inh_aff, w))
                + (TFgoc(V[8] + pure_exc_aff, V[0], V[1] + inh_aff, w) - V[1]) ** 2
                + 2.0 * V[3] * diff_fgrc_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + 2.0 * V[6] * diff_fgoc_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + 2.0 * V[5] * diff_fm_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                - 2.0 * V[6]
            )
        )

    def A7(V, inh_aff=0, pure_exc_aff=0):  # dCmm/dt
        return 1.0 / T * (1.0 / Nmossy * (V[8] * (1.0 / T - V[8])) - 2.0 * V[7])

    def A8(V, inh_aff=0, pure_exc_aff=0):  # Vm (mossy, clamped to the drive outside)
        return V[8]

    def A9(V, inh_aff=0, pure_exc_aff=0):  # dVmli/dt
        return (1.0 / T) * (
            0.5 * V[2] * diff2_fe_fe(TFmli, V[0] + pure_exc_aff, V[9] + inh_aff)
            + 0.5 * V[14] * diff2_fe_fi(TFmli, V[0] + pure_exc_aff, V[9] + inh_aff)
            + 0.5 * V[14] * diff2_fi_fe(TFmli, V[0] + pure_exc_aff, V[9] + inh_aff)
            + 0.5 * V[11] * diff2_fi_fi(TFmli, V[0] + pure_exc_aff, V[9] + inh_aff)
            + TFmli(V[0] + pure_exc_aff, V[9] + inh_aff, w)
            - V[9]
        )

    def A10(V, inh_aff=0, pure_exc_aff=0):  # dVpc/dt
        return (
            1.0
            / T
            * (
                0.5 * V[2] * diff2_fe_fe(TFpc, V[0] + pure_exc_aff, V[9] + inh_aff)
                + 0.5 * V[14] * diff2_fe_fi(TFpc, V[0] + pure_exc_aff, V[9] + inh_aff)
                + 0.5 * V[14] * diff2_fi_fe(TFpc, V[0] + pure_exc_aff, V[9] + inh_aff)
                + 0.5 * V[11] * diff2_fi_fi(TFpc, V[0] + pure_exc_aff, V[9] + inh_aff)
                + TFpc(V[0] + pure_exc_aff, V[9] + inh_aff, w)
                - V[10]
            )
        )

    def A11(V, inh_aff=0, pure_exc_aff=0):  # dCmlimli/dt
        return (
            1.0
            / T
            * (
                1.0
                / Nmli
                * TFmli(V[0] + pure_exc_aff, V[9] + inh_aff, w)
                * (1.0 / T - TFmli(V[0] + pure_exc_aff, V[9] + inh_aff, w))
                + (TFmli(V[0] + pure_exc_aff, V[9] + inh_aff, w) - V[9]) ** 2
                + 2.0 * V[11] * diff_fi(TFmli, V[0] + pure_exc_aff, V[9] + inh_aff)
                + 2.0 * V[14] * diff_fe(TFmli, V[0] + pure_exc_aff, V[9] + inh_aff)
                - 2.0 * V[11]
            )
        )

    def A12(V, inh_aff=0, pure_exc_aff=0):  # dCmlipc/dt
        return (
            1.0
            / T
            * (
                (TFmli(V[0] + pure_exc_aff, V[9] + inh_aff, w) - V[9])
                * (TFpc(V[0] + pure_exc_aff, V[9] + inh_aff, w) - V[10])
                + V[12] * diff_fi(TFmli, V[0] + pure_exc_aff, V[9] + inh_aff)
                + V[11] * diff_fi(TFpc, V[0] + pure_exc_aff, V[9] + inh_aff)
                + V[13] * diff_fe(TFmli, V[0] + pure_exc_aff, V[9] + inh_aff)
                + V[14] * diff_fe(TFpc, V[0] + pure_exc_aff, V[9] + inh_aff)
                - 2.0 * V[12]
            )
        )

    def A13(V, inh_aff=0, pure_exc_aff=0):  # dCgrcpc/dt
        return (
            1.0
            / T
            * (
                (TFgrc(V[8] + pure_exc_aff, V[1] + inh_aff, w) - V[0])
                * (TFpc(V[0] + pure_exc_aff, V[9] + inh_aff, w) - V[10])
                + V[13] * diff_fi(TFpc, V[0] + pure_exc_aff, V[9] + inh_aff)
                + V[2] * diff_fe(TFpc, V[0] + pure_exc_aff, V[9] + inh_aff)
                + V[18] * diff_fi(TFgrc, V[8] + pure_exc_aff, V[1] + inh_aff)
                + V[19] * diff_fe(TFgrc, V[8] + pure_exc_aff, V[1] + inh_aff)
                - 2.0 * V[13]
            )
        )

    def A14(V, inh_aff=0, pure_exc_aff=0):  # dCgrcmli/dt
        return (
            1.0
            / T
            * (
                (TFgrc(V[8] + pure_exc_aff, V[1] + inh_aff, w) - V[0])
                * (TFmli(V[0] + pure_exc_aff, V[9] + inh_aff, w) - V[9])
                + V[14] * diff_fi(TFmli, V[0] + pure_exc_aff, V[9] + inh_aff)
                + V[2] * diff_fe(TFmli, V[0] + pure_exc_aff, V[9] + inh_aff)
                + V[16] * diff_fi(TFgrc, V[8] + pure_exc_aff, V[1] + inh_aff)
                + V[17] * diff_fe(TFgrc, V[8] + pure_exc_aff, V[1] + inh_aff)
                - 2.0 * V[14]
            )
        )

    def A15(V, inh_aff=0, pure_exc_aff=0):  # dCpcpc/dt
        return (
            1.0
            / T
            * (
                1.0
                / Npc
                * TFpc(V[0] + pure_exc_aff, V[9] + inh_aff, w)
                * (1.0 / T - TFpc(V[0] + pure_exc_aff, V[9] + inh_aff, w))
                + (TFpc(V[0] + pure_exc_aff, V[9] + inh_aff, w) - V[10]) ** 2
                + 2.0 * V[12] * diff_fi(TFpc, V[0] + pure_exc_aff, V[9] + inh_aff)
                + 2.0 * V[13] * diff_fe(TFpc, V[0] + pure_exc_aff, V[9] + inh_aff)
                - 2.0 * V[15]
            )
        )

    def A16(V, inh_aff=0, pure_exc_aff=0):  # dCmligoc/dt
        return (
            1.0
            / T
            * (
                (TFmli(V[0] + pure_exc_aff, V[9] + inh_aff, w) - V[9])
                * (TFgoc(V[8] + pure_exc_aff, V[0], V[1] + inh_aff, w) - V[1])
                + V[14] * diff_fgrc_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + V[3] * diff_fe(TFmli, V[0] + pure_exc_aff, V[9] + inh_aff)
                + V[16] * diff_fgoc_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + V[16] * diff_fi(TFmli, V[0] + pure_exc_aff, V[9] + inh_aff)
                + V[17] * diff_fm_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                - 2.0 * V[16]
            )
        )

    def A17(V, inh_aff=0, pure_exc_aff=0):  # dCmlimossy/dt
        return (
            1.0
            / T
            * (
                V[17] * diff_fi(TFmli, V[0] + pure_exc_aff, V[9] + inh_aff)
                + V[4] * diff_fe(TFmli, V[0] + pure_exc_aff, V[9] + inh_aff)
                - 2.0 * V[17]
            )
        )

    def A18(V, inh_aff=0, pure_exc_aff=0):  # dCpcgoc/dt
        return (
            1.0
            / T
            * (
                (TFpc(V[0] + pure_exc_aff, V[9] + inh_aff, w) - V[10])
                * (TFgoc(V[8] + pure_exc_aff, V[0], V[1] + inh_aff, w) - V[1])
                + V[13] * diff_fgrc_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + V[3] * diff_fe(TFpc, V[0] + pure_exc_aff, V[9] + inh_aff)
                + V[18] * diff_fgoc_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                + V[16] * diff_fi(TFpc, V[0] + pure_exc_aff, V[9] + inh_aff)
                + V[19] * diff_fm_goc(TFgoc, V[8] + pure_exc_aff, V[0], V[1] + inh_aff)
                - 2.0 * V[18]
            )
        )

    def A19(V, inh_aff=0, pure_exc_aff=0):  # dCpcmossy/dt
        return (
            1.0
            / T
            * (
                V[17] * diff_fi(TFpc, V[0] + pure_exc_aff, V[9] + inh_aff)
                + V[4] * diff_fe(TFpc, V[0] + pure_exc_aff, V[9] + inh_aff)
                - 2.0 * V[19]
            )
        )

    def Diff_OP(V, inh_aff=0, pure_exc_aff=0):
        return np.array(
            [
                A(V, inh_aff=inh_aff, pure_exc_aff=pure_exc_aff)
                for A in (
                    A0,
                    A1,
                    A2,
                    A3,
                    A4,
                    A5,
                    A6,
                    A7,
                    A8,
                    A9,
                    A10,
                    A11,
                    A12,
                    A13,
                    A14,
                    A15,
                    A16,
                    A17,
                    A18,
                    A19,
                )
            ],
            dtype=object,
        )

    return Diff_OP


def integrate_first_order(
    TFgrc, TFgoc, TFmli, TFpc, CI_vec, t, w, fmossy, Ngrc, Ngoc, Nmossy, Nmli, Npc, T, verbose=False
):
    """First-order mean-field integration: only the population means
    ``dnu/dt = (TF(...) - nu) / T`` are evolved (no covariance dynamics). The state
    is kept in the same 20-dim layout as :func:`integrate_second_order`
    (covariances left at their initial value, usually 0) so the two integrators are
    interchangeable; the mossy state (index 8) is clamped to ``fmossy`` at each step."""
    X = np.array(CI_vec, dtype=float)
    X_vett = np.zeros((len(t), 20))
    dt = t[1] - t[0]
    for i in range(len(t)):
        fgrc, fgoc, fm, fmli, fpc = X[0], X[1], X[8], X[9], X[10]
        X[0] += dt / T * (TFgrc(fm, fgoc, w) - fgrc)
        X[1] += dt / T * (TFgoc(fm, fgrc, fgoc, w) - fgoc)
        X[9] += dt / T * (TFmli(fgrc, fmli, w) - fmli)
        X[10] += dt / T * (TFpc(fgrc, fmli, w) - fpc)
        X[8] = fmossy[i]
        X_vett[i, :] = X
    if verbose:
        print("first-order prediction:", X)
    return X_vett


def integrate_second_order(
    TFgrc,
    TFgoc,
    TFmli,
    TFpc,
    CI_vec,
    t,
    w,
    fmossy,
    Ngrc,
    Ngoc,
    Nmossy,
    Nmli,
    Npc,
    T,
    verbose=False,
    method="euler",
):
    """Integrate the second-order master equation (means + covariances); the mossy state
    (index 8) is clamped to ``fmossy`` at each step. ``method`` selects the time stepper:
    ``"euler"`` (default) is explicit Euler, the scheme used by the reference TVB
    implementation (kept as default for alignment); ``"rk4"`` is classic 4th-order
    Runge-Kutta, more stable/accurate on the stiff covariance dynamics (opt-in). Returns
    ``X`` of shape ``(len(t), 20)``."""
    X = np.array(CI_vec, dtype=float)
    X_vett = np.zeros((len(t), 20))
    dt = t[1] - t[0]
    Diff_OP = build_up_differential_operator(
        TFgrc,
        TFgoc,
        TFmli,
        TFpc,
        w,
        Ngrc=Ngrc,
        Ngoc=Ngoc,
        Nmossy=Nmossy,
        Nmli=Nmli,
        Npc=Npc,
        T=T,
    )

    def deriv(V, fm):
        """dV/dt with the mossy mean held at the clamp ``fm`` during the (RK4) stage."""
        V = np.array(V, dtype=float)
        V[8] = fm
        return np.asarray(Diff_OP(V), dtype=float)

    for i in range(len(t)):
        if method == "euler":
            # faithful to the reference/TVB scheme: one Euler step on the current state, then
            # clamp the mossy mean to the drive (the derivative sees the previous clamp).
            X = X + dt * np.asarray(Diff_OP(X), dtype=float)
            X[8] = fmossy[i]
        else:  # classic 4th-order Runge-Kutta (mossy held)
            fm = fmossy[i]
            k1 = deriv(X, fm)
            k2 = deriv(X + 0.5 * dt * k1, fm)
            k3 = deriv(X + 0.5 * dt * k2, fm)
            k4 = deriv(X + dt * k3, fm)
            X = X + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            X[8] = fm  # clamp the mossy mean to the drive
        X_vett[i, :] = X
    if verbose:
        print("second-order prediction:", X)
    return X_vett
