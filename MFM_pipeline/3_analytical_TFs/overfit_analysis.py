"""Principled model-selection / overfitting check for the threshold polynomial.

  * alpha is refit JOINTLY with P (same as production) in every CV fold, so the
    check reflects the real (alpha, P) model, not P at a frozen alpha;
  * candidate models are NESTED-BY-MEANING groups, not an arbitrary positional
    truncation:
        lin(4)       = [1, v, s, t]
        EGLIF(5)     = [1, v, s, t, log muGn]              (ntmf threshold_func_EGLIF)
        lin+quad(7)  = [1, v, s, t, v2, s2, t2]            (+ pure quadratics)
        full(10)     = [1, v, s, t, v2, s2, t2, vs, vt, st] (ntmf eff_thresh)
  * a LASSO on the 10-term threshold regression reports WHICH terms survive, so
    'how many P' is answered by the data, not by column order.

For each cell/group: train RMSE, 5-fold CV RMSE (joint alpha,P), AIC/BIC with
k = n_terms + 1 (the +1 is alpha).
"""

import matplotlib

from cerebellar_models.MFM.utils import cfg

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize
from sklearn.linear_model import LassoCV
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler

from cerebellar_models.MFM.analytical_tf import (
    AnalyticalTransferFunctionFitting,
    compute_statistics_eglif,
    effective_Vthre,
    erfc_func,
)
from cerebellar_models.MFM.numerical_tf import NumericalTransferFunction

NUM = "../2_numerical_TFs/output_TFs"
CFG = [
    ("granule_cell", "granule_cell", cfg.circuit("Z-")),
    ("golgi_cell", "golgi_cell", cfg.circuit("Z-")),
    ("basket_cell", "basket_cell", cfg.circuit("Z-")),
    ("stellate_cell", "stellate_cell", cfg.circuit("Z-")),
    ("MLI", "basket_cell", cfg.circuit("Z-")),
    ("purkinje_cell_Z-", "purkinje_cell", cfg.circuit("Z-")),
    ("purkinje_cell_Z+", "purkinje_cell", cfg.circuit("Z+")),
]
MU0, DMU = -60e-3, 10e-3
S0, DS = 4e-3, 6e-3
T0, DT = 0.5, 1.0
# full design: [1, v, s, t, log muGn, v2, s2, t2, vs, vt, st]  (log at col 4)
COLNAMES = ["1", "v", "s", "t", "logG", "v2", "s2", "t2", "vs", "vt", "st"]
GROUPS = {
    "lin(4)": [0, 1, 2, 3],
    "EGLIF(5)": [0, 1, 2, 3, 4],
    "lin+quad(7)": [0, 1, 2, 3, 5, 6, 7],
    "full(10)": [0, 1, 2, 3, 5, 6, 7, 8, 9, 10],
}


def design(muV, sV, TvN, muGn):
    v = (muV - MU0) / DMU
    s = (sV - S0) / DS
    t = (TvN - T0) / DT
    return np.column_stack(
        [np.ones_like(v), v, s, t, np.log(muGn), v * v, s * s, t * t, v * s, v * t, s * t]
    )


def rate(muV, sV, TvN, X, cols, alpha, P, Gl, Cm):
    return erfc_func(muV, sV, TvN, X[:, cols] @ P, Gl, Cm, alpha)


def _alpha0(M, muV, sV, TvN, X, cols, Gl, Cm):
    """Coarse alpha: for each alpha, linear step-1 P, keep the min rate-MSE."""
    msk = (M > 0) & (M < M.max())
    idx = np.where(msk)[0]
    best = (2.0, np.inf)
    for a in np.arange(1.0, 6.01, 0.25):
        Vt = effective_Vthre(M[msk], muV[msk], sV[msk], TvN[msk], Gl, Cm, a)
        ok = np.isfinite(Vt)
        if ok.sum() < len(cols) + 1:
            continue
        P, *_ = np.linalg.lstsq(X[np.ix_(idx[ok], cols)], Vt[ok], rcond=None)
        mse = np.mean((M - rate(muV, sV, TvN, X, cols, a, P, Gl, Cm)) ** 2)
        if mse < best[1]:
            best = (a, mse)
    return best[0]


def fit_joint(M, muV, sV, TvN, X, cols, Gl, Cm, a0):
    """Joint (alpha, P) fit in rate space, linear step-1 init at a0."""
    msk = (M > 0) & (M < M.max())
    idx = np.where(msk)[0]
    Vt = effective_Vthre(M[msk], muV[msk], sV[msk], TvN[msk], Gl, Cm, a0)
    ok = np.isfinite(Vt)
    P0, *_ = np.linalg.lstsq(X[np.ix_(idx[ok], cols)], Vt[ok], rcond=None)

    def obj(x):
        if x[0] <= 0:
            return 1e18
        return np.mean((M - rate(muV, sV, TvN, X, cols, x[0], x[1:], Gl, Cm)) ** 2)

    r = minimize(
        obj,
        np.r_[a0, P0],
        method="nelder-mead",
        options={"xatol": 1e-7, "fatol": 1e-6, "maxiter": 40000, "maxfev": 40000},
    )
    return r.x[0], r.x[1:]


def analyse(template, cell_name, yaml):
    num = NumericalTransferFunction.load(cell_name=template, output_dir=NUM)
    f = AnalyticalTransferFunctionFitting(
        scaffold_path=cfg.scaffold,
        yaml_path=yaml,
        tf_dict_path=cfg.tf_dict,
        cell_name=cell_name,
        numerical_tf=num,
        cut=0,
    )
    M = np.asarray(f.MEAN).ravel()
    fe = [np.asarray(a).ravel() for a in f.fe_grids]
    fi = [np.asarray(a).ravel() for a in f.fi_grids]
    w = np.asarray(f.w)
    w = w.ravel() if w.ndim > 0 else w
    muV, sV, muGn, TvN = compute_statistics_eglif(fe, fi, w, f.params, use_plv=False)
    muV, sV, muGn, TvN = map(np.ravel, (muV, sV, muGn, TvN))
    X = design(muV, sV, TvN, muGn)
    Gl, Cm = f.params["Gl"], f.params["Cm"]
    N = M.size
    kf = KFold(n_splits=5, shuffle=True, random_state=0)

    rows = {}
    for name, cols in GROUPS.items():
        a0 = _alpha0(M, muV, sV, TvN, X, cols, Gl, Cm)
        a_full, P_full = fit_joint(M, muV, sV, TvN, X, cols, Gl, Cm, a0)
        train = np.sqrt(np.mean((M - rate(muV, sV, TvN, X, cols, a_full, P_full, Gl, Cm)) ** 2))
        cvs = []
        for tr, te in kf.split(M):
            at, Pt = fit_joint(M[tr], muV[tr], sV[tr], TvN[tr], X[tr], cols, Gl, Cm, a0)
            pred = rate(muV[te], sV[te], TvN[te], X[te], cols, at, Pt, Gl, Cm)
            cvs.append(np.sqrt(np.mean((M[te] - pred) ** 2)))
        cvs = np.array(cvs)
        k = len(cols) + 1  # + alpha
        mse = train**2
        rows[name] = dict(
            train=train,
            cv=cvs.mean(),
            cvsd=cvs.std(),
            alpha=a_full,
            aic=N * np.log(mse) + 2 * k,
            bic=N * np.log(mse) + k * np.log(N),
        )

    # LASSO on the full 10-term threshold regression (which terms survive)
    cols = GROUPS["full(10)"]
    a0 = rows["full(10)"]["alpha"]
    msk = (M > 0) & (M < M.max())
    idx = np.where(msk)[0]
    Vt = effective_Vthre(M[msk], muV[msk], sV[msk], TvN[msk], Gl, Cm, a0)
    ok = np.isfinite(Vt)
    Xl = X[np.ix_(idx[ok], cols[1:])]  # drop intercept (LASSO fits its own)
    Xs = StandardScaler().fit_transform(Xl)
    las = LassoCV(cv=5, n_alphas=100, max_iter=200000, random_state=0).fit(Xs, Vt[ok])
    names = [COLNAMES[c] for c in cols[1:]]
    surv = [n for n, c in zip(names, las.coef_) if abs(c) > 1e-10]
    return rows, surv


def main():
    fig, axes = plt.subplots(2, 4, figsize=(16, 7))
    axes = axes.ravel()
    order = list(GROUPS.keys())
    print(f"{'cell':16s} | group        train   CV(mean±sd)   gap |   AIC     BIC")
    for k, (template, cell_name, yaml) in enumerate(CFG):
        rows, surv = analyse(template, cell_name, yaml)
        print(f"\n{template}")
        for g in order:
            r = rows[g]
            print(
                f"{'':16s} | {g:11s} {r['train']:5.2f}  {r['cv']:5.2f}±{r['cvsd']:4.2f}  "
                f"{r['cv']-r['train']:5.2f} | {r['aic']:7.0f} {r['bic']:7.0f}"
            )
        best_cv = min(order, key=lambda g: rows[g]["cv"])
        best_bic = min(order, key=lambda g: rows[g]["bic"])
        print(
            f"{'':16s} -> best CV: {best_cv}   best BIC: {best_bic}   "
            f"LASSO keeps ({len(surv)}/9): {surv}"
        )
        ax = axes[k]
        tr = [rows[g]["train"] for g in order]
        cv = [rows[g]["cv"] for g in order]
        sd = [rows[g]["cvsd"] for g in order]
        xi = range(len(order))
        ax.plot(xi, tr, "o-", color="0.5", label="train")
        ax.errorbar(xi, cv, yerr=sd, fmt="s-", color="C3", label="CV")
        ax.set_xticks(list(xi))
        ax.set_xticklabels(order, rotation=35, fontsize=7)
        ax.set_title(template, fontsize=9)
        ax.set_ylabel("RMSE [Hz]")
        ax.legend(fontsize=7)
    for j in range(len(CFG), len(axes)):
        axes[j].axis("off")
    fig.tight_layout()
    fig.savefig("figs/overfit_check.png", dpi=130)
    print("\nsaved figs/overfit_check.png")


if __name__ == "__main__":
    main()
