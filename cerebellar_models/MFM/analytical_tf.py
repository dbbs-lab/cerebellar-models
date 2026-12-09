import json
import os

import matplotlib.pyplot as plt
import numpy as np
import scipy.special as special
import yaml
from matplotlib.colors import LinearSegmentedColormap, Normalize
from scipy.optimize import minimize


def erfc_func(muV, sV, TvN, Vthre, Gl, Cm, alpha):
    """TF expression: nu_out."""
    return 0.5 / TvN * Gl / Cm * special.erfc((Vthre - muV) / np.sqrt(2) / sV) * alpha


def effective_Vthre(Y, muV, sV, TvN, Gl, Cm, alpha):
    """Inverse of erfc_func: threshold that reproduces the numerical rate Y."""
    return muV + np.sqrt(2) * sV * special.erfcinv((1 / alpha) * (Y * 2 * TvN * Cm / Gl))


def threshold_func(muV, sV, TvN, muGn, *P):
    """
    Phenomenological threshold in the fluctuation moments. The basis is chosen by
    len(P): 5 -> ntmf EGLIF linear threshold [1, v, s, t, log muGn]
    (threshold_func_EGLIF); otherwise -> ntmf second-order eff_thresh basis
    [1, v, s, t, v2, s2, t2, v*s, v*t, s*t] (NO log term), truncated to len(P).
    """
    muV0, DmuV0 = -60e-3, 10e-3
    sV0, DsV0 = 4e-3, 6e-3
    TvN0, DTvN0 = 0.5, 1.0
    v = (muV - muV0) / DmuV0
    s = (sV - sV0) / DsV0
    t = (TvN - TvN0) / DTvN0
    if len(P) == 5:
        basis = [1.0, v, s, t, np.log(muGn)]
    else:
        basis = [1.0, v, s, t, v * v, s * s, t * t, v * s, v * t, s * t]
    return sum(P[k] * basis[k] for k in range(len(P)))


# number of threshold-polynomial coefficients for each expansion order
# 1 = ntmf EGLIF linear parity (5-term, with log muGn)
# 2 = ntmf eff_thresh second-order (10-term, NO log)
_N_P_BY_ORDER = {1: 5, 2: 10}


def compute_statistics_eglif(fe, fi, XX, params, use_plv=True):
    """
    Fluctuation moments (muV, sigmaV, tauV).
    If ``use_plv`` is True each channel's mean conductance ``muG`` is scaled by its
    phase-locking value ``c["plv"]`` (defaults to 1.0 when a channel has no PLV).
    """
    exc, inh = params["exc"], params["inh"]
    Gl, Cm, El = params["Gl"], params["Cm"], params["El"]
    if len(fe) != len(exc):
        raise ValueError(f"expected {len(exc)} excitatory rates, got {len(fe)}")
    if len(fi) != len(inh):
        raise ValueError(f"expected {len(inh)} inhibitory rates, got {len(fi)}")
    # presynaptic rates are physically non-negative; clamp so the master-equation
    # finite-difference derivatives (which probe fe/fi ± df/2) stay in the TF domain
    # and never drive sV^2 negative. The fitting grids are already >= 0, so this is a
    # no-op there.
    fe = [np.maximum(f, 0.0) for f in fe]
    fi = [np.maximum(f, 0.0) for f in fi]

    pe = [c.get("plv", 1.0) if use_plv else 1.0 for c in exc]
    pi = [c.get("plv", 1.0) if use_plv else 1.0 for c in inh]
    # per-connection synaptic gain (default 1.0): scales the effective quantal
    # conductance Q of each channel, the knob tuned in tuning_MFM.py
    ge = [c.get("gain", 1.0) for c in exc]
    gi = [c.get("gain", 1.0) for c in inh]
    muGe = [c["Q"] * g * c["K"] * c["Te"] * f * p for c, g, f, p in zip(exc, ge, fe, pe)]
    muGi = [c["Q"] * g * c["K"] * c["Ti"] * f * p for c, g, f, p in zip(inh, gi, fi, pi)]
    muG = Gl + sum(muGe) + sum(muGi)  # total input conductance
    muV = (
        np.e
        * (
            sum(g * c["Ee"] for g, c in zip(muGe, exc))
            + sum(g * c["Ei"] for g, c in zip(muGi, inh))
            + Gl * El
        )
        - XX
    ) / muG
    muGn, Tm = muG / Gl, Cm / muG

    sV2, Tv_num = 0.0, 0.0
    # shot-noise variance uses the EFFECTIVE convergence K·plv (same as the mean muGe),
    # so the PLV reduces the mean AND the fluctuations consistently — matching Lorenzi's
    # K_eff = K·plv (applied everywhere) and the numerical TF (built with K·plv synapses).
    # plv multiplies the K·f count; the per-event amplitude U keeps Q·gain (no plv).
    for c, g, f, p in zip(exc, ge, fe, pe):
        U, Te = c["Q"] * g / muG * (c["Ee"] - muV), c["Te"]
        sV2 = sV2 + (2 * Tm + Te) * ((np.e * U * Te) / (2 * (Te + Tm))) ** 2 * c["K"] * p * f
        Tv_num = Tv_num + c["K"] * p * (f + 1e-9) * U**2 * Te**2 * np.e**2
    for c, g, f, p in zip(inh, gi, fi, pi):
        U, Ti = c["Q"] * g / muG * (c["Ei"] - muV), c["Ti"]
        sV2 = sV2 + (2 * Tm + Ti) * ((np.e * U * Ti) / (2 * (Ti + Tm))) ** 2 * c["K"] * p * f
        Tv_num = Tv_num + c["K"] * p * (f + 1e-9) * U**2 * Ti**2 * np.e**2
    sV = np.sqrt(sV2)
    Tv = 0.5 * Tv_num / ((sV + 1e-20) ** 2)
    TvN = Tv * Gl / Cm
    return muV, sV + 1e-20, muGn, TvN


def analytical_tf_rate(fe, fi, XX, alpha, params, P, use_plv=True):
    """Analytical TF output rate for excitatory rate(s) ``fe`` and inhibitory rate(s) ``fi``."""
    muV, sV, muGn, TvN = compute_statistics_eglif(fe, fi, XX, params, use_plv=use_plv)
    return erfc_func(
        muV, sV, TvN, threshold_func(muV, sV, TvN, muGn, *P), params["Gl"], params["Cm"], alpha
    )


def fit_two_step(Fout, fe, fi, w, params, alpha, maxiter=50000, verbose=False, poly_order=2):
    """Step 1: fit in threshold space; step 2: fit in rate space. Returns (P, MSE).

    ``poly_order`` selects the threshold-polynomial expansion: 1 -> 5 coefficients
    (ntmf EGLIF parity: linear + log muGn), 2 -> 10 coefficients (ntmf eff_thresh:
    quadratic/cross, NO log term; better shape for near-linear MLI/BC/SC templates)."""
    muV, sV, muGn, TvN = compute_statistics_eglif(fe, fi, w, params)

    i = np.where((Fout > 0.0) & (Fout < Fout.max()))
    Vth = effective_Vthre(Fout[i], muV[i], sV[i], TvN[i], params["Gl"], params["Cm"], alpha)
    ok = np.isfinite(Vth)
    if ok.sum() < 6:  # alpha too small: threshold not defined
        return None, np.inf

    res1 = lambda p: np.mean(
        (Vth[ok] - threshold_func(muV[i][ok], sV[i][ok], TvN[i][ok], muGn[i][ok], *p)) ** 2
    )
    p0 = np.zeros(_N_P_BY_ORDER[poly_order])
    p0[0] = -50e-3
    P = minimize(res1, p0).x

    res2 = lambda p: np.mean((Fout - analytical_tf_rate(fe, fi, w, alpha, params, p)) ** 2)
    r = minimize(
        res2,
        P,
        method="nelder-mead",
        options={"xatol": 1e-7, "fatol": 1e-6, "maxiter": maxiter, "maxfev": maxiter},
    )
    if verbose:
        print(f"  step 1 P [mV]: {np.round(P * 1e3, 3)}")
        print(f"  step 2 P [mV]: {np.round(r.x * 1e3, 3)}   MSE = {r.fun:.3f} Hz^2")
    return r.x, r.fun


def fit_alpha_and_P(Fout, fe, fi, w, params, alpha0, P0):
    """Joint refinement of (alpha, P) in rate space, from a starting point."""

    def obj(x):
        if x[0] <= 0:
            return np.inf
        return np.mean((Fout - analytical_tf_rate(fe, fi, w, x[0], params, x[1:])) ** 2)

    r = minimize(
        obj,
        np.r_[alpha0, P0],
        method="nelder-mead",
        options={"xatol": 1e-8, "fatol": 1e-8, "maxiter": 100000, "maxfev": 100000},
    )
    return r.x[0], r.x[1:], r.fun


def nest_to_mf(constants, exc_specs, inh_specs, name="cell"):
    """
    Convert NEST-unit E-GLIF ``constants`` (ms, mV, pF, pA, nS/ms) to the SI
    parameter dictionary used by the MF formulas. ``exc_specs`` / ``inh_specs``
    are lists of channels, each a dict with ``Q`` (S), ``K`` (in-degree) and
    ``receptor`` (the NEST ``tau_syn{r}`` / ``E_rev{r}`` that channel uses).
    """
    ms, mV, pF, pA = 1e-3, 1e-3, 1e-12, 1e-12

    def channel(spec, t_key, e_key):
        r = spec["receptor"]
        return {
            "Q": spec["Q"],
            "K": spec["K"],
            t_key: constants[f"tau_syn{r}"] * ms,
            e_key: constants[f"E_rev{r}"] * mV,
        }

    out = {
        "name": name,
        "N": 1,
        "Cm": constants["C_m"] * pF,
        "tau_m": constants["tau_m"] * ms,
        "El": constants["E_L"] * mV,
        "V_reset": constants["V_reset"] * mV,
        "V_th": constants["V_th"] * mV,
        "t_ref": constants["t_ref"] * ms,
        "A1": constants["A1"] * pA,
        "A2": constants["A2"] * pA,
        "I_e": constants["I_e"] * pA,
        "k_1": constants["k_1"] / ms,
        "k_2": constants["k_2"] / ms,
        "k_adap": constants["k_adap"] * 1e-9 / ms,
        "exc": [channel(s, "Te", "Ee") for s in exc_specs],
        "inh": [channel(s, "Ti", "Ei") for s in inh_specs],
    }
    out["Gl"] = out["Cm"] / out["tau_m"]  # S
    return out


# single shared colour source (see cerebellar_models/MFM/utils.py)
from cerebellar_models.MFM.utils import CELL_COLORS as _CELL_COLORS


def _cell_cmap(cell_name):
    color = _CELL_COLORS.get(cell_name, [0.275, 0.800, 0.275, 1.0])
    return LinearSegmentedColormap.from_list(cell_name, [(1, 1, 1, 1), color])


class AnalyticalTransferFunction:
    """
    Holds a fitted (or loaded) analytical TF: the gain ``alpha``, the threshold
    coefficients ``P`` and the SI parameter set needed to evaluate it. The TF
    has ``n_exc`` excitatory and ``n_inh`` inhibitory inputs; ``tags`` lists the
    excitatory labels first, the inhibitory labels last.
    """

    def __init__(
        self,
        cell_name,
        params,
        alpha,
        P,
        tags,
        freq_axes=None,
        mse=None,
        label_tags=None,
        conn_weights=None,
        use_plv=True,
    ):
        self.cell_name = cell_name
        self.params = params
        self.alpha = float(alpha)
        self.P = np.asarray(P, dtype=float)
        self.tags = list(tags)  # [exc labels..., inh labels...]
        self.n_exc = len(self.params["exc"])
        self.n_inh = len(self.params["inh"])
        if len(self.tags) != self.n_exc + self.n_inh:
            raise ValueError(
                f"tags {self.tags} inconsistent with {self.n_exc} exc + {self.n_inh} inh channels"
            )
        self.freq_axes = None if freq_axes is None else [np.asarray(a) for a in freq_axes]
        self.mse = None if mse is None else float(mse)
        self.label_tags = dict(label_tags) if label_tags else {}
        self.conn_weights = dict(conn_weights) if conn_weights else {}
        self.use_plv = use_plv

    def set_plv(self, conn_plv, default=1.0):
        """Aggregate per-connection PLV scalars ``{conn_tag: value}`` into each channel's
        ``plv`` as a K-weighted mean over the connections fused into that channel."""
        for tag, chan in zip(self.tags, self.params["exc"] + self.params["inh"]):
            pairs = [
                (conn_plv[t], self.conn_weights.get(t, 1.0))
                for t in self.label_tags.get(tag, [])
                if t in conn_plv
            ]
            pairs = [(v, w) for v, w in pairs if v is not None and not np.isnan(v)]
            wsum = sum(w for _, w in pairs)
            if pairs and wsum > 0:
                chan["plv"] = float(sum(v * w for v, w in pairs) / wsum)
            else:
                chan["plv"] = default
        return self

    def set_gains(self, tag_gains, default=1.0):
        """Set the per-channel synaptic gain from ``{channel_tag: gain}`` (channels are
        identified by their entry in :attr:`tags`). Missing tags keep ``default``.
        The gain scales the channel's effective conductance Q in the TF; it is the
        connection knob optimised by ``tuning_MFM.py``."""
        for tag, chan in zip(self.tags, self.params["exc"] + self.params["inh"]):
            chan["gain"] = float(tag_gains.get(tag, default))
        return self

    def gains(self):
        """Current per-channel gains as ``{channel_tag: gain}`` (1.0 if unset)."""
        return {
            tag: float(chan.get("gain", 1.0))
            for tag, chan in zip(self.tags, self.params["exc"] + self.params["inh"])
        }

    def load_plv(self, plv_path, metric="plv_mid", default=1.0):
        with open(plv_path) as f:
            plv = json.load(f)

        def _value(entry):
            if metric in ("plv_mid", "plv_mean"):
                return entry.get(metric, np.nan)
            return entry.get("plv_per_frequency", {}).get(metric, np.nan)

        return self.set_plv({t: _value(e) for t, e in plv.items()}, default=default)

    @property
    def exc_tags(self):
        return self.tags[: self.n_exc]

    @property
    def inh_tags(self):
        return self.tags[self.n_exc :]

    def evaluate(self, *rates):
        n = self.n_exc + self.n_inh
        if len(rates) == n:
            w = 0.0
        elif len(rates) == n + 1:
            w = rates[n]
        else:
            raise TypeError(f"{self.cell_name} TF takes {n} rates (+optional w), got {len(rates)}")
        fe = list(rates[: self.n_exc])
        fi = list(rates[self.n_exc : n])
        return analytical_tf_rate(fe, fi, w, self.alpha, self.params, self.P, use_plv=self.use_plv)

    __call__ = evaluate

    def evaluate_on_grid(self, freq_axes=None):
        """Evaluate on the stored (exc..., inh...) grid; returns an array in tags order."""
        axes = freq_axes if freq_axes is not None else self.freq_axes
        if axes is None:
            raise RuntimeError("No freq_axes available; pass one explicitly.")
        grids = np.meshgrid(*[np.asarray(a) for a in axes], indexing="ij")
        return self.evaluate(*grids)

    @classmethod
    def load(cls, cell_name, output_dir="output_analytical_TFs"):
        """Load a saved analytical TF from ``output_dir/analyticalTF_{cell_name}.json``."""
        path = os.path.join(output_dir, f"analyticalTF_{cell_name}.json")
        with open(path) as f:
            d = json.load(f)
        return cls(
            cell_name,
            d["params"],
            d["alpha"],
            d["P"],
            d["tags"],
            freq_axes=d.get("freq_axes"),
            mse=d.get("mse"),
            label_tags=d.get("label_tags"),
            conn_weights=d.get("conn_weights"),
            use_plv=d.get("use_plv", True),
        )

    def save(self, output_dir="output_analytical_TFs"):
        os.makedirs(output_dir, exist_ok=True)
        path = os.path.join(output_dir, f"analyticalTF_{self.cell_name}.json")

        def _clean(v):
            return v.item() if isinstance(v, np.generic) else v

        def _clean_channels(channels):
            return [{k: _clean(v) for k, v in c.items()} for c in channels]

        params = {}
        for k, v in self.params.items():
            if k in ("exc", "inh"):
                params[k] = _clean_channels(v)
            else:
                params[k] = _clean(v)

        syn = {
            tag: {"role": "exc", "Q_nS": c["Q"] * 1e9, "K": c["K"]}
            for tag, c in zip(self.exc_tags, self.params["exc"])
        }
        syn.update(
            {
                tag: {"role": "inh", "Q_nS": c["Q"] * 1e9, "K": c["K"]}
                for tag, c in zip(self.inh_tags, self.params["inh"])
            }
        )
        d = {
            "cell_name": self.cell_name,
            "synaptic_inputs": syn,
            "params": params,
            "alpha": self.alpha,
            "P": self.P.tolist(),
            "tags": self.tags,
            "freq_axes": None if self.freq_axes is None else [a.tolist() for a in self.freq_axes],
            "mse": self.mse,
            "label_tags": self.label_tags,
            "conn_weights": self.conn_weights,
            "use_plv": self.use_plv,
        }
        with open(path, "w") as f:
            json.dump(d, f, indent=2)
        print(f"Analytical TF saved → {path}")
        return path

    def metrics(self, numerical_mean):
        """RMSE / MAE / max|err| / R² of the analytical TF against a numerical grid (tags order)."""
        an = self.evaluate_on_grid()
        numerical_mean = np.asarray(numerical_mean)
        r = numerical_mean - an
        return {
            "RMSE": float(np.sqrt((r**2).mean())),
            "MAE": float(np.abs(r).mean()),
            "maxAE": float(np.abs(r).max()),
            "R2": float(1 - (r**2).sum() / ((numerical_mean - numerical_mean.mean()) ** 2).sum()),
        }

    def summary(self):
        print(f"Cell    : {self.cell_name.replace('_', ' ')}")
        print(f"Inputs  : exc={self.exc_tags}, inh={self.inh_tags}")
        print(f"alpha   : {self.alpha:.3f}")
        print("P [mV]  : " + ", ".join(f"P{i}={p * 1e3:.2f}" for i, p in enumerate(self.P)))
        if self.freq_axes is not None:
            for tag, ax in zip(self.tags, self.freq_axes):
                print(f"Domain  : {tag} [{ax[0]:.1f}–{ax[-1]:.1f} Hz]")
        if self.mse is not None:
            print(f"Fit MSE : {self.mse:.3f} Hz^2  (RMSE {np.sqrt(self.mse):.2f} Hz)")

    def plot_tf(self, numerical_tf=None, save=True, n=60, output_dir="."):
        """3D surface of the analytical TF over its first excitatory × first
        inhibitory inputs. TFs with extra channels (e.g. the Golgi cell's 2nd
        excitatory input -> 3D template) are plotted as a slice with those extra
        channels held at their mid-range value."""
        if self.freq_axes is None:
            raise RuntimeError("No freq_axes stored; cannot pick a plotting domain.")
        ne = self.n_exc
        exc_tag, inh_tag = self.tags[0], self.tags[ne]
        fe_ax, fi_ax = self.freq_axes[0], self.freq_axes[ne]
        FE, FI = np.meshgrid(
            np.linspace(fe_ax[0], fe_ax[-1], n), np.linspace(fi_ax[0], fi_ax[-1], n)
        )
        # extra channels (beyond the first exc and first inh) held at mid-range
        extra_exc = [ax[len(ax) // 2] for ax in self.freq_axes[1:ne]]
        extra_inh = [ax[len(ax) // 2] for ax in self.freq_axes[ne + 1 :]]
        Z = self.evaluate(FE, *extra_exc, FI, *extra_inh)

        num_mean = num_FE = num_FI = None
        zmax = Z.max()
        if numerical_tf is not None:
            ie = numerical_tf.tags.index(exc_tag)
            ii = numerical_tf.tags.index(inh_tag)
            exc_axis, inh_axis = numerical_tf.freq_axes[ie], numerical_tf.freq_axes[ii]
            arr = np.moveaxis(numerical_tf.tf_mean, (ie, ii), (0, 1))  # [exc, inh, rest...]
            if arr.ndim > 2:  # slice the remaining axes at their mid bin
                mid = tuple(
                    numerical_tf.tf_mean.shape[k] // 2
                    for k in range(numerical_tf.tf_mean.ndim)
                    if k not in (ie, ii)
                )
                arr = arr[(slice(None), slice(None)) + mid]
            num_mean = arr.T  # [inh, exc]
            num_FE, num_FI = np.meshgrid(exc_axis, inh_axis)
            zmax = max(zmax, num_mean.max())

        cmap = _cell_cmap(self.cell_name)
        norm = Normalize(0, zmax)
        cell_label = self.cell_name.replace("_", " ")

        fig = plt.figure(figsize=(7.5, 6))
        ax = fig.add_subplot(111, projection="3d")
        ax.plot_surface(
            FE, FI, Z, facecolors=cmap(norm(Z)), rstride=1, cstride=1, lw=0, alpha=0.85, shade=False
        )
        ax.plot_wireframe(FE, FI, Z, rstride=6, cstride=6, color="k", lw=0.3, alpha=0.35)
        if num_mean is not None:
            ax.scatter(
                num_FE,
                num_FI,
                num_mean,
                c="k",
                s=10,
                edgecolor="w",
                linewidth=0.3,
                depthshade=False,
            )
        ax.set_xlabel(f"{exc_tag} [Hz]", labelpad=6)
        ax.set_ylabel(f"{inh_tag} [Hz]", labelpad=6)
        ax.set_zlabel(f"{cell_label} [Hz]", labelpad=6)
        ax.set_zlim(0, zmax)
        ax.view_init(elev=18, azim=-150)
        title = f"{cell_label}   α = {self.alpha:.2f}"
        if len(self.tags) > 2:
            held = ", ".join(f"{t}=mid" for t in self.tags[1:ne] + self.tags[ne + 1 :])
            title += f"  ({held})"
        if self.mse is not None:
            title += f"   RMSE = {np.sqrt(self.mse):.1f} Hz"
        ax.set_title(title)
        cb = fig.colorbar(
            plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax, shrink=0.55, pad=0.0, fraction=0.03
        )
        cb.set_label(f"{cell_label} [Hz]")
        # enlarge the 3D cube to fill the figure (tight_layout shrinks 3D axes badly)
        try:
            ax.set_box_aspect(None, zoom=1.3)
        except TypeError:
            pass
        fig.subplots_adjust(left=0.0, right=0.98, bottom=0.03, top=0.95)

        if save:
            os.makedirs(output_dir, exist_ok=True)
            fig.savefig(os.path.join(output_dir, f"analyticalTF_{self.cell_name}.png"), dpi=150)
        return fig


# --------------------------------------------------------------------------- #
# Fitting driver                                                              #
# --------------------------------------------------------------------------- #


class AnalyticalTransferFunctionFitting:

    def __init__(
        self,
        scaffold_path,
        yaml_path,
        tf_dict_path,
        cell_name,
        numerical_tf,
        cut=2,
    ):
        self.cell_name = cell_name
        self.cut = cut
        self.numerical_tf = numerical_tf

        self._convergences, self._synapses_per_pair = self._scaffold_convergences(scaffold_path)
        self.params, self.exc_labels, self.inh_labels = self._build_params(
            yaml_path, tf_dict_path, cell_name
        )
        self._prepare_template()
        self._apply_template_plv()
        self._fit = None

    def _apply_template_plv(self):
        """Mirror the numerical template's PLV onto self.params BEFORE fitting, so P
        is optimised in the same K·plv-scaled conductance space the result evaluates
        in. Without this the fit runs at plv=1 while the result applies K·plv, and
        the two disagree (bad RMSE / negative R²). K-weighted mean per fused label,
        exactly like AnalyticalTransferFunction.set_plv."""
        plv_meta = getattr(self.numerical_tf, "plv", None) or {"use_plv": False}
        if not plv_meta.get("use_plv"):
            return
        conn_plv = plv_meta.get("values", {})
        tags = self.exc_labels + self.inh_labels
        for tag, chan in zip(tags, self.params["exc"] + self.params["inh"]):
            pairs = [
                (conn_plv[t], self.conn_K.get(t, 1.0))
                for t in self.label_tags.get(tag, [])
                if t in conn_plv and conn_plv[t] is not None and not np.isnan(conn_plv[t])
            ]
            wsum = sum(w for _, w in pairs)
            chan["plv"] = (
                float(sum(v * w for v, w in pairs) / wsum) if (pairs and wsum > 0) else 1.0
            )

    # -- SNN info ----------------------------------------------------------- #

    @staticmethod
    def _scaffold_convergences(scaffold_path):
        from bsb import from_storage

        from cerebellar_models.analysis import StructureReport
        from cerebellar_models.MFM.utils import build_models_cwd

        # load from the repo root so the config's relative component path resolves (works from
        # any directory the script is launched from).
        scaffold_path = os.path.abspath(scaffold_path)
        with build_models_cwd():
            scaffold = from_storage(scaffold_path)
            report = StructureReport(scaffold)
            conn_table = report.plots["connectivity_table"]
            conn_table.update()
            conv = {
                ps.tag: float(np.mean(arr))
                for ps, arr in zip(
                    scaffold.get_connectivity_sets(), conn_table.get_convergences().values()
                )
            }
            spp = {
                ps.tag: float(np.mean(arr))
                for ps, arr in zip(
                    scaffold.get_connectivity_sets(), conn_table.get_nb_synapse_per_pair().values()
                )
            }
        return conv, spp

    @staticmethod
    def _load_yaml(yaml_path):
        with open(yaml_path) as f:
            data = yaml.safe_load(f)
        if "$import" not in data:
            return data
        import_info = data.pop("$import")
        ref = import_info["ref"].split("#")[0]
        base_path = (
            ref
            if os.path.isabs(ref)
            else os.path.join(os.path.dirname(os.path.abspath(yaml_path)), ref)
        )
        base = AnalyticalTransferFunctionFitting._load_yaml(base_path)
        return AnalyticalTransferFunctionFitting._deep_merge(base, data)

    @staticmethod
    def _deep_merge(base, override):
        result = dict(base)
        for k, v in override.items():
            if k in result and isinstance(result[k], dict) and isinstance(v, dict):
                result[k] = AnalyticalTransferFunctionFitting._deep_merge(result[k], v)
            else:
                result[k] = v
        return result

    def _build_params(self, yaml_path, tf_dict_path, cell_name):
        circuit = self._load_yaml(yaml_path)
        with open(tf_dict_path) as f:
            tf_dict = json.load(f)

        nest_cfg = circuit["simulations"]["nest_basal_activity"]
        constants = nest_cfg["cell_models"][cell_name]["constants"]
        conn_models = nest_cfg["connection_models"]
        connectivity = circuit.get("connectivity", {})
        cell_conns = tf_dict[cell_name]["connections"]

        # group connections by label (see class docstring for the Q/K rule)
        groups = {}
        self.label_tags = {}
        self.conn_K = {}  # per-connection convergence K, used to weight the per-connection PLV
        for tag, info in cell_conns.items():
            label = info["label"]
            self.label_tags.setdefault(label, []).append(tag)
            syn = conn_models[tag]["synapses"][0]
            receptor = int(syn.get("receptor_type", 1))
            K = self._convergences[tag]
            self.conn_K[tag] = K
            spp = self._synapses_per_pair.get(tag, 1.0)
            Q = float(syn["weight"]) * spp * 1e-9  # nS -> S
            pre = connectivity.get(tag, {}).get("presynaptic", {}).get("cell_types", [tag])
            g = groups.setdefault(label, {"receptor": receptor, "K": 0.0, "Qs": [], "pops": set()})
            if g["receptor"] != receptor:
                raise ValueError(f"label '{label}' mixes receptor types")
            g["K"] += K
            g["Qs"].append(Q)
            g["pops"].update(pre)

        for g in groups.values():
            g["E_rev"] = constants[f"E_rev{g['receptor']}"]
            g["Q"] = float(np.mean(g["Qs"])) if g["Qs"] else 0.0
            g["K"] = g["K"] / max(len(g["pops"]), 1)

        # excitatory = reversal above leak (depolarizing), inhibitory otherwise;
        # order by reversal (descending) for a deterministic channel ordering
        El = constants["E_L"]
        labels = sorted(groups, key=lambda l: groups[l]["E_rev"], reverse=True)
        exc_labels = [l for l in labels if groups[l]["E_rev"] > El]
        inh_labels = [l for l in labels if groups[l]["E_rev"] <= El]
        if not exc_labels or not inh_labels:
            raise ValueError(
                f"{cell_name}: expected both exc and inh inputs, got "
                f"exc={exc_labels}, inh={inh_labels}"
            )

        def specs(lbls):
            return [
                {"Q": groups[l]["Q"], "K": groups[l]["K"], "receptor": groups[l]["receptor"]}
                for l in lbls
            ]

        params = nest_to_mf(constants, specs(exc_labels), specs(inh_labels), name=cell_name)
        return params, exc_labels, inh_labels

    def _prepare_template(self):
        ntf = self.numerical_tf
        order = self.exc_labels + self.inh_labels
        idx = [ntf.tags.index(l) for l in order]
        c = self.cut
        axes = [ntf.freq_axes[k][c:] for k in idx]
        n_exc = len(self.exc_labels)
        self.Fe_axes = axes[:n_exc]
        self.Fi_axes = axes[n_exc:]

        sl = tuple(slice(c, None) for _ in idx)
        # reorder numerical axes to [exc..., inh...], drop the cut bins
        self.MEAN = np.moveaxis(ntf.tf_mean, idx, range(len(idx)))[sl]
        self.SD = np.moveaxis(ntf.tf_std, idx, range(len(idx)))[sl]

        grids = np.meshgrid(*axes, indexing="ij")
        self.fe_grids = grids[:n_exc]  # one per excitatory channel
        self.fi_grids = grids[n_exc:]  # one per inhibitory channel
        self.w = np.zeros_like(self.MEAN)

    def _make_result(self, alpha, P, mse):
        # Mirror the numerical template's PLV provenance: if it was built with PLV-scaled
        # K, apply the same per-connection values here so the analytical K scaling matches.
        plv_meta = getattr(self.numerical_tf, "plv", None) or {"use_plv": False}
        use_plv = bool(plv_meta.get("use_plv", False))
        res = AnalyticalTransferFunction(
            self.numerical_tf.cell_name,
            self.params,
            alpha,
            P,
            self.exc_labels + self.inh_labels,
            freq_axes=self.Fe_axes + self.Fi_axes,
            mse=mse,
            label_tags=self.label_tags,
            conn_weights=self.conn_K,
            use_plv=use_plv,
        )
        if use_plv:
            res.set_plv(plv_meta.get("values", {}))
        return res

    # -- fitting ------------------------------------------------------------ #

    def fit(
        self, alpha=4.5, save=True, output_dir="output_analytical_TFs", verbose=True, poly_order=2
    ):
        """Two-step fit at a fixed gain ``alpha``. Returns an AnalyticalTransferFunction."""
        P, mse = fit_two_step(
            self.MEAN,
            self.fe_grids,
            self.fi_grids,
            self.w,
            self.params,
            alpha,
            verbose=verbose,
            poly_order=poly_order,
        )
        self._fit = self._make_result(alpha, P, mse)
        if save:
            self._fit.save(output_dir)
        return self._fit

    def _scan_alpha(self, alphas, poly_order=2):
        out = [
            fit_two_step(
                self.MEAN,
                self.fe_grids,
                self.fi_grids,
                self.w,
                self.params,
                a,
                poly_order=poly_order,
            )
            for a in alphas
        ]
        return np.array([o[1] for o in out]), [o[0] for o in out]

    def optimize_alpha(
        self,
        alpha_coarse=None,
        alpha_fine=None,
        save=True,
        output_dir="output_analytical_TFs",
        verbose=True,
        poly_order=2,
    ):
        """
        Coarse + fine scan of alpha followed by a joint (alpha, P) refinement.
        ``poly_order`` (1 linear / 2 second-order) sets the threshold-polynomial
        expansion. Returns the optimised AnalyticalTransferFunction.
        """
        if alpha_coarse is None:
            alpha_coarse = np.round(np.arange(1.0, 15.001, 0.25), 2)
        if alpha_fine is None:
            # start at 1.0: the 2nd-order fit favours lower alpha (~1.8) for MLI/BC/SC
            alpha_fine = np.round(np.arange(1.0, 6.001, 0.05), 2)

        self.scan_coarse = (alpha_coarse, self._scan_alpha(alpha_coarse, poly_order)[0])
        mse_fine, Ps = self._scan_alpha(alpha_fine, poly_order)
        self.scan_fine = (alpha_fine, mse_fine)

        b = int(np.nanargmin(mse_fine))
        a_opt, P_opt, mse_opt = fit_alpha_and_P(
            self.MEAN,
            self.fe_grids,
            self.fi_grids,
            self.w,
            self.params,
            alpha_fine[b],
            Ps[b],
        )
        self._fit = self._make_result(a_opt, P_opt, mse_opt)
        if verbose:
            print(
                f"{self.numerical_tf.cell_name}: best fine-scan α = {alpha_fine[b]:.2f} "
                f"→ joint α* = {a_opt:.3f}   RMSE = {np.sqrt(mse_opt):.2f} Hz"
            )
        if save:
            self._fit.save(output_dir)
        return self._fit

    # -- plotting ----------------------------------------------------------- #

    def plot_tf(self, save=True, output_dir="."):
        """3D surface of the current fit on top of the numerical dots (1-exc/1-inh only)."""
        if self._fit is None:
            raise RuntimeError("Run fit() or optimize_alpha() first.")
        return self._fit.plot_tf(numerical_tf=self.numerical_tf, save=save, output_dir=output_dir)

    def plot_fit(self, save=True, output_dir="."):
        """
        Sections at fixed (primary) inhibition: numerical (diamonds, ±SD) vs
        analytical (lines). Any extra excitatory/inhibitory channels are held at
        their mid-range value; the x axis is the first excitatory channel and the
        colour the first inhibitory channel.
        """
        if self._fit is None:
            raise RuntimeError("Run fit() or optimize_alpha() first.")
        fe_ax = self.Fe_axes[0]
        fi_ax = self.Fi_axes[0]
        fe = np.linspace(fe_ax[0], fe_ax[-1], 200)
        cmap = plt.cm.viridis
        n = len(fi_ax)

        # hold the non-plotted channels at their middle grid value
        extra_exc = [ax[len(ax) // 2] for ax in self.Fe_axes[1:]]
        extra_inh = [ax[len(ax) // 2] for ax in self.Fi_axes[1:]]
        mid_exc = [len(ax) // 2 for ax in self.Fe_axes[1:]]
        mid_inh = [len(ax) // 2 for ax in self.Fi_axes[1:]]

        # left: numerical-vs-analytical sections; right: fit-coefficient bars
        fig, (ax, axp) = plt.subplots(
            1, 2, figsize=(10, 4.5), gridspec_kw={"width_ratios": [2.3, 1]}
        )
        for j, fi0 in enumerate(fi_ax):
            col = cmap(j / max(n - 1, 1))
            sl = (slice(None), *mid_exc, j, *mid_inh)
            ax.errorbar(
                fe_ax,
                self.MEAN[sl],
                yerr=self.SD[sl],
                color=col,
                marker="D",
                ms=4,
                capsize=2,
                elinewidth=1,
                lw=0,
            )
            ax.plot(fe, self._fit.evaluate(fe, *extra_exc, fi0, *extra_inh), color=col)
        m = self._fit.metrics(self.MEAN)
        ax.set_title(
            f"{self.numerical_tf.cell_name}   α = {self._fit.alpha:.2f}   RMSE = {m['RMSE']:.1f} Hz"
        )
        ax.set_xlabel(f"{self.exc_labels[0]} [Hz]")
        ax.set_ylabel(f"{self.numerical_tf.cell_name.replace('_', ' ')} [Hz]")
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=Normalize(fi_ax[0], fi_ax[-1]))
        fig.colorbar(sm, ax=ax, label=f"{self.inh_labels[0]} [Hz]")

        # P coefficients (threshold expansion, in mV)
        P_mV = np.asarray(self._fit.P) * 1e3
        bar_col = _cell_cmap(self.numerical_tf.cell_name)(0.7)
        axp.bar(range(len(P_mV)), P_mV, color=bar_col, edgecolor="k", linewidth=0.5)
        axp.axhline(0, color="k", lw=0.6)
        axp.set_xticks(range(len(P_mV)))
        axp.set_xticklabels([f"P{i}" for i in range(len(P_mV))])
        axp.set_ylabel("P [mV]")
        axp.set_title("fit coefficients")
        for i, v in enumerate(P_mV):
            axp.annotate(
                f"{v:.1f}",
                (i, v),
                textcoords="offset points",
                xytext=(0, 3 if v >= 0 else -10),
                ha="center",
                fontsize=7,
            )
        for s in ("top", "right"):
            axp.spines[s].set_visible(False)
        fig.tight_layout()

        if save:
            os.makedirs(output_dir, exist_ok=True)
            fig.savefig(
                os.path.join(output_dir, f"analyticalTF_fit_{self.numerical_tf.cell_name}.png"),
                dpi=150,
            )
        return fig


def plot_pc_zpm_fit(fitter_zp, fitter_zm, save=True, output_dir=".", mli_levels=3):
    """Overlay the analytical-vs-numerical PC transfer functions for the two
    microzones on one figure: Z+ (orange) and Z- (green). Left panel = GrC
    sections at a few MLI levels (numerical diamonds + analytical lines, faint→bold
    = low→high MLI); right panel = fit-coefficient (P) bars, Z+ vs Z-."""
    COL = {"Z+": "#f0912b", "Z-": "#5cb85c"}  # paper orange / green
    pairs = [("Z+", fitter_zp), ("Z-", fitter_zm)]

    fig, (ax, axp) = plt.subplots(1, 2, figsize=(10, 4.5), gridspec_kw={"width_ratios": [2.3, 1]})
    for name, ft in pairs:
        if ft._fit is None:
            raise RuntimeError(f"PC {name}: run optimize_alpha()/fit() first")
        fe_ax, fi_ax = ft.Fe_axes[0], ft.Fi_axes[0]
        fe = np.linspace(fe_ax[0], fe_ax[-1], 200)
        c = COL[name]
        idxs = np.unique(np.linspace(0, len(fi_ax) - 1, mli_levels).round().astype(int))
        for k, j in enumerate(idxs):
            a = 0.35 + 0.65 * (k / max(len(idxs) - 1, 1))
            ax.plot(fe_ax, ft.MEAN[:, j], ls="none", marker="D", ms=4, color=c, alpha=a)
            ax.plot(
                fe,
                ft._fit.evaluate(fe, fi_ax[j]),
                color=c,
                alpha=a,
                label=f"PC {name}" if k == len(idxs) - 1 else None,
            )
    ax.set_xlabel("GrC [Hz]")
    ax.set_ylabel("Purkinje cell [Hz]")
    ax.set_title(
        "PC Z+ vs Z-: analytical (lines) vs numerical (diamonds)\nfaint→bold = low→high MLI"
    )
    ax.legend(frameon=False)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

    # P coefficients side by side (mV)
    w = 0.4
    for i, (name, ft) in enumerate(pairs):
        P = np.asarray(ft._fit.P) * 1e3
        axp.bar(
            np.arange(len(P)) + (i - 0.5) * w,
            P,
            w,
            color=COL[name],
            edgecolor="k",
            linewidth=0.5,
            label=f"PC {name}",
        )
    axp.axhline(0, color="k", lw=0.6)
    nP = len(np.asarray(fitter_zp._fit.P))
    axp.set_xticks(range(nP))
    axp.set_xticklabels([f"P{i}" for i in range(nP)])
    axp.set_ylabel("P [mV]")
    axp.set_title("fit coefficients")
    axp.legend(frameon=False, fontsize=8)
    for s in ("top", "right"):
        axp.spines[s].set_visible(False)
    fig.tight_layout()

    if save:
        os.makedirs(output_dir, exist_ok=True)
        fig.savefig(os.path.join(output_dir, "analyticalTF_fit_PC_Zpm.png"), dpi=150)
    return fig
