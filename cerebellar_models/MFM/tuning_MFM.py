"""
Tuning of the cerebellar mean-field network dynamics by optimising the
**per-connection synaptic gains** so the MFM reproduces the SNN input/output
response curves (mossy drive vs population firing).

This mirrors the Auto-MFM genetic-optimisation pipeline
(``mfm_gentic_optim.py``): an NSGA-II multi-objective search over two objectives
(response-curve error, slope error), ``DefaultMultiObjectiveTermination``, a
per-generation Pareto callback and a knee-point final selection. The only change
is *what* is optimised: instead of the four per-population TF gains ``alpha``, we
tune the synaptic gain of every inter-population connection (``mf_to_GrC``,
``GoC_to_GrC``, ``GrC_to_GoC``, ..., ``MLI_to_PC``).

Classes
-------
- :class:`BuildTargetsSNN`   build mf-drive-vs-firing target curves from the SNN
  runs in ``1_snn_simulations`` (MLI = basket + stellate pooled; first 500 ms of
  each run discarded), fit slope/intercept per population, save to json + plots.
- :class:`TuningMFM`         NSGA-II tuning of the connection gains against those
  targets, parallelised, with per-generation tracking plots, Pareto front + knee
  selection, and the final gains saved to json (loadable by ``simulate_mfm.py``).
- :class:`~cerebellar_models.MFM.simulate_mfm.SimulateforValidation`  run an SNN
  stimulation protocol and the tuned MFM side by side (SNN raster + SNN-vs-MFM mean firing).
"""

import json
import os
from datetime import datetime
from multiprocessing import Pool

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from pymoo.algorithms.moo.nsga2 import NSGA2
from pymoo.algorithms.moo.nsga3 import NSGA3
from pymoo.core.callback import Callback
from pymoo.core.problem import Problem
from pymoo.indicators.hv import HV
from pymoo.optimize import minimize
from pymoo.termination.default import DefaultMultiObjectiveTermination
from pymoo.util.ref_dirs import get_reference_directions

# MFM core: the simulation driver plus the shared population constants/helpers and the
# SNN-protocol validation class (moved here from tuning so validation lives with the MFM)
from cerebellar_models.MFM.simulate_mfm import (
    DEFAULT_CI_VEC,
    DEFAULT_NETWORK_SIZES,
    MFM_POPS,
    SNN_TO_MFM,
    MeanFieldSimulation,
    SimulateforValidation,
    default_cell_names,
    per_cell_rates,
)

# per-population colours (shared with the companion figures)
from cerebellar_models.MFM.utils import pop_colors  # single shared colour source


# --------------------------------------------------------------------------- #
# shared helpers                                                              #
# --------------------------------------------------------------------------- #
def find_knee(F):
    """Knee of a 2-objective Pareto front F (normalised max-distance to the chord)."""
    f_min, f_max = F.min(axis=0), F.max(axis=0)
    denom = np.where(f_max - f_min == 0, 1, f_max - f_min)
    Fn = (F - f_min) / denom
    p1 = Fn[np.argmin(Fn[:, 0])]
    p2 = Fn[np.argmin(Fn[:, 1])]
    line = p2 - p1
    length = np.linalg.norm(line)
    if length == 0:
        return 0
    dists = np.abs(np.cross(line, p1 - Fn)) / length
    return int(np.argmax(dists))


def select_solution(F, n_pop=None):
    """Pick one solution from a Pareto front.

    2 objectives -> knee point. Otherwise MIN-MAX over the error objectives: the
    solution whose WORST objective is the smallest, so no single population (nor its
    low-input level) is sacrificed. ``n_pop`` limits the pick to the leading columns;
    if None, all columns are used. For ``rmse_intercepts`` pass None so the 4 intercept
    (low-input level) columns count too -- they are now true low-drive errors, relative
    and comparable to the RMSE columns. A knee/min-distance compromise, by contrast, can
    leave one pop very bad while the others are ~perfect."""
    F = np.atleast_2d(F)
    if F.shape[1] == 2:
        return find_knee(F)
    cols = F[:, :n_pop] if n_pop else F
    return int(np.argmin(cols.max(axis=1)))


# --------------------------------------------------------------------------- #
# 1. SNN targets                                                              #
# --------------------------------------------------------------------------- #
class BuildTargetsSNN:
    """Build mf-drive-vs-firing target curves (slope + intercept per population)
    from the SNN simulations in ``1_snn_simulations``.

    Reuses :class:`~cerebellar_models.MFM.snn_for_mfm.SNNSimulate_forMFM` to read the
    already-run per-frequency ``.nio`` recordings. The firing rate of each population
    is measured over ``[transient, stim_duration]`` so the leading ``transient``
    (500 ms by default) is discarded; basket and stellate are pooled into ``MLI``.
    """

    def __init__(
        self,
        config_path,
        scaffold_path,
        snn_output_path,
        mf_stims,
        tf_json=None,
        stim_duration=5000.0,
        transient=500.0,
        output_dir="output_MFM_targets",
    ):
        from cerebellar_models.MFM.snn_for_mfm import SNNSimulate_forMFM

        self.mf_stims = np.asarray(mf_stims, dtype=float)
        self.output_dir = output_dir
        self.microzone = "Z+" if "Z+" in str(config_path) else "Z-"  # for the target plot colours
        self.snn = SNNSimulate_forMFM(
            mf_stims=self.mf_stims,
            config_path=config_path,
            scaffold_path=scaffold_path,
            tf_json=tf_json,
            output_path=snn_output_path,
            stim_duration=stim_duration,
            transient=transient,
        )
        self.curves = None  # {pop: {"mf","fr_mean","fr_std"}}
        self.targets = None  # {pop: {... , "slope","intercept"}}

    def build_curves(self, ignored_ct=None):
        """Read every frequency's recording and measure the per-population firing rate
        (mean ± std across cells), pooling basket + stellate into MLI."""
        from cerebellar_models.analysis.spiking_results import SpikingResults

        self.snn._ensure_scaffold()
        # accumulate per-cell rates per MFM population at each drive
        acc = {pop: [] for pop in MFM_POPS}
        for i, (rate, start, stop) in enumerate(self.snn.windows):
            sr = SpikingResults(
                scaffold=self.snn.scaffold,
                simulation_name=self.snn.sim_name,
                time_from=start,
                time_to=stop,
                folder_nio=self.snn._freq_folder(i),
                ignored_ct=ignored_ct,
            )
            dur_s = (stop - start) / 1e3
            pooled = {pop: [] for pop in MFM_POPS}
            for st, pop, n in zip(sr.filt_spikes, sr.populations, sr.nb_neurons):
                mfm = SNN_TO_MFM.get(pop)
                if mfm is None or n <= 0:
                    continue
                pooled[mfm].append(per_cell_rates(st, n, dur_s))
            for pop in MFM_POPS:
                cells = np.concatenate(pooled[pop]) if pooled[pop] else np.array([np.nan])
                acc[pop].append((float(np.mean(cells)), float(np.std(cells))))
            del sr

        self.curves = {}
        for pop in MFM_POPS:
            means = np.array([m for m, _ in acc[pop]])
            stds = np.array([s for _, s in acc[pop]])
            self.curves[pop] = {"mf": self.mf_stims, "fr_mean": means, "fr_std": stds}
        return self.curves

    def fit_targets(self):
        """Linear fit (slope, intercept) of firing vs mossy drive for each population."""
        if self.curves is None:
            self.build_curves()
        self.targets = {}
        for pop, c in self.curves.items():
            ok = np.isfinite(c["fr_mean"])
            slope, intercept = np.polyfit(c["mf"][ok], c["fr_mean"][ok], 1)
            self.targets[pop] = {
                "mf": c["mf"].tolist(),
                "fr_mean": c["fr_mean"].tolist(),
                "fr_std": c["fr_std"].tolist(),
                "slope": float(slope),
                "intercept": float(intercept),
            }
        return self.targets

    def save(self, path=None):
        """Save targets (+ plot) and return the json path."""
        if self.targets is None:
            self.fit_targets()
        os.makedirs(self.output_dir, exist_ok=True)
        path = path or os.path.join(self.output_dir, "snn_targets.json")
        with open(path, "w") as f:
            json.dump(self.targets, f, indent=2)
        self.plot(os.path.splitext(path)[0] + ".png")  # png follows the json name
        print(f"SNN targets saved → {path}")
        return path

    def plot(self, output_path=None):
        if self.targets is None:
            self.fit_targets()
        os.makedirs(self.output_dir, exist_ok=True)
        fig, axes = plt.subplots(1, len(MFM_POPS), figsize=(3.2 * len(MFM_POPS), 3.2), sharex=True)
        cols = pop_colors(self.microzone)
        for ax, pop in zip(np.atleast_1d(axes), MFM_POPS):
            t = self.targets[pop]
            mf = np.array(t["mf"])
            mean = np.array(t["fr_mean"])
            std = np.array(t["fr_std"])
            col = cols.get(pop, "k")
            # firing rate >= 0: clamp the lower edge so the symmetric std band of a
            # right-skewed population (e.g. sparsely-active GrC) is not drawn negative
            ax.fill_between(
                mf,
                np.maximum(mean - std, 0.0),
                mean + std,
                color=col,
                alpha=0.22,
                lw=0,
                label="SNN ± std",
            )
            ax.plot(
                mf,
                t["slope"] * mf + t["intercept"],
                "-",
                color="0.15",
                lw=1.6,
                zorder=2,
                label=f"fit (slope {t['slope']:.2f}, intercept {t['intercept']:.2f})",
            )
            ax.plot(
                mf, mean, "o", color=col, ms=5, mec="white", mew=0.6, zorder=3, label="SNN mean"
            )
            ax.set_title(pop, color=col, fontweight="bold")
            ax.set_xlabel("mossy drive [Hz]")
            ax.legend(fontsize=7, frameon=False)
            ax.spines[["top", "right"]].set_visible(False)
        np.atleast_1d(axes)[0].set_ylabel("firing rate [Hz]")
        fig.suptitle("SNN response-curve targets (500 ms transient discarded)")
        fig.tight_layout()
        out = output_path or os.path.join(self.output_dir, "snn_targets.png")
        fig.savefig(out, dpi=150)
        plt.close(fig)
        return out


# --------------------------------------------------------------------------- #
# 2. gain tuning (NSGA-II)                                                     #
# --------------------------------------------------------------------------- #
# worker-side cache: the base TFs are loaded once per process, then the gains are
# re-applied on every evaluation (set_gains writes every channel, so there is no
# cross-evaluation leakage). This is the parallelisation improvement over the
# reference, which reloaded the TFs on every individual.
_WORKER = {}


# number of objectives per objective mode
N_OBJ = {"curve_slope": 2, "slopes": 4, "slopes_intercepts": 8, "rmse_intercepts": 8}


def _worker_init(
    tf_dir,
    cell_names,
    network_sizes,
    ci_vec,
    sim_kwargs,
    targets,
    eval_drives,
    var_keys,
    slope_pops,
    mode,
    objective,
    use_plv,
    reg_lambda=0.0,
):
    from cerebellar_models.MFM.analytical_tf import AnalyticalTransferFunction

    tfs = {
        lbl: AnalyticalTransferFunction.load(cell_names[lbl], output_dir=tf_dir) for lbl in MFM_POPS
    }
    if use_plv is not None:
        for t in tfs.values():
            t.use_plv = use_plv
    _WORKER.update(
        tfs=tfs,
        network_sizes=network_sizes,
        ci_vec=ci_vec,
        sim_kwargs=sim_kwargs,
        targets=targets,
        eval_drives=np.asarray(eval_drives, dtype=float),
        var_keys=var_keys,
        slope_pops=slope_pops,
        mode=mode,
        objective=objective,
        reg_lambda=reg_lambda,
    )


def _per_pop_line_fit(curves, eval_drives):
    """Least-squares (slope, intercept) of each population's MFM response curve."""
    return {pop: np.polyfit(eval_drives, curves[pop], 1) for pop in MFM_POPS}


def _objective_vector(curves, targets, eval_drives, slope_pops, objective):
    """Objective vector against the SNN targets.

    - ``"slopes"`` (4 objectives): per-population slope error of GrC, GoC, MLI, PC.
    - ``"slopes_intercepts"`` (8 objectives): per-population slope error *and* intercept
      error (4 slopes then 4 intercepts), so both the gain and the level of every
      response curve are fit.
    - ``"curve_slope"`` (2 objectives, reference-style): f1 = response-curve error
      (|MFM-SNN|/SNN_std, summed over pops, averaged over drives); f2 = mean squared
      slope error over ``slope_pops``.
    - ``"rmse_intercepts"`` (8 objectives): per-population point-wise RMSE of the
      response curve *and* per-population intercept error (4 RMSE then 4 intercepts).
      Both are made relative (divided by the pop's mean SNN firing) so GrC and PC
      weigh comparably; the intercept term is the error of the MFM response at the
      *lowest* eval drive vs the SNN there -- the true low-input level, which a
      linear-fit extrapolation would miss when the MFM curve bends at low drive.
    """
    if objective in ("slopes", "slopes_intercepts"):
        fit = _per_pop_line_fit(curves, eval_drives)
        slope_err = [float((fit[p][0] - targets[p]["slope"]) ** 2) for p in MFM_POPS]
        if objective == "slopes":
            return slope_err
        interc_err = [float((fit[p][1] - targets[p]["intercept"]) ** 2) for p in MFM_POPS]
        return slope_err + interc_err

    if objective == "rmse_intercepts":
        lo = int(np.argmin(eval_drives))  # lowest drive = the true low-input level
        rmse_err, interc_err = [], []
        for p in MFM_POPS:
            mf = np.array(targets[p]["mf"])
            tgt = np.interp(eval_drives, mf, targets[p]["fr_mean"])
            scale = max(float(np.mean(targets[p]["fr_mean"])), 1e-6)
            cp = np.asarray(curves[p])
            rmse = np.sqrt(np.mean(((cp - tgt) / scale) ** 2))
            rmse_err.append(float(rmse))
            interc_err.append(float(abs(cp[lo] - tgt[lo]) / scale))
        return rmse_err + interc_err

    errs = []
    for k, d in enumerate(eval_drives):
        e = 0.0
        for pop in MFM_POPS:
            mf = np.array(targets[pop]["mf"])
            mean = np.interp(d, mf, targets[pop]["fr_mean"])
            std = max(np.interp(d, mf, targets[pop]["fr_std"]), 1e-6)
            e += abs(curves[pop][k] - mean) / std
        errs.append(e)
    f1 = float(np.mean(errs))
    slope_err = [
        (np.polyfit(eval_drives, curves[pop], 1)[0] - targets[pop]["slope"]) ** 2
        for pop in slope_pops
    ]
    return [f1, float(np.mean(slope_err))]


def _evaluate_individual(var_vec):
    """Evaluate one decision vector (connection gains or per-pop alphas depending on
    ``mode``): apply it, run the MFM response curve, return the two objectives.
    Invalid/NaN rates are penalised (mirrors the reference)."""
    w = _WORKER
    n_obj = N_OBJ[w["objective"]]
    params = {k: float(v) for k, v in zip(w["var_keys"], var_vec)}
    sim = MeanFieldSimulation(w["tfs"], w["network_sizes"], w["ci_vec"], **w["sim_kwargs"])
    if w["mode"] == "alpha":
        sim.set_alphas(params)
    else:
        sim.set_gains(params)
    try:
        resp = sim.response_curve(w["eval_drives"])
        curves = {pop: resp[pop] for pop in MFM_POPS}
    except Exception:
        return [1e6] * n_obj
    if any(not np.all(np.isfinite(curves[pop])) for pop in MFM_POPS):
        return [1e6] * n_obj
    F = _objective_vector(curves, w["targets"], w["eval_drives"], w["slope_pops"], w["objective"])
    # L2 gain regularisation (gains only): add lambda*mean((g-1)^2) to EVERY objective
    # so that, among fit-equivalent solutions, the one with gains closest to 1 dominates
    # -> breaks the sloppy-parameter degeneracy (e.g. mf_to_GrC pinned at the bound).
    reg = w.get("reg_lambda", 0.0)
    if reg and w["mode"] == "gains":
        pen = reg * float(np.mean((np.asarray(var_vec, dtype=float) - 1.0) ** 2))
        F = [f + pen for f in F]
    return F


class GainTuningProblem(Problem):
    """pymoo problem: minimise (response-curve error, slope error) over the decision
    variables (connection gains, or per-pop alphas when ``mode == "alpha"``). Each
    generation is evaluated in parallel across ``n_cpu`` workers."""

    def __init__(
        self,
        tf_dir,
        cell_names,
        network_sizes,
        ci_vec,
        sim_kwargs,
        targets,
        eval_drives,
        var_keys,
        xl,
        xu,
        slope_pops,
        mode="gains",
        objective="curve_slope",
        use_plv=None,
        n_cpu=1,
        reg_lambda=0.0,
    ):
        super().__init__(
            n_var=len(var_keys), n_obj=N_OBJ[objective], xl=np.asarray(xl), xu=np.asarray(xu)
        )
        self.init_args = (
            tf_dir,
            cell_names,
            network_sizes,
            ci_vec,
            sim_kwargs,
            targets,
            eval_drives,
            var_keys,
            slope_pops,
            mode,
            objective,
            use_plv,
            reg_lambda,
        )
        self.n_cpu = n_cpu

    def _evaluate(self, X, out, *args, **kwargs):
        if self.n_cpu == 1:
            _worker_init(*self.init_args)
            F = [_evaluate_individual(x) for x in X]
        else:
            with Pool(self.n_cpu, initializer=_worker_init, initargs=self.init_args) as pool:
                F = pool.map(_evaluate_individual, list(X))
        out["F"] = np.array(F)


class TrackOptimizationCallback(Callback):
    """Per-generation tracking: records the Pareto front, hypervolume and knee point,
    and every ``plot_every`` generations writes a snapshot figure (front + HV +
    knee-objective trends) plus the raw ``pareto_gen_XXX.npz``."""

    def __init__(self, out_dir, plot_every=5, obj_labels=None):
        super().__init__()
        self.out_dir = out_dir
        self.plot_every = plot_every
        self.obj_labels = obj_labels
        os.makedirs(out_dir, exist_ok=True)
        self.gens, self.F_per_gen, self.hv_per_gen, self.sel_per_gen = [], [], [], []
        self.ref_point = None

    def notify(self, algorithm):
        gen = algorithm.n_gen
        F = algorithm.opt.get("F")
        X = algorithm.opt.get("X")
        if self.obj_labels is None:
            self.obj_labels = [f"obj{j}" for j in range(F.shape[1])]
        if self.ref_point is None:
            ref = np.max(algorithm.pop.get("F"), axis=0) * 1.1
            self.ref_point = np.where(ref <= 0, 1.0, ref)
        hv = HV(ref_point=self.ref_point)(F)
        sel = F[select_solution(F, n_pop=len(MFM_POPS))]
        self.gens.append(gen)
        self.F_per_gen.append(F.copy())
        self.hv_per_gen.append(hv)
        self.sel_per_gen.append(sel.copy())
        print(
            f"[gen {gen:03d}] mean F = {np.round(F.mean(axis=0), 4)} | HV = {hv:.4g} "
            f"| selected = {np.round(sel, 4)}",
            flush=True,
        )

        np.savez(os.path.join(self.out_dir, f"pareto_gen_{gen:03d}.npz"), F=F, X=X)
        if gen % self.plot_every == 0:
            self._snapshot(gen)

    def _snapshot(self, gen):
        F = self.F_per_gen[-1]
        sel_arr = np.array(self.sel_per_gen)
        labels = self.obj_labels
        fig, ax = plt.subplots(1, 3, figsize=(14, 4))
        si = select_solution(F, n_pop=len(MFM_POPS))
        if F.shape[1] == 2:
            ax[0].scatter(F[:, 0], F[:, 1], c="steelblue", edgecolors="k")
            ax[0].scatter(F[si, 0], F[si, 1], c="gold", s=160, marker="*", edgecolors="k", zorder=5)
            ax[0].set(xlabel=labels[0], ylabel=labels[1], title=f"Pareto gen {gen}")
        else:
            # parallel coordinates of the current front; selected solution highlighted
            xs = np.arange(F.shape[1])
            for row in F:
                ax[0].plot(xs, row, color="steelblue", alpha=0.3, lw=0.8)
            ax[0].plot(xs, F[si], color="gold", lw=2.5, marker="*", ms=12, zorder=5)
            ax[0].set_xticks(xs)
            ax[0].set_xticklabels(labels, rotation=30)
            ax[0].set(ylabel="objective (slope error)", title=f"Pareto gen {gen}")
        ax[1].plot(self.gens, self.hv_per_gen, "-o", color="k")
        ax[1].set(xlabel="generation", ylabel="hypervolume", title="Hypervolume")
        for j, lbl in enumerate(labels):
            ax[2].plot(self.gens, sel_arr[:, j], "-o", ms=3, label=lbl)
        ax[2].set(
            xlabel="generation", ylabel="selected objectives", title="Selected-solution trend"
        )
        ax[2].legend(fontsize=8)
        for a in ax:
            a.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(os.path.join(self.out_dir, f"tracking_gen_{gen:03d}.png"), dpi=120)
        plt.close(fig)


def optimization(
    problem, algorithm, ftol=0.05, period=5, n_gen=100, n_skip=5, seed=1, callback=None
):
    """Run NSGA-II with the default multi-objective termination (as in the reference)."""
    termination = DefaultMultiObjectiveTermination(
        ftol=ftol, period=period, n_max_gen=n_gen, n_skip=n_skip
    )
    return minimize(problem, algorithm, termination, seed=seed, verbose=True, callback=callback)


class TuningMFM:
    """Orchestrate the NSGA-II tuning of the connection gains against the SNN targets.

    :param targets: targets dict or path to the json from :class:`BuildTargetsSNN`
    :param eval_drives: mossy drives at which the response curve is evaluated during
        optimisation (fewer = faster; defaults to ``[4, 40, 80]`` as in the reference)
    :param gain_bounds: ``(lo, hi)`` bounds applied to every connection gain
    :param n_cpu: number of parallel workers for the genetic algorithm
    """

    def __init__(
        self,
        targets,
        tf_dir="MFM_pipeline/3_analytical_TFs/output_analytical_TFs",
        microzone="Z-",
        cell_names=None,
        network_sizes=None,
        ci_vec=None,
        eval_drives=(4, 40, 80),
        mode="gains",
        objective="curve_slope",
        gain_bounds=(0.2, 3.0),
        alpha_bounds=(0.3, 3.0),
        slope_pops=None,
        gain_bounds_override=None,
        reg_lambda=0.0,
        use_plv=None,
        order=2,
        sim_len=0.5,
        dt=1e-4,
        T=3.5e-3,
        w=0.0,
        seed=None,
        n_cpu=1,
        output_dir=None,
    ):
        if mode not in ("gains", "alpha"):
            raise ValueError(f"mode must be 'gains' or 'alpha', got {mode!r}")
        if objective not in N_OBJ:
            raise ValueError(f"objective must be one of {sorted(N_OBJ)}, got {objective!r}")
        self.mode = mode
        self.objective = objective
        # objective axis labels per mode
        if objective == "slopes":
            self.obj_labels = [f"slope {p}" for p in MFM_POPS]
        elif objective == "slopes_intercepts":
            self.obj_labels = [f"slope {p}" for p in MFM_POPS] + [f"interc {p}" for p in MFM_POPS]
        elif objective == "rmse_intercepts":
            self.obj_labels = [f"rmse {p}" for p in MFM_POPS] + [f"interc {p}" for p in MFM_POPS]
        else:
            self.obj_labels = ["response-curve error", "slope error"]
        self.targets = self._load_targets(targets)
        self.tf_dir = tf_dir
        self.cell_names = cell_names or default_cell_names(microzone)
        self.network_sizes = network_sizes or DEFAULT_NETWORK_SIZES
        self.ci_vec = list(ci_vec) if ci_vec is not None else list(DEFAULT_CI_VEC)
        self.eval_drives = np.asarray(eval_drives, dtype=float)
        self.slope_pops = list(slope_pops) if slope_pops else list(MFM_POPS)
        self.use_plv = use_plv  # None = keep each TF's stored flag; True/False = override
        self.reg_lambda = reg_lambda  # L2 gain regularisation strength (gains mode)
        self.sim_kwargs = dict(order=order, sim_len=sim_len, dt=dt, T=T, w=w, seed=seed)
        self.n_cpu = n_cpu
        stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        self.output_dir = output_dir or os.path.join("output_MFM_tuning", f"{mode}_{stamp}")
        os.makedirs(self.output_dir, exist_ok=True)

        probe = MeanFieldSimulation.from_analytical_tfs(
            self.cell_names, self.network_sizes, self.ci_vec, tf_dir=self.tf_dir
        )
        if mode == "alpha":
            # one gain alpha per population; bounds are multiplicative around the fitted
            # alpha stored in each TF (keeps the search sensible per cell type)
            self.var_keys = list(MFM_POPS)
            a0 = np.array([probe.tfs[p].alpha for p in MFM_POPS])
            lo, hi = alpha_bounds
            self.xl = lo * a0
            self.xu = hi * a0
        else:
            # one gain per inter-population connection (TF channel)
            self.var_keys = probe.connection_gain_keys()
            lo, hi = gain_bounds
            self.xl = np.full(len(self.var_keys), lo, dtype=float)
            self.xu = np.full(len(self.var_keys), hi, dtype=float)
            # per-connection bound overrides, e.g. keep GrC_to_GoC subcritical
            # ({"GrC_to_GoC": (0.2, 1.35)}) as derived from the bifurcation analysis
            for key, (klo, khi) in (gain_bounds_override or {}).items():
                j = self.var_keys.index(key)
                self.xl[j], self.xu[j] = klo, khi
        self.result = None

    @staticmethod
    def _load_targets(targets):
        if isinstance(targets, str):
            with open(targets) as f:
                return json.load(f)
        return targets

    def _problem(self):
        return GainTuningProblem(
            self.tf_dir,
            self.cell_names,
            self.network_sizes,
            self.ci_vec,
            self.sim_kwargs,
            self.targets,
            self.eval_drives,
            self.var_keys,
            self.xl,
            self.xu,
            self.slope_pops,
            mode=self.mode,
            objective=self.objective,
            use_plv=self.use_plv,
            n_cpu=self.n_cpu,
            reg_lambda=self.reg_lambda,
        )

    def run(self, pop_size=24, n_gen=100, period=5, ftol=0.05, n_skip=5, seed=1, plot_every=5):
        """Run the optimisation, select the knee solution, save the gains + plots."""
        problem = self._problem()
        n_obj = len(self.obj_labels)
        # NSGA-II is adequate for <=3 objectives; use NSGA-III (reference-direction
        # based) for the many-objective modes (4 slopes, or 8 slopes+intercepts)
        if n_obj > 3:
            ref_dirs = get_reference_directions("energy", n_obj, pop_size, seed=seed)
            algorithm = NSGA3(ref_dirs=ref_dirs, pop_size=pop_size)
            algo_name = "NSGA-III"
        else:
            algorithm = NSGA2(pop_size=pop_size)
            algo_name = "NSGA-II"
        callback = TrackOptimizationCallback(
            self.output_dir, plot_every=plot_every, obj_labels=self.obj_labels
        )
        label = "per-pop alphas" if self.mode == "alpha" else "connection gains"
        print(
            f"Tuning {len(self.var_keys)} {label} | objective={self.objective} "
            f"({n_obj} obj, {algo_name}): {self.var_keys}"
        )
        res = optimization(
            problem,
            algorithm,
            ftol=ftol,
            period=period,
            n_gen=n_gen,
            n_skip=n_skip,
            seed=seed,
            callback=callback,
        )
        self.result = res

        F = res.F if res.F.ndim == 2 else res.F.reshape(1, -1)
        X = res.X if res.X.ndim == 2 else res.X.reshape(1, -1)
        sel = select_solution(F)  # all 8 cols (4 RMSE + 4 low-input level) for rmse_intercepts
        params = {k: float(v) for k, v in zip(self.var_keys, X[sel])}

        np.savez(
            os.path.join(self.output_dir, "pareto_front.npz"),
            X=X,
            F=F,
            var_keys=np.array(self.var_keys),
            obj_labels=np.array(self.obj_labels),
        )
        out_path = self.save_params(params, F[sel])
        self.plot_pareto(F, sel)
        return out_path, params

    def save_params(self, params, objectives, path=None):
        """Save the selected solution. Gain mode writes ``{"gains": ...}``, alpha mode
        ``{"alphas": ...}``; both are understood by ``MeanFieldSimulation.load_tuning``."""
        fname = "tuned_alphas.json" if self.mode == "alpha" else "tuned_gains.json"
        path = path or os.path.join(self.output_dir, fname)
        payload = {
            ("alphas" if self.mode == "alpha" else "gains"): params,
            "mode": self.mode,
            "objective": self.objective,
            "selection": "knee" if len(self.obj_labels) == 2 else "best-compromise",
            "objectives": {lbl: float(v) for lbl, v in zip(self.obj_labels, objectives)},
            "eval_drives": self.eval_drives.tolist(),
            "cell_names": self.cell_names,
            "network_sizes": self.network_sizes,
            "sim_kwargs": self.sim_kwargs,
        }
        with open(path, "w") as f:
            json.dump(payload, f, indent=2)
        print(f"Tuned {self.mode} saved → {path}")
        return path

    def plot_pareto(self, F, sel, output_path=None):
        labels = self.obj_labels
        fig, ax = plt.subplots(figsize=(6, 5))
        if F.shape[1] == 2:
            ax.scatter(F[:, 0], F[:, 1], c="steelblue", s=60, edgecolors="k", label="Pareto front")
            ax.scatter(
                F[sel, 0],
                F[sel, 1],
                c="gold",
                s=200,
                marker="*",
                edgecolors="k",
                zorder=5,
                label="selected",
            )
            ax.set(xlabel=labels[0], ylabel=labels[1])
            ax.legend()
        else:
            # parallel-coordinates view of the n-objective front (per-pop slope errors)
            xs = np.arange(F.shape[1])
            for row in F:
                ax.plot(xs, row, color="steelblue", alpha=0.3, lw=0.8)
            ax.plot(
                xs,
                F[sel],
                color="gold",
                lw=2.5,
                marker="*",
                ms=14,
                zorder=5,
                label="selected (best compromise)",
            )
            ax.set_xticks(xs)
            ax.set_xticklabels(labels)
            ax.set_ylabel("slope error (per population)")
            ax.legend()
        ax.set_title("Final Pareto front & selection")
        ax.grid(alpha=0.3)
        fig.tight_layout()
        out = output_path or os.path.join(self.output_dir, "pareto_front_final.png")
        fig.savefig(out, dpi=150)
        plt.close(fig)
        return out
