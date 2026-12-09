import json
import os

import matplotlib.pyplot as plt
import numpy as np

from cerebellar_models.MFM.analytical_tf import AnalyticalTransferFunction
from cerebellar_models.MFM.master_equation import (
    integrate_first_order,
    integrate_second_order,
)

# public, contiguous population index into the reduced output self.X[:, 0..4]
STATE_INDEX = {"GrC": 0, "GoC": 1, "mossy": 2, "MLI": 3, "PC": 4}

# columns of the raw 20-dim CRBL state (see master_equation.py) that hold those
# rates, in STATE_INDEX order; _RAW_MOSSY is the mossy slot in the full state
_RAW_COLS = [0, 1, 8, 9, 10]
_RAW_MOSSY = 8
# diagonal covariance columns (population variance) in STATE_INDEX order:
# Cgrcgrc=2, Cgocgoc=6, Cmm=7, Cmlimli=11, Cpcpc=15
_VAR_COLS = [2, 6, 7, 11, 15]

# integrators keyed by master-equation order
_INTEGRATORS = {1: integrate_first_order, 2: integrate_second_order}

# order expected by the integrators integrate_first/second_order(TFgrc, TFgoc, TFmli, TFpc, ...)
TF_ORDER = ["GrC", "GoC", "MLI", "PC"]

# plotting order (top -> bottom) and colours
_PLOT_ORDER = ["PC", "MLI", "GoC", "GrC", "mossy"]
_PLOT_COLOR = {
    "GrC": "red",
    "GoC": "blue",
    "MLI": "orange",
    "PC": "green",
    "mossy": "fuchsia",
}

# mean-field populations driven in the response curve (mossy is the input axis)
MFM_POPS = ["GrC", "GoC", "MLI", "PC"]


def band_label(order):
    """Legend text describing what the ±std band around the MFM trace represents, per
    master-equation order: the genuine integrated covariance at 2nd order, or the
    finite-size Poisson (shot-noise) spread of N neurons at 1st order (see :meth:`std`)."""
    return "±1 SD (2nd-order covariance)" if order == 2 else "±1 SD (finite-size, N)"


# SNN cell type -> mean-field population; basket + stellate are pooled into MLI
SNN_TO_MFM = {
    "granule_cell": "GrC",
    "golgi_cell": "GoC",
    "purkinje_cell": "PC",
    "basket_cell": "MLI",
    "stellate_cell": "MLI",
}

# scaffold population sizes (mouse_cerebellum.hdf5): mossy drive = glomeruli,
# MLI = basket (150) + stellate (300)
DEFAULT_NETWORK_SIZES = {"Ngrc": 30420, "Ngoc": 69, "Nmossy": 2340, "Nmli": 450, "Npc": 68}

# 20-dim master-equation initial condition (small non-zero rates), as in the
# reference pipeline so the second-order integrator starts inside the TF domain
DEFAULT_CI_VEC = [
    0.5,
    5,
    0.5,
    0.5,
    0.5,
    0.5,
    0.5,
    0.5,
    4,
    15,
    38,
    0.5,
    0.5,
    0.5,
    0.5,
    0.5,
    0.5,
    0.5,
    0.5,
    0.5,
]


def default_cell_names(microzone="Z-"):
    """Saved analytical-TF names per population (PC microzone chosen at construction)."""
    return {
        "GrC": "granule_cell",
        "GoC": "golgi_cell",
        "MLI": "MLI",
        "PC": f"purkinje_cell_{microzone}",
    }


def per_cell_rates(spiketrain, n_cells, duration_s):
    """Per-cell firing rate (Hz) of a merged population SpikeTrain, padding silent
    cells with zeros so the mean/variance are taken over the whole population."""
    senders = np.asarray(spiketrain.array_annotations["senders"])
    counts = np.unique(senders, return_counts=True)[1] if senders.size else np.array([])
    rates = np.zeros(int(n_cells))
    rates[: len(counts)] = counts
    return rates / duration_s


class MeanFieldSimulation:
    """
    Run the cerebellar mean-field model from loaded analytical TFs.

    :param find_fixed_point: integrator with the signature
        ``f(TFgrc, TFgoc, TFmli, TFpc, ci_vec, t, w, f_mossy,
           Ngrc, Ngoc, Nmossy, Nmli, Npc, T, verbose=False) -> X[len(t), n_state]``;
        defaults to the order-selected integrator in
        :mod:`cerebellar_models.MFM.master_equation` (``integrate_second_order``
        for ``order=2``, ``integrate_first_order`` for ``order=1``)
    :param tfs: dict label -> callable TF, with labels ``GrC, GoC, MLI, PC`` (see
        :data:`TF_ORDER`). ``GoC`` must be a three-input TF ``tf(fm, fgrc, fgoc, w)``,
        the others two-input ``tf(fe, fi, w)`` (e.g. ``AnalyticalTransferFunction``)
    :param network_sizes: dict with ``Ngrc, Ngoc, Nmossy, Nmli, Npc``
    :param ci_vec: initial condition of the mean-field state vector
    :param sim_len, dt: simulation length and time step in seconds
    :param T, w: master-equation time constant and adaptation coupling
    :param order: master-equation order, ``2`` (default) integrates the full
        second-order system (means + covariances), ``1`` only the population means
    :param backnoise_rate: background mossy noise rate in Hz (used when no
        explicit mossy input is given)
    :param seed: RNG seed for the background noise
    """

    def __init__(
        self,
        tfs,
        network_sizes,
        ci_vec,
        find_fixed_point=None,
        sim_len=0.5,
        dt=1e-4,
        T=3.5e-3,
        w=0.0,
        order=2,
        integ_method="euler",
        backnoise_rate=4.0,
        seed=None,
    ):
        missing = [k for k in TF_ORDER if k not in tfs]
        if missing:
            raise ValueError(f"tfs is missing the transfer functions for {missing}")
        if order not in _INTEGRATORS:
            raise ValueError(f"order must be one of {sorted(_INTEGRATORS)}, got {order}")
        self.order = order
        self.integ_method = integ_method  # 2nd-order time stepper: "euler" (TVB) or "rk4"
        self.find_fixed_point = find_fixed_point or _INTEGRATORS[order]
        self.tfs = tfs
        self.network_sizes = network_sizes
        self.ci_vec = list(ci_vec)
        self.sim_len = sim_len
        self.dt = dt
        self.T = T
        self.w = w
        self.backnoise_rate = backnoise_rate
        self.rng = np.random.default_rng(seed)
        self.gains = {}  # applied per-connection gains (see set_gains)
        self.alphas = {}  # applied per-population alpha overrides (see set_alphas)
        self.t = None
        self.X = None  # reduced [len(t), 5] population rates (contiguous STATE_INDEX)
        self.X_full = None  # full [len(t), 20] CRBL state (rates + covariances)

    @classmethod
    def from_analytical_tfs(
        cls,
        cell_names,
        network_sizes,
        ci_vec,
        tf_dir="output_analytical_TFs",
        alphas=None,
        **kwargs,
    ):
        """
        Build the simulation loading each analytical TF from
        ``<tf_dir>/analyticalTF_{cell_name}.json``.

        :param cell_names: dict label -> saved cell name, e.g.
            ``{"GrC": "granule_cell", "GoC": "golgi_cell", "MLI": "mli_cell",
               "PC": "purkinje_cell_Z-"}``
        :param alphas: optional dict label -> alpha override (defaults to the
            fitted alpha stored in each TF json)
        """
        alphas = alphas or {}
        tfs = {}
        for label in TF_ORDER:
            tf = AnalyticalTransferFunction.load(cell_names[label], output_dir=tf_dir)
            if label in alphas:
                tf.alpha = float(alphas[label])
            tfs[label] = tf
        gains = kwargs.pop("gains", None)
        sim = cls(tfs, network_sizes, ci_vec, **kwargs)
        if gains is not None:
            sim.set_gains(gains)
        return sim

    # -- connection gains --------------------------------------------------- #

    def set_gains(self, gains):
        """Apply per-connection synaptic gains to the loaded TFs.

        ``gains`` is a dict keyed ``"{presyn}_to_{post}"`` (e.g. ``"mf_to_GrC"``,
        ``"GoC_to_GrC"``, ``"GrC_to_PC"``, ...), where ``presyn`` matches a TF channel
        tag and ``post`` is the mean-field population label. Each gain scales that
        channel's conductance; unspecified connections keep gain 1.0. The applied
        values are stored on :attr:`gains` for provenance.
        """
        self.gains = dict(gains)
        for label, tf in self.tfs.items():
            tf.set_gains({tag: gains.get(f"{tag}_to_{label}", 1.0) for tag in tf.tags})
        return self

    def set_alphas(self, alphas):
        """Override the per-population TF gain ``alpha`` from ``{label: alpha}``
        (the knob tuned in ``tuning_MFM.py`` alpha mode). Stored on :attr:`alphas`."""
        self.alphas = dict(alphas)
        for label, a in alphas.items():
            self.tfs[label].alpha = float(a)
        return self

    def load_gains(self, gains_path):
        """Backward-compatible loader: apply the connection gains in ``gains_path``."""
        return self.load_tuning(gains_path)

    def load_tuning(self, path):
        """Load a tuning-output json (from ``tuning_MFM.py``) and apply it. Handles both
        the connection-gain format ``{"gains": {...}}`` and the alpha format
        ``{"alphas": {...}}`` (applying whichever are present); a flat mapping is treated
        as connection gains."""
        with open(path) as f:
            data = json.load(f)
        if isinstance(data, dict) and ("gains" in data or "alphas" in data):
            if data.get("alphas"):
                self.set_alphas(data["alphas"])
            if data.get("gains"):
                self.set_gains(data["gains"])
        else:
            self.set_gains(data)
        return self

    def connection_gain_keys(self):
        """Canonical ``"{presyn}_to_{post}"`` gain keys for every TF channel (stable order)."""
        keys = []
        for label in TF_ORDER:
            for tag in self.tfs[label].tags:
                keys.append(f"{tag}_to_{label}")
        return keys

    @staticmethod
    def rect_input(time, t_start, t_end, minval, freq, noise_freq, rng=None):
        """Rectangular (step) mossy input with background noise, as in the reference."""
        rng = rng or np.random.default_rng()
        y = np.ones(len(time)) * freq + rng.random(len(time)) * noise_freq
        y[:t_start] = rng.random(t_start) * noise_freq
        y[t_end:] = rng.random(len(time) - t_end) * noise_freq
        return y + minval

    @staticmethod
    def poisson_input(time, rate, dt, n_sources=1, rng=None):
        """Poissonian mossy drive at mean ``rate`` Hz.

        Models ``n_sources`` independent Poisson fibers: the instantaneous
        population rate in each ``dt`` bin is ``Poisson(n_sources * rate * dt) /
        (n_sources * dt)``, so it fluctuates around ``rate`` with the Poisson
        variance of the aggregated drive (larger ``n_sources`` -> tighter around the
        mean). Returns an array the length of ``time``.
        """
        rng = rng or np.random.default_rng()
        counts = rng.poisson(n_sources * rate * dt, size=len(time))
        return counts / (n_sources * dt)

    def _time(self):
        return np.arange(0, self.sim_len, self.dt)

    def simulate(self, mossy_input=None):
        """
        Integrate the mean-field model.

        :param mossy_input: array (len == n time steps) of the mossy-fiber drive in
            Hz; if ``None`` a background Poisson-like noise at ``backnoise_rate`` is used
        :return: ``(t, X)`` with ``X`` of shape ``[len(t), n_state]``
        """
        t = self._time()
        f_mossy = (
            self.rng.random(len(t)) * self.backnoise_rate
            if mossy_input is None
            else np.asarray(mossy_input, dtype=float)
        )
        ci = list(self.ci_vec)  # full 20-dim CRBL initial condition
        ci[_RAW_MOSSY] = float(f_mossy[0])
        N = self.network_sizes
        # the 2nd-order integrator accepts a time-stepper choice; the 1st-order one does not
        extra = {"method": self.integ_method} if self.order == 2 else {}
        X_full = self.find_fixed_point(
            self.tfs["GrC"],
            self.tfs["GoC"],
            self.tfs["MLI"],
            self.tfs["PC"],
            ci,
            t,
            self.w,
            f_mossy,
            N["Ngrc"],
            N["Ngoc"],
            N["Nmossy"],
            N["Nmli"],
            N["Npc"],
            self.T,
            verbose=False,
            **extra,
        )
        self.t = t
        self.X_full = np.asarray(X_full)
        # reduce to the population rates, contiguous in STATE_INDEX order
        self.X = self.X_full[:, _RAW_COLS]
        return self.t, self.X

    def mean_rates(self, transient=0.0):
        """Time-averaged rate of each population (dict label -> Hz), discarding the first
        ``transient`` seconds (the settle-in from the initial condition)."""
        if self.X is None:
            raise RuntimeError("run simulate() first")
        mask = self.t >= transient if transient > 0 else slice(None)
        if transient > 0 and not np.any(self.t >= transient):  # transient >= sim_len
            mask = slice(None)
        return {lbl: float(np.mean(self.X[mask, idx])) for lbl, idx in STATE_INDEX.items()}

    def steady_rates(self, drive, jitter=0.0, transient=0.05):
        """Mean-field response to a single mossy ``drive`` (Hz): integrate and return the
        settled rate of each population (dict label -> Hz), averaged over
        ``[transient, sim_len]`` so the leading ``transient`` s (default 50 ms, the
        settle-in from the initial condition) is discarded — analogous to the 500 ms
        transient dropped when building the SNN targets.

        The mossy state is clamped to a drive with **mean = ``drive``**, so the MFM input
        is directly comparable to the SNN mossy/glomerulus firing (which tracks the
        nominal stimulation rate). ``jitter`` optionally adds zero-mean uniform noise of
        amplitude ``jitter*drive`` per step (default 0 = flat drive); the covariance
        dynamics already carry the input fluctuations in the second-order model."""
        t = self._time()
        fmossy = np.ones(len(t)) * drive
        if jitter:
            fmossy = np.clip(fmossy + self.rng.uniform(-jitter, jitter, len(t)) * drive, 0.0, None)
        self.simulate(mossy_input=fmossy)
        return self.mean_rates(transient=transient)

    def response_curve(self, drives, jitter=0.0, transient=0.05):
        """Steady rate of every population across mossy ``drives`` (mean drive = each
        value, comparable to the SNN mf stimulation).

        :return: dict label -> np.ndarray aligned with ``drives`` (plus the ``"mf"`` key
            holding the drive axis)."""
        rows = [self.steady_rates(float(d), jitter=jitter, transient=transient) for d in drives]
        out = {lbl: np.array([r[lbl] for r in rows]) for lbl in STATE_INDEX}
        out["mf"] = np.asarray(drives, dtype=float)
        return out

    def variances(self):
        """Per-population rate variance time series (dict label -> array, Hz^2).

        Second order: the diagonal covariances tracked by the master equation.
        First order: there are no covariance states, so the finite-size (shot-noise)
        variance ``nu * (1/T - nu) / N`` from the master-equation source term is
        returned instead, giving a consistent fluctuation estimate for the plot.
        """
        if self.X is None:
            raise RuntimeError("run simulate() first")
        if self.order == 2:
            return {lbl: self.X_full[:, col] for lbl, col in zip(STATE_INDEX, _VAR_COLS)}
        N = self.network_sizes
        N_by_label = {
            "GrC": N["Ngrc"],
            "GoC": N["Ngoc"],
            "mossy": N["Nmossy"],
            "MLI": N["Nmli"],
            "PC": N["Npc"],
        }
        out = {}
        for lbl, idx in STATE_INDEX.items():
            nu = self.X[:, idx]
            out[lbl] = np.clip(nu * (1.0 / self.T - nu) / N_by_label[lbl], 0.0, None)
        return out

    def std(self):
        """Per-population rate standard deviation time series (dict label -> array, Hz)."""
        return {lbl: np.sqrt(np.clip(v, 0.0, None)) for lbl, v in self.variances().items()}

    def plot(self, output_path=None, title="Mean-field activity", labels=None, show_variance=True):
        """Stacked traces of the population activities (PC, MLI, GoC, GrC, mossy).

        When ``show_variance`` is set each trace is drawn with a ``mean ± std`` band
        (std from :meth:`std`)."""
        if self.X is None:
            raise RuntimeError("run simulate() first")
        labels = labels if labels is not None else _PLOT_ORDER
        sd = self.std() if show_variance else None
        fig, axes = plt.subplots(len(labels), 1, sharex=True, figsize=(5, 1.4 * len(labels)))
        if len(labels) == 1:
            axes = [axes]
        for ax, lbl in zip(axes, labels):
            color = _PLOT_COLOR.get(lbl)
            rate = self.X[:, STATE_INDEX[lbl]]
            if sd is not None:
                ax.fill_between(
                    self.t, rate - sd[lbl], rate + sd[lbl], color=color, alpha=0.25, lw=0
                )
            ax.plot(self.t, rate, color=color, lw=1.0)
            ax.set_ylabel(f"{lbl}\n[Hz]")
            ax.spines[["top", "right"]].set_visible(False)
        axes[-1].set_xlabel("time [s]")
        axes[0].set_title(title)
        fig.tight_layout()
        if output_path is not None:
            fig.savefig(output_path, dpi=150)
        return fig, axes


# --------------------------------------------------------------------------- #
# validation against an SNN stimulation protocol                              #
# --------------------------------------------------------------------------- #
class SimulateforValidation:
    """Validate the tuned MFM against an SNN stimulation protocol. Runs (or reads back)
    the SNN protocol and the tuned MFM under a matching mossy drive/envelope, and exposes
    both a steady comparison (``run_snn``/``run_mfm`` + ``plot``: SNN-vs-MFM mean firing)
    and a dynamic one (``snn_psth`` + ``run_mfm_timeseries`` + ``similarity``: the MFM
    rate time series vs the SNN PSTH per population, with quantitative metrics)."""

    def __init__(
        self,
        gains_path,
        config_path,
        scaffold_path,
        rate,
        protocol="poisson_step",
        tf_dir="MFM_pipeline/3_analytical_TFs/output_analytical_TFs",
        microzone="Z-",
        cell_names=None,
        network_sizes=None,
        ci_vec=None,
        tf_json=None,
        stim_duration=1000.0,
        transient=500.0,
        order=2,
        sim_len=0.5,
        dt=1e-4,
        T=3.5e-3,
        w=0.0,
        seed=None,
        output_dir="output_MFM_validation",
        **protocol_params,
    ):
        self.gains_path = gains_path
        self.rate = float(rate)
        self.protocol = protocol
        self.tf_dir = tf_dir
        self.cell_names = cell_names or default_cell_names(microzone)
        self.network_sizes = network_sizes or DEFAULT_NETWORK_SIZES
        self.ci_vec = list(ci_vec) if ci_vec is not None else list(DEFAULT_CI_VEC)
        self.sim_kwargs = dict(order=order, sim_len=sim_len, dt=dt, T=T, w=w, seed=seed)
        self.output_dir = output_dir
        os.makedirs(output_dir, exist_ok=True)

        from cerebellar_models.MFM.snn_for_mfm import SNNSimulate_forValidation

        self.snn = SNNSimulate_forValidation(
            protocol=protocol,
            config_path=config_path,
            scaffold_path=scaffold_path,
            rate=rate,
            tf_json=tf_json,
            output_path=os.path.join(output_dir, "snn"),
            stim_duration=stim_duration,
            transient=transient,
            **protocol_params,
        )
        self.snn_rates = None
        self.mfm_rates = None

    def run_snn(self, simulate=True):
        """Run (optionally) and read back the SNN protocol; measure the per-population
        mean firing (±std, MLI pooled) over the post-transient window."""
        from cerebellar_models.analysis.spiking_results import SpikingResults

        if simulate:
            self.snn.simulate()
        self.snn.compute_firing_rates(save_spiketrains=True)  # populates spike_data
        self.snn._ensure_scaffold()
        _, start, stop = self.snn.windows[0]
        sr = SpikingResults(
            scaffold=self.snn.scaffold,
            simulation_name=self.snn.sim_name,
            time_from=start,
            time_to=stop,
            folder_nio=self.snn._freq_folder(0),
            ignored_ct=[],
        )
        dur_s = (stop - start) / 1e3
        pooled = {pop: [] for pop in MFM_POPS}
        for st, pop, n in zip(sr.filt_spikes, sr.populations, sr.nb_neurons):
            mfm = SNN_TO_MFM.get(pop)
            if mfm is None or n <= 0:
                continue
            pooled[mfm].append(per_cell_rates(st, n, dur_s))
        self.snn_rates = {}
        for pop in MFM_POPS:
            cells = np.concatenate(pooled[pop]) if pooled[pop] else np.array([np.nan])
            self.snn_rates[pop] = (float(np.mean(cells)), float(np.std(cells)))
        return self.snn_rates

    def run_mfm(self):
        """Run the tuned MFM at the protocol's mossy ``rate`` and return the steady rates."""
        sim = MeanFieldSimulation.from_analytical_tfs(
            self.cell_names,
            self.network_sizes,
            self.ci_vec,
            tf_dir=self.tf_dir,
            **self.sim_kwargs,
        )
        sim.load_gains(self.gains_path)
        self.mfm_rates = {
            pop: v for pop, v in sim.steady_rates(self.rate).items() if pop in MFM_POPS
        }
        return self.mfm_rates

    def mossy_envelope(self, t_ms):
        """Mossy drive time course (Hz) matching the protocol, to feed the MFM with the
        same stimulus: constant ``rate`` (poisson_step) or ``rate + amplitude *
        sin(2*pi*frequency*t)`` (sinusoidal_poisson). The protocol drives from t=0, so the
        envelope is active over the whole run (the leading transient is discarded later)."""
        t_ms = np.asarray(t_ms, dtype=float)
        if self.protocol == "sinusoidal_poisson":
            f = self.snn.protocol_params["frequency"]
            a = self.snn.protocol_params["amplitude"]
            env = self.rate + a * np.sin(2 * np.pi * f * t_ms / 1e3)
        else:
            env = np.full_like(t_ms, self.rate)
        return np.clip(env, 0.0, None)

    def snn_psth(self, bin_ms=20.0):
        """Per-population PSTH over the post-transient window (MLI = basket+stellate pooled):
        the population mean firing rate [Hz] in ``bin_ms`` bins. Returns ``{pop: (t_ms,
        rate_hz)}`` with ``t_ms`` the bin centres."""
        from cerebellar_models.analysis.spiking_results import SpikingResults

        self.snn._ensure_scaffold()
        _, start, stop = self.snn.windows[0]
        sr = SpikingResults(
            scaffold=self.snn.scaffold,
            simulation_name=self.snn.sim_name,
            time_from=start,
            time_to=stop,
            folder_nio=self.snn._freq_folder(0),
            ignored_ct=[],
        )
        edges = np.arange(start, stop + bin_ms, bin_ms)
        centres = 0.5 * (edges[:-1] + edges[1:])
        bin_s = bin_ms / 1e3
        times = {pop: [] for pop in MFM_POPS}
        ncells = {pop: 0 for pop in MFM_POPS}
        for st, pop, n in zip(sr.filt_spikes, sr.populations, sr.nb_neurons):
            mfm = SNN_TO_MFM.get(pop)
            if mfm is None or n <= 0:
                continue
            times[mfm].append(np.asarray(st.times.magnitude))
            ncells[mfm] += int(n)
        out = {}
        for pop in MFM_POPS:
            ts = np.concatenate(times[pop]) if times[pop] else np.array([])
            counts, _ = np.histogram(ts, bins=edges)
            out[pop] = (centres, counts / (max(ncells[pop], 1) * bin_s))
        return out

    def run_mfm_timeseries(self):
        """Drive the tuned MFM with the protocol's mossy envelope over the whole run and
        return ``(t_ms, rates, std)``; ``rates``/``std`` are dicts label -> array (Hz)."""
        sim = MeanFieldSimulation.from_analytical_tfs(
            self.cell_names,
            self.network_sizes,
            self.ci_vec,
            tf_dir=self.tf_dir,
            **self.sim_kwargs,
        )
        sim.load_gains(self.gains_path)
        t_ms = sim._time() * 1e3
        sim.simulate(mossy_input=self.mossy_envelope(t_ms))
        sd = sim.std()
        rates = {lbl: sim.X[:, idx] for lbl, idx in STATE_INDEX.items()}
        self.mfm_ts = (t_ms, rates, sd)
        return self.mfm_ts

    @staticmethod
    def similarity(mfm_t_ms, mfm_rate, psth_t_ms, psth_rate):
        """Similarity of an MFM rate time series to an SNN PSTH, after sampling the MFM on
        the PSTH bin centres: ``{rmse, pearson, mfm_mean, snn_mean}`` (Hz / unitless)."""
        m = np.interp(np.asarray(psth_t_ms), np.asarray(mfm_t_ms), np.asarray(mfm_rate))
        psth_rate = np.asarray(psth_rate, dtype=float)
        rmse = float(np.sqrt(np.mean((m - psth_rate) ** 2)))
        pearson = (
            float(np.corrcoef(m, psth_rate)[0, 1])
            if m.std() > 1e-9 and psth_rate.std() > 1e-9
            else float("nan")
        )
        return {
            "rmse": rmse,
            "pearson": pearson,
            "mfm_mean": float(m.mean()),
            "snn_mean": float(psth_rate.mean()),
        }

    def plot(self, output_path=None, raster_step=0):
        """SNN raster + SNN-vs-MFM mean firing rate per population."""
        if self.snn_rates is None:
            self.run_snn(simulate=False)
        if self.mfm_rates is None:
            self.run_mfm()

        fig = plt.figure(figsize=(12, 5))
        ax_r = fig.add_subplot(1, 2, 1)
        try:
            self.snn.plot_raster(step=raster_step)  # builds its own figure; mirror into ax_r
        except Exception as e:
            ax_r.text(0.5, 0.5, f"raster unavailable:\n{e}", ha="center", va="center")
        ax_r.set_title(f"SNN raster — {self.protocol} @ {self.rate:g} Hz")

        ax_b = fig.add_subplot(1, 2, 2)
        x = np.arange(len(MFM_POPS))
        snn_m = [self.snn_rates[p][0] for p in MFM_POPS]
        snn_s = [self.snn_rates[p][1] for p in MFM_POPS]
        mfm_m = [self.mfm_rates[p] for p in MFM_POPS]
        ax_b.bar(x - 0.2, snn_m, 0.4, yerr=snn_s, capsize=3, label="SNN", color="k", alpha=0.7)
        ax_b.bar(x + 0.2, mfm_m, 0.4, label="MFM (tuned)", color="crimson", alpha=0.8)
        ax_b.set_xticks(x)
        ax_b.set_xticklabels(MFM_POPS)
        ax_b.set_ylabel("firing rate [Hz]")
        ax_b.set_title("SNN vs MFM mean firing")
        ax_b.legend(frameon=False)
        ax_b.spines[["top", "right"]].set_visible(False)
        fig.tight_layout()
        out = output_path or os.path.join(
            self.output_dir, f"validation_{self.protocol}_{self.rate:g}Hz.png"
        )
        fig.savefig(out, dpi=150)
        plt.close(fig)
        print(f"Validation plot saved → {out}")
        return out
