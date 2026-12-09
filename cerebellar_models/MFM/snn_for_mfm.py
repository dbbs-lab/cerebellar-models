"""
SNN basic simulation to validate MFM simulations and fix the range in TF.json
"""

import fcntl
import json
from glob import glob
from os import makedirs, remove, replace
from os.path import basename, exists, join, normpath

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from bsb import MPI, from_storage, parse_configuration_file
from elephant.kernels import GaussianKernel
from elephant.signal_processing import hilbert
from elephant.statistics import instantaneous_rate
from joblib import Parallel, delayed
from neo.core import SpikeTrain
from quantities import ms
from scipy.signal import butter, filtfilt
from scipy.signal import hilbert as _scipy_hilbert
from tqdm import tqdm

from cerebellar_models.analysis.spike_plots import BasicSimulationReport
from cerebellar_models.analysis.spiking_results import SpikingResults
from cerebellar_models.MFM.utils import build_models_cwd

PROTOCOLS = {
    "poisson_step": {
        "device": "poisson_generator",
        "params": {},
    },
    "sinusoidal_poisson": {
        "device": "sinusoidal_poisson_generator",
        "params": {"amplitude": None, "frequency": 10.0, "phase": 0.0},
    },
}

# presynaptic token (connection name prefix before "_to_") -> recorded population column
PRESYN_TO_POP = {
    "glomerulus": "mossy_fibers",
    "golgi": "golgi_cell",
    "ascending_axon": "granule_cell",
    "parallel_fiber": "granule_cell",
    "basket": "basket_cell",
    "stellate": "stellate_cell",
}

# Presynaptic populations that are NOT autorhythmic (input-driven, no tonic baseline):
# the DC-pinning artifact that ``detrend`` corrects does not arise for them, so demeaning
# only removes real slow coherence and spuriously lowers their PLV. Skip detrend for these.
DRIVEN_NO_DETREND = {"granule_cell"}


def _bandpass_filter(sig, band, fs):
    """Zero-phase Butterworth band-pass of a 1-D signal (``fs`` in Hz). Used instead of a
    hard DC removal before the Hilbert transform: it keeps the Hilbert phase narrowband
    (well defined) while removing the near-DC component that otherwise pins the phase of a
    tonic rate and inflates the PLV."""
    lo, hi = band
    hi = min(hi, 0.99 * fs / 2.0)  # stay below Nyquist
    b, a = butter(3, [lo, hi], btype="band", fs=fs)
    return filtfilt(b, a, sig)


def _mean_pairwise_plv(phases, include_self=False):
    """Mean pairwise phase-locking value of instantaneous-phase arrays (each length T).

    PLV(i, j) = |<exp(i*(phi_i - phi_j))>_t|; with Z = exp(i*phi) (n, T) the full pairwise
    matrix is |Z @ Z^H| / T. By default this returns the mean over its strict upper triangle
    (i < j). With ``include_self`` it returns the mean over the whole n x n matrix
    (diagonal PLV(i,i)=1 included, both triangles) to match the reference ``np.mean(plm)``.
    One BLAS matmul (chunked over rows to bound RAM) replaces an O(n^2) python loop. nan if n<2."""
    n = len(phases)
    if n < 2:
        return np.nan
    Z = np.exp(1j * np.asarray(phases, dtype=np.float64))  # (n, T)
    Tn = Z.shape[1]
    Zc = Z.conj().T  # (T, n)
    total = 0.0
    count = 0
    block = 512
    for a in range(0, n, block):
        b = min(a + block, n)
        C = np.abs(Z[a:b] @ Zc) / Tn  # (b-a, n)
        for r in range(a, b):
            total += float(C[r - a, r + 1 :].sum())
            count += n - r - 1
    if include_self:  # full matrix mean: n diagonal ones + both off-diagonal triangles
        return float((n + 2.0 * total) / (n * n))
    return float(total / count) if count else np.nan


def _mean_pairwise_correlation(counts):
    """Mean pairwise zero-lag Pearson correlation of binned spike counts (n, nbins).

    An assumption-free alternative to the PLV: it measures co-firing at the bin timescale, with
    no rate kernel / Hilbert / narrowband assumption. Silent or constant neurons (zero variance
    over the window) carry no correlation and are dropped. Vectorised: with rows demeaned and
    L2-normalised the correlation matrix is Z @ Z.T, and this returns the mean of its strict
    upper triangle. Returns nan if fewer than 2 neurons have non-zero variance."""
    X = np.asarray(counts, dtype=np.float64)
    if X.ndim != 2 or X.shape[0] < 2:
        return np.nan
    X = X - X.mean(axis=1, keepdims=True)
    norm = np.sqrt((X * X).sum(axis=1))
    keep = norm > 0
    X, norm = X[keep], norm[keep]
    n = X.shape[0]
    if n < 2:
        return np.nan
    Z = X / norm[:, None]  # unit rows -> Z_i . Z_j = Pearson correlation of counts
    total = 0.0
    count = 0
    block = 512
    for a in range(0, n, block):
        b = min(a + block, n)
        C = Z[a:b] @ Z.T
        for r in range(a, b):
            total += float(C[r - a, r + 1 :].sum())
            count += n - r - 1
    return float(total / count) if count else np.nan


def _plv_window_job(
    window_times,
    start,
    stop,
    dt,
    kernel_sigma,
    min_spikes,
    detrend=True,
    band=None,
    include_self=False,
):
    """Phase locking value of a presynaptic ensemble on a single stimulation window.

    ``window_times`` is a list of per-neuron spike-time arrays (ms) already sliced to
    ``[start, stop]``. Runs in a worker process (module level so it is picklable).

    Phase preprocessing (mutually exclusive):
      - ``band=(lo, hi)`` Hz band-passes the rate before the Hilbert transform (recommended:
        narrowband phase, removes the DC artifact without the over-removal of a hard demean);
      - else ``detrend`` subtracts the per-neuron mean rate (hard DC removal). The analytic
        phase of a near-constant (tonic) rate stays pinned, which would spuriously lock the
        PLV; demeaning lets the phase span the circle but can suppress real slow coherence.
      - with neither, the raw rate is used (the reference ``analysis_plv.py`` behaviour).

    ``include_self`` averages the full pairwise matrix (diagonal included) to match the
    reference ``np.mean(plm)``. Silent neurons (< ``max(min_spikes, 1)`` spikes) are excluded."""
    thr = max(int(min_spikes), 1)
    phases = []
    for times in window_times:
        if times.size < thr:
            continue
        st = SpikeTrain(times * ms, t_start=start * ms, t_stop=stop * ms)
        rate = instantaneous_rate(
            st,
            sampling_period=dt * ms,
            kernel=GaussianKernel(sigma=kernel_sigma * ms),
            border_correction=True,
        )
        if band is not None:
            sig = _bandpass_filter(np.asarray(rate).ravel().astype(float), band, 1e3 / dt)
            phases.append(np.angle(_scipy_hilbert(sig)).ravel())
        else:
            if detrend:
                rate = rate - rate.mean()
            phases.append(np.angle(hilbert(rate)).ravel())
    return _mean_pairwise_plv(phases, include_self=include_self)


def _corr_window_job(window_times, start, stop, bin_ms, min_spikes):
    """Mean pairwise spike-count correlation of a presynaptic ensemble on one window.

    Spikes are binned at ``bin_ms`` (choose it near the postsynaptic integration timescale, so
    the measure captures the synchrony that actually matters for synaptic summation -- unlike a
    fixed 20 ms rate kernel). Silent neurons (< max(min_spikes, 1) spikes) are excluded."""
    thr = max(int(min_spikes), 1)
    nbins = max(1, int(round((stop - start) / bin_ms)))
    edges = start + bin_ms * np.arange(nbins + 1)
    counts = [np.histogram(t, bins=edges)[0] for t in window_times if t.size >= thr]
    return _mean_pairwise_correlation(counts)


# worker-side scaffold cache: loky reuses each worker process across tasks, so keying on
# the storage/config paths loads the scaffold at most once per worker (not once per task).
_WORKER_SCAFFOLD = {}


def _worker_scaffold(scaffold_path, config_path):
    key = (scaffold_path, config_path)
    scaffold = _WORKER_SCAFFOLD.get(key)
    if scaffold is None:
        # from_storage() rewrites the active config inside the hdf5 (each loky worker is rank 0
        # of its own comm), so concurrent loads race on the same link (KeyError on delete).
        # Serialise the one-time per-worker load with a cross-process file lock.
        with open(f"{scaffold_path}.loadlock", "w") as _lock:
            fcntl.flock(_lock, fcntl.LOCK_EX)
            with build_models_cwd():  # resolve the config's build-models component from any cwd
                scaffold = from_storage(scaffold_path)
                scaffold.configuration = parse_configuration_file(config_path)
        _WORKER_SCAFFOLD[key] = scaffold
    return scaffold


# worker-side recording cache (size 1): with one task per (frequency, connection) submitted
# frequency-major, consecutive connections of the same frequency reuse the recording loaded
# once, so the per-(freq,conn) progress bar does not cost extra recording I/O.
_WORKER_RECORDING = {}


def _worker_pop_spikes(scaffold_path, config_path, sim_name, folder_nio, stop, ignored_ct):
    if _WORKER_RECORDING.get("folder") != folder_nio:
        scaffold = _worker_scaffold(scaffold_path, config_path)
        sr = SpikingResults(
            scaffold=scaffold,
            simulation_name=sim_name,
            time_from=0,
            time_to=stop,
            folder_nio=folder_nio,
            ignored_ct=ignored_ct if ignored_ct is not None else [],
        )
        pop_spikes = {}
        for pop, st in zip(sr._populations, sr._all_spikes):
            senders = np.asarray(st.array_annotations["senders"])
            pop_spikes[pop] = (st.times.magnitude, senders - senders.min())
        _WORKER_RECORDING.clear()
        _WORKER_RECORDING["folder"] = folder_nio
        _WORKER_RECORDING["pop_spikes"] = pop_spikes
    return _WORKER_RECORDING["pop_spikes"]


def _ensemble_window_times(pop_spikes, pre_type, pre_ids, start, stop):
    """Per-neuron spike-time arrays (ms) of the presynaptic ensemble, sliced to [start, stop]."""
    times, senders = pop_spikes[pre_type]
    order = np.argsort(senders, kind="stable")
    st_sorted = senders[order]
    tm_sorted = times[order]
    out = []
    for nid in pre_ids:
        lo, hi = np.searchsorted(st_sorted, [nid, nid + 1])
        t = tm_sorted[lo:hi]
        out.append(t[(t >= start) & (t <= stop)].copy())
    return out


def _sync_conn_job(
    scaffold_path,
    config_path,
    sim_name,
    folder_nio,
    start,
    stop,
    conn,
    pre_type,
    pre_ensembles,
    metric,
    dt,
    kernel_sigma,
    bin_ms,
    min_spikes,
    detrend,
    ignored_ct,
    band=None,
    include_self=False,
):
    """Synchrony (PLV or spike-count correlation) of ONE connection at ONE frequency, averaged
    over the sampled postsynaptic ensembles. One task per (freq, conn) so the progress bar
    advances per connection-frequency. Recording cached per worker."""
    pop_spikes = _worker_pop_spikes(
        scaffold_path, config_path, sim_name, folder_nio, stop, ignored_ct
    )
    # driven (non-autorhythmic) presynaptic pops have no DC artifact -> don't demean them
    eff_detrend = detrend and pre_type not in DRIVEN_NO_DETREND
    vals = []
    for pre_ids in pre_ensembles:
        wt = _ensemble_window_times(pop_spikes, pre_type, pre_ids, start, stop)
        if metric == "correlation":
            v = _corr_window_job(wt, start, stop, bin_ms, min_spikes)
        else:
            v = _plv_window_job(
                wt,
                start,
                stop,
                dt,
                kernel_sigma,
                min_spikes,
                eff_detrend,
                band=band,
                include_self=include_self,
            )
        if v is not None and not np.isnan(v):
            vals.append(v)
    return float(np.mean(vals)) if vals else np.nan


class SNNSimulate_forMFM:

    def __init__(
        self,
        mf_stims,
        config_path,
        scaffold_path,
        tf_json=None,
        output_path=None,
        stim_duration=5000.0,
        transient=None,
    ):
        self.mf_stims = mf_stims
        self.config_path = config_path
        self.scaffold_path = scaffold_path
        self.stim_duration = stim_duration
        # analysis transient: leading slice of every run discarded before measuring
        # (onset settling). Defaults to 10% of the stimulation duration.
        self.transient = 0.1 * stim_duration if transient is None else transient
        self.output_path = output_path
        self.tf_json = tf_json
        self.scaffold = None
        self.config = None
        self.sim_name = None
        self.simulation = None
        self.rate_df = None
        self.spike_data = None
        self._build_windows()

    def _build_windows(self):
        """One stimulation window per mf rate. Each rate is run as its own short
        simulation: the mossy fibres are driven at that rate from ``t=0`` for the whole
        ``stim_duration``, and analyses measure only the steady-state interval
        ``[transient, stim_duration]`` (the leading ``transient`` is discarded). Every
        window shares the same local bounds and only differs by the per-frequency
        ``.nio`` folder it is read back from."""
        start = self.transient
        stop = self.stim_duration
        self.windows = [(float(rate), start, stop) for rate in self.mf_stims]

    def configure(self):
        # keep the whole bootstrap inside build_models_cwd: assigning .configuration
        # re-boots the config's build-models component, which is cwd-relative.
        with build_models_cwd():  # resolve the config's build-models component from any cwd
            self.scaffold = from_storage(self.scaffold_path)
            self.config = parse_configuration_file(self.config_path)
            self.scaffold.configuration = self.config
        return self.scaffold

    def _basal_sim_name(self):
        return next(
            name for name in self.scaffold.configuration.simulations if "basal_activity" in name
        )

    def _ensure_scaffold(self):
        """Lazily load the scaffold and resolve the basal simulation, so the read-back
        helpers work on an analysis-only run (no simulate())."""
        if self.scaffold is None:
            self.configure()
        if self.sim_name is None:
            self.sim_name = self._basal_sim_name()
            self.simulation = self.scaffold.configuration.simulations[self.sim_name]

    def _select_basal_sim(self):
        sim_name = self._basal_sim_name()
        sim = self.scaffold.configuration.simulations[sim_name]
        self.sim_name = sim_name
        self.simulation = sim

        bg = sim.devices.pop("background_noise")
        self._bg_weight, self._bg_delay = bg.weight, bg.delay
        self._targetting = {"strategy": "cell_model", "cell_models": ["mossy_fibers"]}
        return sim

    def _poisson_device(self, rate, start, stop):
        return {
            "device": "poisson_generator",
            "rate": float(rate),
            "start": start,
            "stop": stop,
            "targetting": self._targetting,
            "weight": self._bg_weight,
            "delay": self._bg_delay,
        }

    def prepare_sim(self, rate):
        """Build a single-frequency simulation: the mossy fibres are driven at ``rate``
        from ``t=0`` for the whole ``stim_duration``. Each mf rate is run (and stored) on
        its own so a long concatenated recording never has to be held in memory at once.
        The leading ``transient`` is only discarded later, at analysis time."""
        sim = self._select_basal_sim()

        stop = self.stim_duration
        sim.devices["mf_stim"] = self._poisson_device(rate, 0.0, stop)
        sim.duration = stop
        return sim

    def load_results(self):
        self._ensure_scaffold()
        return self.scaffold

    def tf_connections(self):
        """Unique connection tags referenced by the TF templates in ``self.tf_json``
        (these are scaffold connectivity-set names)."""
        with open(self.tf_json) as f:
            tf_dict = json.load(f)
        tags = []
        for cell in tf_dict.values():
            for tag in cell.get("connections", {}):
                if tag not in tags:
                    tags.append(tag)
        return tags

    def _nio_stem(self):
        if self.output_path is None:
            raise ValueError("output_path must be set to read/write the simulation results")
        name = basename(normpath(self.output_path))
        return name[:-4] if name.endswith(".nio") else name

    def _freq_folder(self, i):
        """Per-frequency ``.nio`` folder for stimulation step ``i`` (``output_path/<rate>Hz``).
        Each short single-frequency run is stored here so the PLV can read back exactly the
        step it needs, one recording in memory at a time."""
        if self.output_path is None:
            raise ValueError("output_path must be set to read/write the simulation results")
        return join(self.output_path, f"{self.mf_stims[i]:g}Hz")

    def simulate(self, mode="ow"):
        """Run one short simulation per mf rate, writing each to its own ``<rate>Hz``
        folder. The scaffold is re-loaded before every rate so devices never accumulate,
        and the NEST kernel is reset by the adapter between runs."""
        stem = self._nio_stem() if self.output_path is not None else None
        for i, rate in enumerate(self.mf_stims):
            self.configure()
            self.prepare_sim(rate)
            result = self.scaffold.run_simulation(self.sim_name)
            if self.output_path is not None:
                folder = self._freq_folder(i)
                if MPI.get_rank() == 0:
                    makedirs(folder, exist_ok=True)
                    for old in glob(join(folder, "*.nio")):
                        remove(old)  # drop stale results so they aren't merged in
                MPI.barrier()
                result.write(join(folder, f"{stem}_rank{MPI.get_rank()}.nio"), mode)
            MPI.barrier()
            del result
        return None

    def print_results(self, pdf_dir=None, ignored_ct=None):
        # only rank 0 reads back the results and renders the figures
        if MPI.get_rank() != 0:
            MPI.barrier()
            return
        self._ensure_scaffold()
        base = self._nio_stem()

        # one report per single-frequency run, read from its own <rate>Hz folder
        for i, (rate, start, stop) in enumerate(self.windows):
            folder_nio = self._freq_folder(i)
            out_dir = pdf_dir if pdf_dir is not None else folder_nio
            makedirs(out_dir, exist_ok=True)
            report_step = BasicSimulationReport(
                scaffold=self.scaffold,
                simulation_name=self.sim_name,
                folder_nio=folder_nio,
                time_from=start,
                time_to=stop,
                ignored_ct=ignored_ct,
            )
            report_step.print_report(join(out_dir, f"{base}_step{i}_{rate:g}Hz.pdf"))
            del report_step
        MPI.barrier()

    def compute_firing_rates(self, save_spiketrains=False, ignored_ct=None):
        # only rank 0 reads back the results
        if MPI.get_rank() != 0:
            MPI.barrier()
            return None
        self._ensure_scaffold()

        records = []
        self.spike_data = [] if save_spiketrains else None
        for i, (rate, start, stop) in enumerate(self.windows):
            # each frequency is its own short recording: load only that <rate>Hz folder
            # and measure the stim window [start, stop]; the settling transient that
            # precedes it is excluded by construction (it lies outside the window)
            sr = SpikingResults(
                scaffold=self.scaffold,
                simulation_name=self.sim_name,
                time_from=start,
                time_to=stop,
                folder_nio=self._freq_folder(i),
                ignored_ct=ignored_ct,
            )
            spikes = sr.filt_spikes  # one merged SpikeTrain per population
            duration_s = (stop - start) / 1e3

            row = {"mf_rate": rate}
            step_trains = {}
            for st, pop, n in zip(spikes, sr.populations, sr.nb_neurons):
                # mean firing rate = n_spikes / duration / n_cells
                row[pop] = st.size / duration_s / n if n > 0 else np.nan
                if save_spiketrains:
                    step_trains[pop] = st
            records.append(row)
            if save_spiketrains:
                self.spike_data.append(step_trains)
            del sr

        self.rate_df = pd.DataFrame.from_records(records)
        if self.tf_json is not None:
            self.update_tf_json()
        MPI.barrier()
        return self.rate_df

    def update_tf_json(self, path=None):
        if MPI.get_rank() != 0:
            return
        if self.rate_df is None:
            raise ValueError("run compute_firing_rates() before updating the TF json")
        path = path if path is not None else self.tf_json
        with open(path) as f:
            tf = json.load(f)

        df = self.rate_df
        mf_min, mf_max = round(min(self.mf_stims)), round(max(self.mf_stims))
        # mean firing response of each population at the lowest and highest mf drive
        row_min = df.loc[df["mf_rate"].idxmin()]
        row_max = df.loc[df["mf_rate"].idxmax()]

        for target in tf.values():
            for conn_name, conn in target.get("connections", {}).items():
                if conn.get("label") == "mf":
                    conn["rate_range"] = [mf_min, mf_max]
                    continue
                presyn = conn_name.split("_to_")[0]
                pop = PRESYN_TO_POP.get(presyn)
                if pop is None or pop not in df.columns:
                    continue
                r0, r1 = float(row_min[pop]), float(row_max[pop])
                conn["rate_range"] = [round(min(r0, r1)), round(max(r0, r1))]

        with open(path, "w") as f:
            json.dump(tf, f, indent=2)
        return tf

    def plot_raster(self, pops=None, step=0, output_path=None, markersize=1.0):
        if MPI.get_rank() != 0:
            return None
        if not self.spike_data:
            raise ValueError(
                "No spike trains saved; run compute_firing_rates(save_spiketrains=True) first"
            )
        step_trains = self.spike_data[step]
        pops = list(step_trains.keys()) if pops is None else pops

        fig, ax = plt.subplots(figsize=(12, 6))
        offset = 0
        yticks, ylabels = [], []
        for pop in pops:
            st = step_trains[pop]
            senders = st.array_annotations["senders"]
            _, inv = np.unique(senders, return_inverse=True)
            n = inv.max() + 1 if inv.size else 0
            ax.scatter(st.times.magnitude, inv + offset, s=markersize, label=pop)
            yticks.append(offset + n / 2)
            ylabels.append(pop)
            offset += n

        ax.set_yticks(yticks)
        ax.set_yticklabels(ylabels)
        ax.set_xlabel("time (ms)")
        ax.set_ylabel("population")
        ax.set_title(f"raster step {step} - mf {self.windows[step][0]:g} Hz")
        fig.tight_layout()
        if output_path is not None:
            fig.savefig(output_path)
        return fig, ax

    def _load_pop_spikes(self, i, ignored_ct=None):
        # cell type -> (merged SpikeTrain, 0-based senders) for stimulation step ``i``,
        # reading only that frequency's <rate>Hz folder (one recording in memory at a time)
        _, _, stop = self.windows[i]
        sr = SpikingResults(
            scaffold=self.scaffold,
            simulation_name=self.sim_name,
            time_from=0,
            time_to=stop,
            folder_nio=self._freq_folder(i),
            ignored_ct=ignored_ct if ignored_ct is not None else [],
        )
        pop_spikes = {}
        for pop, st in zip(sr._populations, sr._all_spikes):
            senders = np.asarray(st.array_annotations["senders"])
            pop_spikes[pop] = (st, senders - senders.min())
        return pop_spikes

    def compute_plv(
        self,
        connections=None,
        output_path="plv.json",
        min_conv=2,
        min_spikes=2,
        dt=0.1,
        kernel_sigma=20.0,
        seed=None,
        ignored_ct=None,
        n_jobs=-1,
        frequencies=None,
        max_pre=None,
        detrend=True,
        metric="plv",
        bin_ms=5.0,
        n_post=1,
        band=None,
        include_self=False,
    ):
        """
        For each connection, pick at random a significant postsynaptic neuron (with at
        least ``min_conv`` converging partners) and compute the phase locking value of
        its presynaptic ensemble for every stimulation step, plus the mean across steps
        and the value at the stimulation step closest to the middle of the mf range.
        Results are written to ``output_path`` (plv.json).

        ``connections`` (list of tags, default all those in ``tf_json``) and
        ``frequencies`` (list of mf rates, default all ``mf_stims``) restrict the
        computation to a subset -- e.g. a single connection at a single frequency.

        ``detrend`` (default True) removes the DC of each rate before the Hilbert
        transform; without it the PLV of tonic (near-constant-rate) populations is
        spuriously driven to ~1. ``max_pre`` caps the presynaptic ensemble to a random
        subsample of that size, keeping the O(n^2) pairwise cost bounded for highly
        convergent connections (the subsample is an unbiased estimate of the ensemble
        PLV and stays reproducible from ``seed``).

        The postsynaptic selection depends only on connectivity, so it is planned once up
        front on rank 0 (keeps the rng deterministic from ``seed``). The work is then
        parallelised over the ``n_jobs`` processes along the *frequency* axis: each worker
        reads one ``<rate>Hz`` recording and computes the PLV of every connection for it,
        so the I/O overlaps and all cores stay busy (``-1`` = all cores). At most
        ``n_jobs`` recordings are held in memory at once -- raise or lower ``n_jobs`` to
        trade memory for speed. A tqdm bar advances per finished frequency.
        """
        if metric not in ("plv", "correlation"):
            raise ValueError(f"metric must be 'plv' or 'correlation', got {metric!r}")
        key = "corr" if metric == "correlation" else "plv"  # json field prefix
        if MPI.get_rank() != 0:
            MPI.barrier()
            return None
        self._ensure_scaffold()
        if connections is None:
            connections = self.tf_connections()

        # select the stimulation steps (indices into self.windows) to process
        sel = list(range(len(self.windows)))
        if frequencies is not None:
            wanted = {float(f) for f in frequencies}
            sel = [i for i in sel if self.windows[i][0] in wanted]
            missing = wanted - {self.windows[i][0] for i in sel}
            if missing:
                raise ValueError(
                    f"frequencies {sorted(missing)} are not stimulation steps; "
                    f"available: {sorted(w[0] for w in self.windows)}"
                )
        if not sel:
            raise ValueError("no stimulation steps selected")

        # stimulation step closest to the middle of the selected mf range (ties -> lower freq);
        # for mf_stims 4..80 Hz this is 40 Hz. Reported as plv_mid.
        sel_rates = [self.windows[i][0] for i in sel]
        mid_rate = 0.5 * (min(sel_rates) + max(sel_rates))
        mid_freq = min(sel_rates, key=lambda f: (abs(f - mid_rate), f))

        rng = np.random.default_rng(seed)
        # load one recording on rank 0 just to learn which populations were recorded
        # (needed to skip connections whose presynaptic pop has no recorder), then free it
        first_spikes = self._load_pop_spikes(sel[0], ignored_ct)
        recorded = set(first_spikes)
        del first_spikes

        # cheap plan: pick n_post representative postsynaptic neurons (connectivity only,
        # freq-independent) and record each one's converging presynaptic ids. Averaging the
        # per-post synchrony over several post cells removes the single-sample variance.
        plan = []
        meta = {}
        for conn in connections:
            cs = self.scaffold.get_connectivity_set(conn)
            if cs.pre_type_name not in recorded:
                continue  # presynaptic population was not recorded
            pre_locs, post_locs = cs.load_connections().all()
            pre, post = pre_locs[:, 0], post_locs[:, 0]
            # converging count per post cell in one pass; keep the eligible ones
            uniq_post, counts = np.unique(post, return_counts=True)
            eligible = uniq_post[counts >= min_conv]
            if eligible.size == 0:
                continue
            k = min(int(n_post), eligible.size)
            post_ids = rng.choice(eligible, size=k, replace=False)
            ensembles, n_conv = [], []
            for pid in post_ids:
                pids = pre[post == int(pid)]
                n_conv.append(int(len(pids)))
                if max_pre is not None and len(pids) > max_pre:
                    pids = rng.choice(pids, size=max_pre, replace=False)
                ensembles.append(np.asarray(pids))
            plan.append((conn, cs.pre_type_name, ensembles))
            meta[conn] = {
                "pre_type": cs.pre_type_name,
                "post_type": cs.post_type_name,
                "post_neuron_ids": [int(p) for p in post_ids],
                "n_post_used": int(k),
                "n_pre": float(np.mean(n_conv)),  # mean structural convergence over sampled posts
                "n_pre_used": int(round(np.mean([len(e) for e in ensembles]))),
            }

        if not plan:
            raise ValueError("no connection has a recorded presynaptic population to measure")

        # --- resume: reuse values already in output_path, recompute only what's missing ---
        existing = {}
        if exists(output_path):
            try:
                with open(output_path) as f:
                    existing = json.load(f)
            except Exception:
                existing = {}

        per_freq = {conn: {} for conn in meta}
        for conn in meta:
            for fk, v in existing.get(conn, {}).get(f"{key}_per_frequency", {}).items():
                per_freq[conn][fk] = v  # presence (even null) counts as already computed

        def _ok(v):
            return v is not None and not (isinstance(v, float) and np.isnan(v))

        def _write():  # rewrite the whole (small) json atomically; returns the merged dict
            out = dict(existing)  # keep connections not touched by this run
            for conn, pf in per_freq.items():
                clean = {k: (float(v) if _ok(v) else None) for k, v in pf.items()}
                vals = [v for v in clean.values() if v is not None]
                avail = {float(k): v for k, v in clean.items() if v is not None}
                out[conn] = {
                    **meta[conn],
                    f"{key}_per_frequency": clean,
                    f"{key}_mean": float(np.mean(vals)) if vals else None,
                    # value at the mid-range frequency (40 Hz here); nearest available so it is
                    # never null while the run is still filling in.
                    f"{key}_mid": (
                        avail[min(avail, key=lambda f: abs(f - mid_freq))] if avail else None
                    ),
                }
            tmp = f"{output_path}.tmp"
            with open(tmp, "w") as f:
                json.dump(out, f, indent=2)
            replace(tmp, output_path)
            return out

        # one task per MISSING (frequency, connection): the bar advances per connection-freq
        # (showing the current freq & conn) and plv.json is written after each one. Submitted
        # frequency-major so each worker's per-freq recording cache stays warm across its conns.
        todo = [
            (idx, conn, pre_type, pre_ensembles)
            for idx in sel
            for conn, pre_type, pre_ensembles in plan
            if f"{self.windows[idx][0]:g}" not in per_freq[conn]
        ]
        if not todo:
            out = _write()
            MPI.barrier()
            return out

        ignored = ignored_ct if ignored_ct is not None else []
        tasks = [
            delayed(_sync_conn_job)(
                self.scaffold_path,
                self.config_path,
                self.sim_name,
                self._freq_folder(idx),
                self.windows[idx][1],
                self.windows[idx][2],
                conn,
                pre_type,
                pre_ensembles,
                metric,
                dt,
                kernel_sigma,
                bin_ms,
                min_spikes,
                detrend,
                ignored,
                band,
                include_self,
            )
            for (idx, conn, pre_type, pre_ensembles) in todo
        ]
        # batch_size = #connections so each batch is one frequency's connections (todo is
        # frequency-major) -> dispatched to a single worker that loads that recording once
        # (per-worker cache), while results still stream per (freq, conn) for the bar.
        gen = Parallel(
            n_jobs=n_jobs, batch_size=len(plan), pre_dispatch="all", return_as="generator"
        )(tasks)
        out = None
        bar = tqdm(total=len(todo), desc=metric.upper(), unit="conn")
        for (idx, conn, _pt, _pi), plv in zip(todo, gen):
            per_freq[conn][f"{self.windows[idx][0]:g}"] = plv
            bar.set_postfix_str(f"{self.windows[idx][0]:g}Hz · {conn}")
            bar.update(1)
            out = _write()  # update plv.json after each (freq, conn)
        bar.close()
        MPI.barrier()
        return out


class SNNSimulate_forValidation(SNNSimulate_forMFM):
    def __init__(
        self,
        protocol,
        config_path,
        scaffold_path,
        rate,
        tf_json=None,
        output_path=None,
        stim_duration=1000.0,
        transient=1000.0,
        **protocol_params,
    ):
        if protocol not in PROTOCOLS:
            raise ValueError(f"protocol must be one of {sorted(PROTOCOLS)}, got {protocol!r}")
        super().__init__(
            mf_stims=[rate],
            config_path=config_path,
            scaffold_path=scaffold_path,
            tf_json=tf_json,
            output_path=output_path,
            stim_duration=stim_duration,
            transient=transient,
        )
        self.protocol = protocol
        self.rate = float(rate)

        allowed = PROTOCOLS[protocol]["params"]
        unknown = set(protocol_params) - set(allowed)
        if unknown:
            raise ValueError(
                f"{protocol!r} accepts only {sorted(allowed)}, " f"got unexpected {sorted(unknown)}"
            )
        self.protocol_params = {}
        for name, default in allowed.items():
            val = protocol_params.get(name, default)
            self.protocol_params[name] = float(val if val is not None else self.rate)

    def _stim_device(self, start, stop):
        return {
            "device": PROTOCOLS[self.protocol]["device"],
            "rate": self.rate,
            **self.protocol_params,
            "start": start,
            "stop": stop,
            "targetting": self._targetting,
            "weight": self._bg_weight,
            "delay": self._bg_delay,
        }

    def prepare_sim(self, rate=None):
        # single-frequency validation run: the protocol drives from t=0 for the whole
        # stim_duration; analyses discard the leading transient. ``rate`` is supplied by
        # the base simulate() loop (mf_stims == [self.rate]); the protocol itself always
        # drives at self.rate.
        sim = self._select_basal_sim()

        stop = self.stim_duration
        sim.devices["mf_validation"] = self._stim_device(0.0, stop)
        # window label: the driving frequency if the protocol has one, else the rate
        label = self.protocol_params.get("frequency", self.rate)
        self.windows = [(float(label), self.transient, stop)]
        sim.duration = stop
        return sim


class SNNForValidation(SNNSimulate_forMFM):
    """Run a stimulation protocol **inside a time window** of a longer simulation, for
    dynamic MFM validation.

    The mossy fibres receive the protocol device (``poisson_step`` or
    ``sinusoidal_poisson``) only during ``[stim_start, stim_end]``; before and after the
    window there is no mossy drive (baseline). The whole run lasts ``sim_duration``
    (default 3 s, stimulus 1-2 s) and analyses discard the leading ``transient``
    (default 500 ms). :meth:`mossy_envelope` returns the matching drive time course to
    feed the mean-field model so it sees exactly the same stimulus.
    """

    def __init__(
        self,
        protocol,
        config_path,
        scaffold_path,
        rate,
        stim_start=1000.0,
        stim_end=2000.0,
        sim_duration=3000.0,
        tf_json=None,
        output_path=None,
        transient=500.0,
        **protocol_params,
    ):
        if protocol not in PROTOCOLS:
            raise ValueError(f"protocol must be one of {sorted(PROTOCOLS)}, got {protocol!r}")
        super().__init__(
            mf_stims=[rate],
            config_path=config_path,
            scaffold_path=scaffold_path,
            tf_json=tf_json,
            output_path=output_path,
            stim_duration=sim_duration,
            transient=transient,
        )
        self.protocol = protocol
        self.rate = float(rate)
        self.stim_start = float(stim_start)
        self.stim_end = float(stim_end)

        allowed = PROTOCOLS[protocol]["params"]
        unknown = set(protocol_params) - set(allowed)
        if unknown:
            raise ValueError(f"{protocol!r} accepts only {sorted(allowed)}, got {sorted(unknown)}")
        self.protocol_params = {}
        for name, default in allowed.items():
            val = protocol_params.get(name, default)
            self.protocol_params[name] = float(val if val is not None else self.rate)

    def _stim_device(self, start, stop):
        return {
            "device": PROTOCOLS[self.protocol]["device"],
            "rate": self.rate,
            **self.protocol_params,
            "start": start,
            "stop": stop,
            "targetting": self._targetting,
            "weight": self._bg_weight,
            "delay": self._bg_delay,
        }

    def prepare_sim(self, rate=None):
        # the protocol device drives the mossy fibres only during [stim_start, stim_end];
        # the full run is sim_duration and analyses discard the leading transient
        sim = self._select_basal_sim()
        sim.devices["mf_validation"] = self._stim_device(self.stim_start, self.stim_end)
        sim.duration = self.stim_duration
        self.windows = [(self.rate, self.transient, self.stim_duration)]
        return sim

    def mossy_envelope(self, t_ms):
        """Mossy drive time course (Hz) to feed the MFM so it sees the same protocol:
        0 outside ``[stim_start, stim_end]``; inside, the constant ``rate`` (step) or the
        sinusoid ``rate + amplitude*sin(2*pi*frequency*(t-stim_start))``."""
        t_ms = np.asarray(t_ms, dtype=float)
        env = np.zeros_like(t_ms)
        inw = (t_ms >= self.stim_start) & (t_ms < self.stim_end)
        if self.protocol == "sinusoidal_poisson":
            f, a = self.protocol_params["frequency"], self.protocol_params["amplitude"]
            env[inw] = self.rate + a * np.sin(2 * np.pi * f * (t_ms[inw] - self.stim_start) / 1e3)
        else:
            env[inw] = self.rate
        return np.clip(env, 0.0, None)
