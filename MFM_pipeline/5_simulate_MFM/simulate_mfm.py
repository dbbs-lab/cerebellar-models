"""
Run a cerebellar mean-field (MFM) simulation from the fitted analytical transfer
functions (the ``P`` threshold coefficients stored in each
``analyticalTF_*.json``) under a mossy-fiber stimulation protocol, and save the
firing-rate time series of every population (mean ± std band) as stacked subplots.

Uses the **second-order** master equation (means + covariances), so the ±std band is the
genuine integrated covariance (see ``band_label`` / ``MeanFieldSimulation.std``). The
default drive is a 40 Hz Poissonian mossy input and the step-4 **tuned gains** are applied
by default. With the gains on, the 2nd-order explicit-Euler scheme (the TVB-aligned library
default) diverges, so this example integrates with **RK4** by default (``--method euler`` to
reproduce the unstable TVB scheme, ``--no-gains`` for the bare TFs). The dynamic SNN
validation, by contrast, runs at first order — ``run_validation_protocol.py``.

Example::

    python 5_simulate_MFM/simulate_mfm.py               # Z-, 2nd order RK4, 40 Hz Poisson, tuned gains
    python 5_simulate_MFM/simulate_mfm.py --microzone Z+ --rate 10
    python 5_simulate_MFM/simulate_mfm.py --no-gains --method euler   # bare TFs, TVB scheme
"""

import argparse
import os

import matplotlib

matplotlib.use("Agg")

from cerebellar_models.MFM.simulate_mfm import (
    DEFAULT_CI_VEC,
    MeanFieldSimulation,
    band_label,
)

# analytical TFs fitted in 3_analytical_TFs, tuned gains from 4_tuning_MFM (repo-root anchored)
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TF_DIR = os.path.join(REPO_ROOT, "3_analytical_TFs", "output_analytical_TFs")
TUNE_DIR = os.path.join(REPO_ROOT, "4_tuning_MFM", "output_MFM_tuning")
OUTPUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output_MFM_sims")


def default_gains(microzone):
    """Tuned connection gains for a microzone (from step 4)."""
    return os.path.join(TUNE_DIR, f"MFM_{microzone}_tuned", "tuned_gains.json")


# population sizes from the scaffold (mouse_cerebellum.hdf5): mossy drive = glomeruli,
# MLI = basket (150) + stellate (300)
NETWORK_SIZES = {"Ngrc": 30420, "Ngoc": 69, "Nmossy": 2340, "Nmli": 450, "Npc": 68}


def cell_names(microzone):
    """Saved analytical-TF names for each mean-field population."""
    return {
        "GrC": "granule_cell",
        "GoC": "golgi_cell",
        "MLI": "MLI",
        "PC": f"purkinje_cell_{microzone}",
    }


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument(
        "--microzone",
        default="Z-",
        choices=("Z-", "Z+"),
        help="Purkinje-cell microzone TF to load (default Z-)",
    )
    ap.add_argument(
        "--rate", type=float, default=40.0, help="mean mossy-fiber Poisson rate in Hz (default 40)"
    )
    ap.add_argument(
        "--sim-len", type=float, default=1.0, help="simulation length in s (default 1.0)"
    )
    ap.add_argument(
        "--dt", type=float, default=1e-4, help="integration time step in s (default 1e-4)"
    )
    ap.add_argument(
        "--T", type=float, default=3.5e-3, help="master-equation time constant (default 3.5e-3)"
    )
    ap.add_argument("--w", type=float, default=0.0, help="adaptation coupling (default 0)")
    ap.add_argument(
        "--method",
        default="rk4",
        choices=("euler", "rk4"),
        help="2nd-order time stepper: 'rk4' (default — stays stable with the tuned "
        "gains) or 'euler' (TVB-aligned library default, but diverges at 2nd "
        "order once the gains are applied)",
    )
    ap.add_argument("--no-variance", action="store_true", help="plot rates without the ±std band")
    ap.add_argument("--tf-dir", default=TF_DIR, help="directory with analyticalTF_*.json")
    ap.add_argument(
        "--gains", default=None, help="tuned_gains.json (default: step-4 gains for the microzone)"
    )
    ap.add_argument(
        "--no-gains",
        action="store_true",
        help="run the bare TFs without the tuned connection gains",
    )
    ap.add_argument("--output-dir", default=OUTPUT_DIR, help="where to save the plot")
    ap.add_argument("--seed", type=int, default=0, help="RNG seed for the Poisson drive")
    args = ap.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    order = 2  # this example runs the 2nd-order master equation (genuine covariance band)
    sim = MeanFieldSimulation.from_analytical_tfs(
        cell_names(args.microzone),
        NETWORK_SIZES,
        ci_vec=list(DEFAULT_CI_VEC),  # non-zero CI keeps the 2nd-order integrator in-domain
        tf_dir=args.tf_dir,
        order=order,
        integ_method=args.method,
        sim_len=args.sim_len,
        dt=args.dt,
        T=args.T,
        w=args.w,
        seed=args.seed,
    )

    gains = None if args.no_gains else (args.gains or default_gains(args.microzone))
    if gains:
        sim.load_gains(gains)
        print(f"Loaded tuned connection gains from {gains}")

    # Poissonian mossy drive (default 40 Hz) aggregated over the mossy population
    t = sim._time()
    mossy = sim.poisson_input(t, args.rate, args.dt, n_sources=NETWORK_SIZES["Nmossy"], rng=sim.rng)
    sim.simulate(mossy_input=mossy)

    means = sim.mean_rates()
    print(
        f"Mean-field steady rates (2nd order [{args.method}], PC {args.microzone}, "
        f"mossy ~{args.rate} Hz Poisson):"
    )
    for lbl in ("GrC", "GoC", "MLI", "PC", "mossy"):
        print(f"  {lbl:6s}: {means[lbl]:7.2f} Hz")

    out = os.path.join(
        args.output_dir,
        f"mfm_sim_{args.microzone}_order{order}_{args.method}_mossy{args.rate:g}Hz.png",
    )
    title = (
        f"MFM 2nd order ({args.method}) — PC {args.microzone} — "
        f"mossy {args.rate:g} Hz Poisson  |  band: {band_label(order)}"
    )
    sim.plot(output_path=out, title=title, show_variance=not args.no_variance)
    print(f"\nSaved → {out}")


if __name__ == "__main__":
    main()
