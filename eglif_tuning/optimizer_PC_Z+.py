from utils import *

from cerebellar_models.optimization.features import *
from cerebellar_models.optimization.fitness import *
from cerebellar_models.optimization.optimizer import ArchiveND, Constraint, Optimizer

warnings.filterwarnings("ignore")
logging.getLogger().setLevel(logging.ERROR)
for name in ("deap", "matplotlib", "numexpr"):
    logging.getLogger(name).setLevel(logging.ERROR)
np.seterr(all="ignore")
os.environ.setdefault("PYTHONWARNINGS", "ignore")


cell_params = {
    "A1": 157.622,
    "A2": 172.622,
    "C_m": 334,
    "E_L": -59,
    "I_e": 590.0,
    "V_m": -59.0,
    "V_min": -350,
    "V_reset": -69,
    "V_th": -43,
    "k_1": 0.195,
    "k_2": 0.041,
    "k_adap": 1.491,
    "t_ref": 0.5,
    "tau_m": 47,
}

protocol = {
    "start_stim": 200.0,  # updated multicomp traces: 500 ms step from 200 to 700 ms, 2 s total
    "end_stim": 700.0,
    "duration": 2000.0,
    "threshold": cell_params["V_th"],
}

KADAP_MAX = 1.5

# Regime enforced on (k_2, k_adap) of the subthreshold V-I_adap system (leak +1/tau_m):
#   "oscillatory" -> Delta < 0: complex eigenvalues. k_2 = 1/tau_m is the sustained
#                    center, k_2 > 1/tau_m are damped foci. STRICT SUBSET of stability.
#   "stability"   -> det > 0 only: also allows overdamped stable nodes (Delta > 0).
# Both keep trace < 0 via the k_2 lower bound (k_2 >= 1/tau_m).
REGIME = "stability"

# Regime constraints (oscillatory_constrain / stability_constrain) live in utils.py.
# Each regime needs its own k_2 upper bound so the induced k_adap floor never
# exceeds KADAP_MAX (floor(k2_max) = KADAP_MAX) -> feasible region stays non-empty.
_tau_m, _C_m = cell_params["tau_m"], cell_params["C_m"]
if REGIME == "oscillatory":
    _constraint_fn, _constraint_name = oscillatory_constrain, "Delta<0: kadap>(C/4)(k2+1/tau)^2"
    _k2_upper = (4.0 * KADAP_MAX / _C_m) ** 0.5 - 1.0 / _tau_m
elif REGIME == "stability":
    _constraint_fn, _constraint_name = stability_constrain, "det>0: kadap>(C/tau)*k2"
    _k2_upper = KADAP_MAX * _tau_m / _C_m
else:
    raise ValueError(f"REGIME must be 'oscillatory' or 'stability', got {REGIME!r}")

bounds = {
    "I_e": (0.01, 1500.0),
    "k_adap": (0.0, KADAP_MAX),
    "k_2": (1.0 / _tau_m - 1e-9, _k2_upper),  # lower = trace<0 (k_2 >= 1/tau_m)
    "A1": (0.01, 2500.0),  # 2000
    "A2": (0.01, 1500.0),
    "k_1": (0.0, 2.0),
}

data_folder = os.path.join(os.path.dirname(__file__), "tofit_eglif/results_tofitEglif/PC_Z+/")

LOSS_KWARGS = {
    curvature_loss: {"use_max_slope_penalty": True},
    gap_loss: {"weighted": "gaussian"},
    # neg-current rebound: post-stim first-spike latency, permissive (50% tol, averaged)
    post_rebound_loss: {"sign": "neg", "window": 150.0, "scale": 7},
}


# EVALUATION function
def evaluate_PC(opt, ind, cell_params=None):
    params = dict(cell_params or opt.model_params)
    for i, p in enumerate(opt.opt_params):
        params[p] = float(ind[i])
    opt.model_params = params

    targ = opt._extract_multicomp_features()
    nest = opt._extract_nest_features(targ_df=targ)

    pacemaking = pacemaking_loss(targ, nest)
    cv_err = cv_loss(targ, nest)
    rheo, thr = rheobase_loss(nest, targ)
    sel = currents_above_thr(targ, thr)  # includes the onset point -> gap matches its value
    # Z+ pacemaker has a smooth onset (no rheobase discontinuity), and its supra-threshold f-I
    # is nearly linear: keep the full sel so the curved onset sets the curvature scale, else
    # the near-linear tail makes curvature_loss ill-conditioned (tiny scale -> inflated error).
    curv = curvature_loss(targ, nest, sel, **LOSS_KWARGS[curvature_loss])
    gap = gap_loss(targ, nest, sel, **LOSS_KWARGS[gap_loss])
    # adap = adaptation_index_loss(targ, nest, protocol, sel=sel_shape)
    neg_loss = post_rebound_loss(targ, nest, protocol, thr=thr, **LOSS_KWARGS[post_rebound_loss])

    return (
        float(pacemaking),
        float(cv_err),
        float(rheo),
        float(curv),
        float(gap),
        # float(adap),
        float(neg_loss),
    )


if __name__ == "__main__":

    fitness = {
        k: -1
        for k in [
            "pacemaking_error",
            "cv_error",
            "rheobase_error",
            "curv_error",
            "gap_error",
            # "adaptation_index_error",
            "neg_lat_error",
        ]
    }

    archive = ArchiveND(eps_vec=[0.05] * 6, tau_vec=[0.15] * 6, cap=1000)

    opt = Optimizer(
        multicomp_data=data_folder,
        protocol=protocol,
        nest_model="eglif_multirec",
        opt_params=list(bounds.keys()),
        model_params=cell_params,
        fitness=fitness,
        bounds=bounds,
        archive=archive,
        knee_weights=[1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
    )

    # --- Constraints ---
    opt.add_constraint(
        Constraint(
            func=constrain_bounds,
            name="bounds",
            ctx={"bounds": {i: v for i, v in enumerate(bounds.values())}},
        )
    )
    opt.add_constraint(
        Constraint(
            func=_constraint_fn,
            name=_constraint_name,
            ctx={
                "idx_kadap": opt.opt_params.index("k_adap"),
                "idx_k2": opt.opt_params.index("k_2"),
                "C_m": cell_params["C_m"],
                "tau_m": cell_params["tau_m"],
            },
        )
    )

    # --- Initialization & Evaluation ---
    opt.FI_SNAPSHOT_INTERVAL = 5
    opt.init_params_fn = random_init
    opt.evaluate_fn = evaluate_PC
    opt.fitness_params = LOSS_KWARGS
    opt.print_evolution = True
    opt.select_from_archive = True

    opt.N_GEN = 150
    opt.POP_SIZE = 128
    opt.INDPB = 0.17
    output_folder = "PC_Z+_opt"
    os.makedirs(output_folder, exist_ok=True)
    opt.output_path = output_folder
    opt.set_optimizer()

    best, fit = opt.optimize()
    print("Optimization complete")
    print("Best individual:", best)
    print("Fitness:", fit)
