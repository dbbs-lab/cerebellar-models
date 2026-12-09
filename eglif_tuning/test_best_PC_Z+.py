from utils import *

from cerebellar_models.optimization.fitness import *


def build_cell_params_PC(best_params):
    return {
        "A1": float(best_params[3]),
        "A2": float(best_params[4]),
        "C_m": 334,
        "E_L": -59,
        "I_e": float(best_params[0]),
        "V_m": -59.0,
        "V_min": -350,
        "V_reset": -69,
        "V_th": -43,
        "k_1": float(best_params[5]),
        "k_2": float(best_params[2]),
        "k_adap": float(best_params[1]),
        "t_ref": 0.5,
        "tau_m": 47,
    }


def compute_errors_PC(targ, nest, protocol):
    rheobase_error, thr = rheobase_loss(nest, targ)
    sel = currents_above_thr(targ, thr)

    pacemaking = pacemaking_loss(targ, nest)
    cv_err = cv_loss(targ, nest)
    rheobase_error, thr = rheobase_loss(nest, targ)
    sel = currents_above_thr(targ, thr)
    curv = curvature_loss(targ, nest, sel, use_max_slope_penalty=True)
    gap = gap_loss(targ, nest, sel, weighted="high")
    adap = adaptation_index_loss(targ, nest, protocol, sel=sel)
    neg_lat = post_first_spike_loss(
        targ, nest, protocol, thr=thr, sign="neg", tol_frac=0.5, mode="mean"
    )

    return {
        "Rheobase": float(rheobase_error),
        "fI curvature error": float(curv),
        "fI gap_error": float(gap),
        "cv_error": float(cv_err),
        "pacemaking_error": float(pacemaking),
        "adaptation_index_error": float(adap),
        "post_stim_neg_latency_error": float(neg_lat),
    }


if __name__ == "__main__":
    cell_name = "PC_Z+"

    archive_path = "PC_Z+_opt/archive.pkl"
    archive = load_archive(archive_path)
    best_params, best_fitness, _ = select_from_archive(archive)
    cell_params_best = build_cell_params_PC(best_params)
    print(f"Best cell parameters for {cell_name}: {cell_params_best}")

    # Must match the optimizer window: the NEURON target traces apply the current
    # step over [200, 700] ms (trace length 2000 ms). A post-stim window (e.g.
    # 1000.5-2000) measures only the spontaneous pacemaker rate -> flat target f-I.
    protocol = {
        "start_stim": 200.0,
        "end_stim": 700.0,
        "duration": 2000.0,
        "threshold": cell_params_best["V_th"],
    }
    data_folder = f"tofit_eglif/results_tofitEglif/{cell_name}/"

    target_features = extract_multicomp_features(multicomp_data=data_folder, protocol=protocol)
    _, nest_features = extract_nest_features(
        multicomp_features=target_features,
        cell_params=cell_params_best,
        protocol=protocol,
    )

    error_dict = compute_errors_PC(target_features, nest_features, protocol)
    print(f"Final errors: {error_dict}")

    output_fig_dir = f"./figs/{cell_name}"
    os.makedirs(output_fig_dir, exist_ok=True)

    results = nest_protocol(target_features, cell_params_best, protocol, multimeter=True)
    plot_results(
        target_features,
        results,
        cell_params_best,
        protocol["start_stim"],
        protocol["end_stim"],
        cell_name,
        output_dir=output_fig_dir,
    )
    plot_spike_raster(target_features, results, data_folder, protocol, cell_name, output_fig_dir)
    plot_error_bar(error_dict, cell_name, output_fig_dir)
    save_outputs(cell_name, cell_params_best, error_dict, out_dir="./results_opt")
