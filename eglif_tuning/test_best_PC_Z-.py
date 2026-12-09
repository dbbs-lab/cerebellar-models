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
    onset_neg_sel = sel[sel < 0]
    onset_neg = (
        gap_loss(targ, nest, onset_neg_sel, metric="relative") if onset_neg_sel.size else 0.0
    )

    return {
        "Rheobase": float(rheobase_error),
        "fI curvature error": float(curv),
        "fI gap_error": float(gap),
        "cv_error": float(cv_err),
        "pacemaking_error": float(pacemaking),
        "adaptation_index_error": float(adap),
        "post_stim_neg_latency_error": float(neg_lat),
        "onset_neg_gap_error": float(onset_neg),
    }


if __name__ == "__main__":
    cell_name = "PC_Z-"

    archive_path = "PC_Z-_opt/archive.pkl"
    archive = load_archive(archive_path)

    # Archive selection: the default compromise/ASF knee (select_from_archive)
    # minimised the worst of all 6 objectives and landed on gap_error ~0.096 ->
    # the f-I sat visibly BELOW the target over the whole suprathreshold range
    # (too much error on the frequencies). The pure best-gap member (gap ~0.046)
    # exists but saturates the negative-current rebound objective (neg_lat ~0.146).
    # So we pick with an explicit trade-off: minimise gap_error (f-I magnitude)
    # subject to neg_lat_error <= NEG_LAT_CAP, i.e. best frequency fit without
    # blowing up the rebound. Raise the cap to 0.15 for the pure best-gap member,
    # lower it to 0.07 to fall back near the knee.
    NEG_LAT_CAP = 0.13
    objs = archive["objectives"]
    gi, ni = objs.index("gap_error"), objs.index("neg_lat_error")
    members = archive["members"]
    feasible = [k for k, m in enumerate(members) if m["fitness"][ni] <= NEG_LAT_CAP]
    i = min(feasible, key=lambda k: members[k]["fitness"][gi])
    best_params, best_fitness = members[i]["params"], tuple(members[i]["fitness"])
    print(
        f"Selected archive member #{i} (gap_error={members[i]['fitness'][gi]:.3f}, "
        f"neg_lat_error={members[i]['fitness'][ni]:.3f}) under NEG_LAT_CAP={NEG_LAT_CAP}"
    )
    cell_params_best = build_cell_params_PC(best_params)
    print(f"Best cell parameters for {cell_name}: {cell_params_best}")

    # Must match the optimizer window: the NEURON target traces apply the current
    # step over [200, 700] ms (trace length 2000 ms). Extracting features in a
    # post-stim window (e.g. 1000.5-2000) measures only the spontaneous pacemaker
    # rate (~85 Hz, flat vs current) -> a meaningless flat target f-I.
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
