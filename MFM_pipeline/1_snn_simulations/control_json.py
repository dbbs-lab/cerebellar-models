"""Post-process TF_dict.json so every connection that shares a mean-field label
carries the SAME input rate_range.

Why this is needed
------------------
`SNNSimulate_forMFM.update_tf_json` writes each connection's ``rate_range`` from
the firing range of its OWN presynaptic population. When two populations are
fused under a single mean-field label (basket + stellate -> ``MLI``), their
ranges differ slightly (e.g. BC [21,112] vs SC [19,113]). That breaks the
numerical TF pipeline:
  * ``NumericalTransferFunctionSimulator`` rejects a within-cell conflict
    (PC has both basket_to_purkinje and stellate_to_purkinje labelled ``MLI``);
  * ``MLI_TF`` fuses the BC and SC templates and requires identical MLI axes.

This script reconciles every label to the UNION ``[min(all mins), max(all maxes)]``
taken across the WHOLE TF_dict, in place. Idempotent — safe to re-run. Meant to
run right after the SNN pipeline (which produced the per-population ranges), so
TF_dict.json never needs hand-editing.

Usage
-----
    python control_json.py                 # fixes ../TF_dict.json
    python control_json.py path/to/TF.json
    python control_json.py --dry-run       # report only, no write
"""

import argparse
import json

from cerebellar_models.MFM.utils import cfg


def reconcile_label_ranges(tf_path=cfg.tf_dict, write=True, verbose=True):
    """Set every connection's rate_range to the per-label union across TF_dict.

    Returns (union_ranges: {label: [lo, hi]}, changed: [(cell, conn, old, new)]).
    No-op on non-root MPI ranks (only rank 0 writes).
    """
    try:  # don't let several MPI ranks write the same file
        from mpi4py import MPI

        if MPI.COMM_WORLD.Get_rank() != 0:
            return {}, []
    except Exception:
        pass

    with open(tf_path) as f:
        tf = json.load(f)

    # 1) union range per label across ALL connections of ALL target cells
    union = {}
    for target in tf.values():
        for conn in target.get("connections", {}).values():
            label, rr = conn.get("label"), conn.get("rate_range")
            if label is None or rr is None:
                continue
            lo, hi = rr
            if label in union:
                plo, phi = union[label]
                union[label] = [min(plo, lo), max(phi, hi)]
            else:
                union[label] = [lo, hi]

    # 2) apply, recording what changed
    changed = []
    for cell, target in tf.items():
        for conn_name, conn in target.get("connections", {}).items():
            label, rr = conn.get("label"), conn.get("rate_range")
            if label is None or rr is None:
                continue
            new = list(union[label])
            if rr != new:
                changed.append((cell, conn_name, rr, new))
                conn["rate_range"] = new

    if verbose:
        if changed:
            print(f"Reconciled {len(changed)} rate_range(s) to the per-label union:")
            for cell, conn_name, old, new in changed:
                print(f"  {cell}:{conn_name}  {old} -> {new}")
        else:
            print("All label rate_ranges already consistent; nothing to change.")
        print("Per-label union ranges:", {k: union[k] for k in sorted(union)})

    if write and changed:
        with open(tf_path, "w") as f:
            json.dump(tf, f, indent=2)
        if verbose:
            print(f"Saved -> {tf_path}")

    return union, changed


if __name__ == "__main__":
    ap = argparse.ArgumentParser(
        description="Unify TF_dict.json connection rate_ranges per mean-field label (union)."
    )
    ap.add_argument(
        "tf_path",
        nargs="?",
        default=cfg.tf_dict,
        help="path to TF_dict.json (default: ../TF_dict.json, i.e. repo root from 1_snn_simulations)",
    )
    ap.add_argument("--dry-run", action="store_true", help="report changes without writing")
    args = ap.parse_args()
    reconcile_label_ranges(args.tf_path, write=not args.dry_run)
