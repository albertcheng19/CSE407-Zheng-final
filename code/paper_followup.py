"""Recompute publication-aligned summaries and two matched sensitivity analyses."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from submission_stages import original_init, read, sha
from v3_features import digest
from v5_analysis import setup
from v5_backend import engine, search
from v5_statistics import holm, weighted_auc
from v4_run import validate


ORDERS = 8
SEED = 42017


def auc(hp, nhp):
    if not len(hp) or not len(nhp):
        return None
    return weighted_auc(hp, np.ones(len(hp)), nhp, np.ones(len(nhp)))


def exact_sign_flip(differences):
    """Enumerate the 2^12 family signs under symmetric paired differences."""
    values = np.asarray(differences)
    flipped = np.asarray(list(product((-1, 1), repeat=len(values)))) @ values
    return float(np.mean(np.abs(flipped) >= abs(values.sum()) - 1e-12))


def ordered_search(job):
    model, row, truth, order_id, order = job
    # The source labels and coordinates are permuted together. Undo the
    # permutation on the result before evaluating the fixed cognate mapping.
    from submission_stages import EVAL_FEATURES

    permuted = {**model, **{k: [model[k][i] for i in order]
                          for k in ("points", "allowed", "source_indices")}}
    target = EVAL_FEATURES[row["target"]]
    result = search(permuted, target)
    nodes = result["nodes"]
    if result["status"] == "unresolved":
        result = search(permuted, target, timeout=30, node_budget=2_000_000)
        nodes += result["nodes"]
    validate(permuted, target, result)
    indices = result["indices"]
    restored = [indices[i] for i in np.argsort(order)] if indices is not None else None
    return {
        "motif": row["motif"], "identifier": row["identifier"], "group": row["group"],
        "order_id": order_id, "status": result["status"], "lrmsd": result["lrmsd"],
        "nodes": int(nodes), "indices": restored,
        "cognate": restored == truth if truth is not None and result["status"] in {"match", "no_match"} else None,
    }


def save(path, data):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(data, indent=2, allow_nan=False), encoding="utf-8")
    temporary.replace(path)


def order_sensitivity(work, v5, rows, workers):
    features = work / "pipeline_v4/evaluation_features.json"
    models = work / "pipeline_v4/models.json"
    truth = work / "pipeline_v4/operational_truth.json"
    key = digest([sha(path) for path in (features, models, truth, Path(__file__),
                                        v5 / "evaluation_results.jsonl")] + [engine("ca"), ORDERS, SEED])
    path = v5 / "rank_order_searches.json"
    if path.exists():
        cached = read(path)
        if cached["key"] == key:
            return cached

    rng = np.random.default_rng(SEED)
    cognates = read(truth)
    jobs = []
    orders = {}
    for model in (m for m in read(models) if m["representation"] == "ca"):
        motif = model["motif"]
        identity = tuple(range(len(model["points"])))
        permutations = [identity]
        while len(permutations) <= ORDERS:
            order = tuple(map(int, rng.permutation(len(identity))))
            if order not in permutations:
                permutations.append(order)
        orders[motif] = permutations
        for row in (r for r in rows if r["motif"] == motif):
            indices = cognates.get(f'{motif}|{row["identifier"]}', {}).get("indices")
            jobs.extend((model, row, indices, j, order) for j, order in enumerate(permutations))
    with ProcessPoolExecutor(min(workers, 10), initializer=original_init) as pool:
        records = list(pool.map(ordered_search, jobs, chunksize=12))
    baseline = {(r["motif"], r["identifier"]): r for r in records if r["order_id"] == 0}
    for row in rows:
        check = baseline[row["motif"], row["identifier"]]
        if row["status"] != check["status"] or row["indices"] != check["indices"]:
            raise ValueError(f'ET control differs from original search for {row["motif"]}/{row["identifier"]}')
    data = {"key": key, "seed": SEED, "orders": orders, "rows": records}
    save(path, data)
    return data


def summarize_orders(data):
    families = []
    for motif in data["orders"]:
        rows = [r for r in data["rows"] if r["motif"] == motif]
        results = []
        for order_id in range(ORDERS + 1):
            selected = [r for r in rows if r["order_id"] == order_id]
            groups = {g: [r for r in selected if r["group"] == g] for g in ("HP", "NHP")}
            scores = [[r["lrmsd"] if r["status"] == "match" else np.inf for r in groups[g]
                       if r["status"] in {"match", "no_match"}] for g in groups]
            results.append({"order_id": order_id, "nodes": sum(r["nodes"] for r in selected),
                            "auc": auc(*scores),
                            "confirmed_cognates": sum(r["cognate"] is True for r in groups["HP"]),
                            "unresolved": sum(r["status"] not in {"match", "no_match"} for r in selected)})
        baseline, *shuffled = results
        row = {"motif": motif, "orders": results}
        for measure in ("nodes", "auc", "confirmed_cognates", "unresolved"):
            row[f"ranked_{measure}"] = baseline[measure]
            row[f"shuffled_mean_{measure}"] = float(np.mean([r[measure] for r in shuffled]))
        families.append(row)
    node_log_ratio = [np.log1p(r["ranked_nodes"]) - np.log1p(r["shuffled_mean_nodes"]) for r in families]
    auc_difference = [r["ranked_auc"] - r["shuffled_mean_auc"] for r in families]
    cognate_difference = [r["ranked_confirmed_cognates"] - r["shuffled_mean_confirmed_cognates"] for r in families]
    p = {name: exact_sign_flip(values) for name, values in
         [("auc", auc_difference), ("cognate", cognate_difference), ("nodes", node_log_ratio)]}
    return {"families": families, "comparisons": len(data["rows"]),
            "mean_auc_ranked": float(np.mean([r["ranked_auc"] for r in families])),
            "mean_auc_shuffled": float(np.mean([r["shuffled_mean_auc"] for r in families])),
            "confirmed_ranked": sum(r["ranked_confirmed_cognates"] for r in families),
            "mean_confirmed_shuffled": sum(r["shuffled_mean_confirmed_cognates"] for r in families),
            "nodes_ranked": sum(r["ranked_nodes"] for r in families),
            "mean_nodes_shuffled": sum(r["shuffled_mean_nodes"] for r in families),
            "p_values": p, "Holm_p_values": dict(zip(p, holm(list(p.values()))))}


def sequence_weight_sensitivity():
    packed, _, inventory, models, *_ = setup()
    rows = []
    entries = np.array([r["entry"] for r in inventory])
    sequences = np.array([r["sequence_id"] or r["target"] for r in inventory])
    for i, m in enumerate(models):
        if m["representation"] != "ca":
            continue
        keep = entries != m["source"].split(":")[1].split("/")[0].upper()
        scores = packed["scores"][i, keep]
        unique, inverse, repeats = np.unique(sequences[keep], return_inverse=True, return_counts=True)
        weights = 1. / repeats[inverse]
        finite = np.flatnonzero(np.isfinite(scores))
        sorted_finite = finite[np.argsort(scores[finite])]
        sorted_scores = scores[sorted_finite]
        # Compare the right limits of both CDFs at every finite score jump.
        ends = (np.r_[np.flatnonzero(np.diff(sorted_scores)) + 1, len(sorted_scores)] - 1
                if len(sorted_scores) else np.array([], dtype=int))
        chain = (ends + 1) / len(scores)
        balanced = np.cumsum(weights[sorted_finite])[ends] / weights.sum()
        unknown = np.isnan(scores)
        chain_unknown = float(unknown.mean())
        sequence_unknown = float(weights[unknown].sum() / weights.sum())
        rows.append({"motif": m["motif"], "chains": len(scores), "sequences": len(unique),
                     "sup_finite_lower": float(np.max(abs(chain - balanced), initial=0.)),
                     "sup_finite_upper": float(np.max(abs(chain + chain_unknown - balanced - sequence_unknown),
                                                      initial=abs(chain_unknown - sequence_unknown))),
                     "chain_unknown_mass": chain_unknown, "sequence_unknown_mass": sequence_unknown})
    return rows


def geometry_and_rarity(v5, rows):
    kde = [r for r in read(v5 / "kde_targets.json")
           if r["representation"] == "ca" and r["group"] in {"HP", "NHP"}]
    summary = []
    for motif in dict.fromkeys(r["motif"] for r in rows):
        selected = [r for r in rows if r["motif"] == motif]
        scores = [[r["lrmsd"] for r in selected if r["group"] == g and r["status"] == "match"]
                  for g in ("HP", "NHP")]
        summary.append({"motif": motif, "finite_HP": len(scores[0]), "finite_NHP": len(scores[1]),
                        "finite_auc": auc(*scores)})
    counts = {}
    for g in ("HP", "NHP"):
        selected = [r for r in kde if r["group"] == g]
        p = np.array([r["finite_conditional_integral_0_r"] for r in selected
                      if r["finite_conditional_integral_0_r"] is not None])
        counts[g] = {"total": len(selected), "statuses": dict(Counter(r["status"] for r in selected)),
                     "kde_evaluable": len(p), "below_0.0001": int((p < .0001).sum()),
                     "0.0001_to_0.01": int(((p >= .0001) & (p <= .01)).sum()),
                     "at_most_0.01": int((p <= .01).sum()), "above_0.10": int((p > .10).sum())}
    return summary, counts, kde


def rarity_plot(rows, output):
    fig, ax = plt.subplots(figsize=(7.4, 3.65), layout="constrained")
    motifs = list(dict.fromkeys(r["motif"] for r in rows))
    floor = 1e-8
    ax.axhspan(1e-4, .01, color="#d1e7e6", alpha=.7, linewidth=0)
    ax.axhline(.1, color="#526673", linestyle="--", linewidth=1)
    for g, color, marker, offset, label in (
            ("NHP", "#647789", ".", -.14, "Other family"),
            ("HP", "#c75318", "D", .14, "Homolog")):
        for i, motif in enumerate(motifs):
            scores = [r["finite_conditional_integral_0_r"] for r in rows
                      if r["motif"] == motif and r["group"] == g
                      and r["finite_conditional_integral_0_r"] is not None]
            jitter = np.linspace(-.1, .1, len(scores)) if len(scores) > 1 else np.zeros(len(scores))
            ax.scatter(i + offset + jitter, np.maximum(scores, floor), color=color, marker=marker,
                       s=15, alpha=.78, label=label if i == 0 else None)
    ax.set(yscale="log", ylim=(floor / 2, 1.25), ylabel="Finite-match KDE p value",
           xticks=range(len(motifs)), xticklabels=motifs)
    ax.tick_params(axis="x", labelrotation=40)
    ax.text(.01, .025, "Values below 10⁻⁸ shown at the display floor", transform=ax.transAxes, fontsize=7)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="lower right", frameon=False, fontsize=8)
    for suffix in (".pdf", ".png"):
        fig.savefig(output.with_suffix(suffix), dpi=220)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    work = Path(os.environ["MA_PROJECT_ROOT"])
    v5 = work / "pipeline_v5"
    rows = [json.loads(line) for line in (v5 / "evaluation_results.jsonl").read_text(encoding="utf-8").splitlines()]
    rows = [r for r in rows if r["representation"] == "ca"]
    geometry, rarity, kde = geometry_and_rarity(v5, rows)
    print("Comparing chain-equal and exact-sequence-equal reference distributions.", flush=True)
    sequences = sequence_weight_sensitivity()
    print("Comparing ET-ranked and shuffled motif orders on the original target panel.", flush=True)
    orders = summarize_orders(order_sensitivity(work, v5, rows, args.workers))
    save(v5 / "paper_followup.json", {"matched_only_geometry": geometry, "matched_only_rarity": rarity,
                                     "sequence_weighting": sequences, "rank_order": orders})
    (v5 / "figures").mkdir(exist_ok=True)
    rarity_plot(kde, v5 / "figures/PaperStyle_Rarity")


if __name__ == "__main__":
    main()
