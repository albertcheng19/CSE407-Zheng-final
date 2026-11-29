"""Evaluate three predictors of the LDH/MDH substrate-efficiency ratio."""
import argparse
import csv
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

from Bio.Align import PairwiseAligner, substitution_matrices
import gemmi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import binomtest

from mle_validation import atom


ROOT = Path(__file__).resolve().parents[1]
METHODS = ("Sequence", "Cα core", "Cα + pocket")
SIDECHAIN = {
    "A": "CB", "E": "CB CG CD OE1 OE2", "G": "CA", "I": "CB CG1 CG2 CD1",
    "M": "CB CG SD CE", "Q": "CB CG CD OE1 NE2", "R": "CB CG CD NE CZ NH1 NH2",
    "V": "CB CG1 CG2",
}


def aligner():
    model = PairwiseAligner()
    model.substitution_matrix = substitution_matrices.load("BLOSUM62")
    model.open_gap_score = -10
    model.extend_gap_score = -.5
    return model


def paired_positions(model, a, b):
    indices = model.align(a, b)[0].indices
    paired = indices[:, np.all(indices >= 0, axis=0)]
    return paired


def sequence_metrics(model, a, b):
    i, j = paired_positions(model, a, b)
    return sum(a[x] == b[y] for x, y in zip(i, j)) / len(i), len(i) / max(len(a), len(b))


def read_entry(folder, entry, spec, sequence, mapped, pocket_size):
    file = folder / f"{entry}.cif.gz"
    if sha256(file.read_bytes()).hexdigest() != spec["sha256"]:
        raise ValueError(f"Coordinate checksum mismatch: {file}")
    start, end = spec["uniprot_ends_missing"]
    stop = len(sequence) - end
    expected = sequence[start:stop]
    structures = []
    metadata = []
    structure = gemmi.read_structure(str(file))
    for chain in structure[0]:
        poly = chain.get_polymer()
        if not poly:
            continue
        # Derive coordinates from entity-relative numbering and validate the
        # entire deposited polymer, including structurally unresolved sites.
        structure_seq = gemmi.one_letter_code(structure.get_entity_of(poly).full_sequence)
        if structure_seq != expected:
            raise ValueError(f"PDB and UniProt sequence disagreement: {entry}/{chain.name}")
        by_number = {r.label_seq + start - 1: r for r in poly if r.label_seq is not None}
        mapped_residues = [by_number.get(i) for i in mapped]
        row = {"chain": chain.name, "author_site": [str(r.seqid) if r is not None else None
                                                   for r in mapped_residues]}
        metadata.append(row)
        if any(r is None for r in mapped_residues):
            row["status"] = "unresolved residue"
            continue
        core = [atom(r, "CA") for r in mapped_residues[:-pocket_size]]
        pockets = [[atom(r, a) for a in SIDECHAIN[sequence[i]].split()]
                   for i, r in zip(mapped[-pocket_size:], mapped_residues[-pocket_size:])]
        if any(p is None for p in core) or any(p is None for atoms in pockets for p in atoms):
            row["status"] = "missing atom"
            continue
        row["status"] = "complete"
        structures.append((np.asarray(core), np.asarray([np.mean(a, axis=0) for a in pockets])))
    if not structures:
        raise ValueError(f"No complete chain in {entry}")
    return structures, metadata


def load_data(folder, panel, alignment):
    accessions = {p["accession"] for p in panel["proteins"]}
    sequences = {a: "".join((folder / f"{a}.fasta").read_text().splitlines()[1:]) for a in accessions}
    data = {}
    reference = sequences[panel["sequence_reference"]]
    positions = panel["core_positions"] + panel["pocket_positions"]
    size = len(panel["pocket_positions"])
    for protein in panel["proteins"]:
        seq = sequences[protein["accession"]]
        mapping = dict(zip(*paired_positions(alignment, reference, seq)))
        mapped = [mapping[i-1] for i in positions]
        info = {**protein, "sequence": seq, "pocket_labels": [seq[i] for i in mapped[-size:]], "geometries": {}}
        for entry in [protein["primary"]] + ([protein["alternative"]] if "alternative" in protein else []):
            geometry, metadata = read_entry(folder, entry, panel["entries"][entry], seq, mapped, size)
            info["geometries"][entry] = (geometry, metadata)
        data[protein["id"]] = info
    return data


def core_and_pocket(a, b):
    core_a, pocket_a = a
    core_b, pocket_b = b
    center_a, center_b = core_a.mean(axis=0), core_b.mean(axis=0)
    u, _, vt = np.linalg.svd((core_a-center_a).T @ (core_b-center_b))
    rotation = u @ np.diag([1, 1, np.linalg.det(u @ vt)]) @ vt
    resolved = []
    for x, y in [(core_a, core_b), (pocket_a, pocket_b)]:
        errors = (x-center_a) @ rotation + center_b - y
        resolved.append(np.sqrt(np.mean(np.sum(errors**2, axis=1))))
    return resolved


def distances(data, alignment, entries):
    ids = list(data)
    matrices = {m: np.zeros((len(ids), len(ids))) for m in METHODS}
    pairs = []
    for i, j in combinations(range(len(ids)), 2):
        a, b = data[ids[i]], data[ids[j]]
        identity, coverage = sequence_metrics(alignment, a["sequence"], b["sequence"])
        variants = product(a["geometries"][entries[ids[i]]][0], b["geometries"][entries[ids[j]]][0])
        core, pocket = np.median([core_and_pocket(x, y) for x, y in variants], axis=0)
        chemistry = float(np.mean(np.asarray(a["pocket_labels"]) != b["pocket_labels"]))
        # Fixed scales in the combined distance. A geometry change of 1 Å
        # in the core or 2 Å in the pocket has the weight of a full label change.
        for name, value in zip(METHODS, (1-identity, core, (core + pocket/2 + chemistry)/3)):
            matrices[name][i,j] = matrices[name][j,i] = value
        pairs.append({"a": ids[i], "b": ids[j], "identity": identity, "coverage": coverage,
                      "core_lrmsd_A": float(core), "pocket_error_after_core_fit_A": float(pocket),
                      "pocket_label_mismatch": chemistry})
    return matrices, pairs


def groups(ids, pairs, identity, coverage):
    by = {key: {key} for key in ids}
    for row in pairs:
        a, b = row["a"], row["b"]
        if a in by and b in by and row["identity"] >= identity and row["coverage"] >= coverage:
            merged = by[a] | by[b]
            for k in merged:
                by[k] = merged
    return [tuple(sorted(g)) for g in sorted({tuple(sorted(v)) for v in by.values()})]


def predict(matrix, query, training, outcomes):
    # Equal prior weight per sequence cluster. Kernel bandwidth is estimated
    # only from between-cluster distances in the training fold.
    distances = [matrix[i,j] for a,b in combinations(training, 2) for i in a for j in b if matrix[i,j] > 0]
    bandwidth = float(np.median(distances)) if distances else 1.
    nearest = min(matrix[query, i] for cluster in training for i in cluster)
    weights, weighted = [], []
    for cluster in training:
        w = np.exp(-(matrix[query, cluster]-nearest) / bandwidth)
        weights.append(w.mean())
        weighted.append(np.mean(w * outcomes[cluster]))
    return float(sum(weighted) / sum(weights))


def validate(data, matrices, pairs, panel, identity):
    ids = list(data)
    quantitative = [p for p in ids if data[p]["efficiency"] is not None]
    clusters = groups(quantitative, pairs, identity, panel["cluster_coverage"])
    cluster_indices = [[ids.index(i) for i in cluster] for cluster in clusters]
    y = np.full(len(ids), np.nan)
    for ident in quantitative:
        ratios = data[ident]["efficiency"]
        y[ids.index(ident)] = np.log10(ratios["pyruvate"] / ratios["oxaloacetate"])
    rows = []
    for c, cluster in enumerate(clusters):
        training = [g for j,g in enumerate(cluster_indices) if j != c]
        for ident in cluster:
            i = ids.index(ident)
            values = {name: predict(matrix,i,training,y) for name,matrix in matrices.items()}
            rows.append({"id": ident, "cluster": c+1, "observed": y[i],
                         "Training mean": float(np.mean([y[g].mean() for g in training])), **values})
    losses = {m: np.array([np.mean([abs(r[m]-r["observed"]) for r in rows if r["id"] in g]) for g in clusters])
              for m in (*METHODS, "Training mean")}
    tests = []
    for comparator in METHODS[:2]:
        difference = losses[METHODS[2]] - losses[comparator]
        nonzero = difference[~np.isclose(difference,0)]
        p = binomtest(np.count_nonzero(nonzero < 0),len(nonzero)).pvalue if len(nonzero) else 1.
        tests.append({"comparator": comparator, "delta_mae": float(difference.mean()), "p": p,
                      "nonzero_clusters": len(nonzero)})
    running = 0.
    for offset, test in enumerate(sorted(tests, key=lambda t:t["p"])):
        running = max(running,min(1.,(len(tests)-offset)*test["p"]))
        test["holm_p"] = running
    direction_controls = {}
    for i, ident in enumerate(ids):
        if ident not in quantitative:
            direction_controls[ident] = {m: predict(matrix,i,cluster_indices,y) for m,matrix in matrices.items()}
    return {"clusters": clusters, "rows": rows, "cluster_mae": {m:float(v.mean()) for m,v in losses.items()},
            "tests": tests, "direction_controls": direction_controls,
            "observed_balanced": [r["id"] for r in rows if abs(r["observed"]) <= panel["balanced_log10_window"]],
            "predicted_balanced": {m:[r["id"] for r in rows if abs(r[m]) <= panel["balanced_log10_window"]]
                                   for m in METHODS}}


def plot(report, data, output, window):
    rows = {r["id"]:r for r in report["rows"]}
    ordered = sorted(rows, key=lambda k: rows[k]["observed"])
    x = np.arange(len(rows))
    fig, ax = plt.subplots(figsize=(7.1,3.4),layout="constrained")
    ax.axhspan(-window,window,color="#dceae2",label="Within 5-fold")
    for method, color, offset, mark in [
        ("observed","#172b42",-.27,"D"),(METHODS[0],"#527895",-.09,"o"),
        (METHODS[1],"#178375",.09,"s"),(METHODS[2],"#b14928",.27,"^"),
    ]:
        y = [rows[i][method] for i in ordered]
        ax.scatter(x+offset,y,color=color,marker=mark,s=48, label="Measured" if method=="observed" else method,zorder=3)
    ax.set(xticks=x,xticklabels=[data[i]["name"] for i in ordered],
           ylabel="log₁₀(pyruvate / oxaloacetate efficiency)")
    ax.tick_params(axis="x",labelsize=8)
    ax.grid(axis="y",alpha=.20)
    ax.spines[["right","top"]].set_visible(False)
    ax.legend(frameon=False, ncols=3, fontsize=8, loc="lower center",bbox_to_anchor=(.61,.04))
    for suffix in (".png",".pdf"):
        fig.savefig(output / f"ldh_specificity{suffix}",dpi=240)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=ROOT/"outputs/biological-validation")
    args = parser.parse_args()
    folder = ROOT/"data/biological_validation/ldh_mdh"
    panel = json.loads((folder/"panel.json").read_text())
    alignment = aligner()
    data = load_data(folder,panel,alignment)
    entries = {i:d["primary"] for i,d in data.items()}
    matrices, pairs = distances(data,alignment,entries)
    primary = validate(data,matrices,pairs,panel,panel["primary_cluster_identity"])
    sensitive = validate(data,matrices,pairs,panel,panel["sensitivity_cluster_identity"])
    states = {}
    for ident, protein in data.items():
        if "alternative" in protein:
            changed = entries | {ident:protein["alternative"]}
            state_matrices,_ = distances(data,alignment,changed)
            states[ident] = validate(data,state_matrices,pairs,panel,panel["primary_cluster_identity"])
    metadata = {k:{p:list(g[1]) for p,g in v["geometries"].items()} for k,v in data.items()}
    out = args.output
    out.mkdir(parents=True,exist_ok=True)
    (out/"ldh_specificity.json").write_text(json.dumps({"primary": primary, "identity_70_percent": sensitive,
        "alternative_structures": states, "pairwise": pairs, "chains": metadata},indent=2,allow_nan=False),encoding="utf-8")
    with (out/"ldh_predictions.csv").open("w",newline="",encoding="utf-8") as handle:
        writer = csv.DictWriter(handle,fieldnames=list(primary["rows"][0]))
        writer.writeheader()
        writer.writerows(primary["rows"])
    plot(primary,data,out,panel["balanced_log10_window"])
    print("LDH/MDH:",len(primary["rows"]),"quantitative proteins in",len(primary["clusters"]),"sequence clusters")


if __name__ == "__main__":
    main()
