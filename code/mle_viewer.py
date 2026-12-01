"""Export the measured MLE product transfers as a standalone WebGL viewer."""
import argparse
import ast
import csv
import json
from pathlib import Path

import numpy as np

from mle_validation import ROOT, fit, parse_panel


# Heavy-atom topology from the wwPDB Chemical Component Dictionary for MUC.
MUC_BONDS = (
    ("C1", "C2"), ("C1", "O1"), ("C1", "O2"), ("C2", "C3"), ("C3", "C4"),
    ("C3", "O3"), ("C4", "C5"), ("C5", "C6"), ("C6", "O3"), ("C6", "O6"),
)


def export_viewer(output):
    folder = ROOT / "data/biological_validation/mle"
    panel = json.loads((folder / "panel.json").read_text(encoding="utf-8"))
    chains = {f"{c.entry}/{c.chain}": c for c in parse_panel(folder, panel)}
    with (output / "mle_comparisons.csv").open(encoding="utf-8", newline="") as handle:
        records = list(csv.DictReader(handle))
    oxygen = panel["product_atoms"].index(panel["carbonyl_oxygen"])
    cases = []
    for row in records:
        if row["target_role"] != "product_test" or row["exact"] != "True":
            continue
        source, target = (chains[row[role]] for role in ("source", "target"))
        rep = row["representation"]
        mapped = [target.residues.index(number) for number in ast.literal_eval(row["matched_site"])]
        x, y = getattr(source, rep)[source.site], getattr(target, rep)[mapped]
        rotation, translation, score, _ = fit(x, y)
        moved = source.product @ rotation + translation
        error = np.linalg.norm(moved[oxygen] - target.product[oxygen])
        if not np.allclose([score, error], [float(row[k]) for k in ("site_lrmsd_A", "carbonyl_error_A")],
                           atol=1e-8, rtol=0):
            raise ValueError(f"Viewer geometry disagrees with the MLE results: {row['target']}")

        ligands = np.vstack((target.product, moved))
        origin = ligands.mean(axis=0)
        local = np.min(np.linalg.norm(target.ca[:, None, :] - ligands[None, :, :], axis=2), axis=1) <= 9
        trace = [(a, b) for i, (a, b) in enumerate(zip(target.ca[:-1], target.ca[1:]))
                 if local[i] and local[i + 1] and 2.8 <= np.linalg.norm(a - b) <= 4.25]
        def coordinates(values):
            return (np.asarray(values, dtype=float) - origin).round(5).tolist() if len(values) else []

        cases.append({
            "source": row["source"], "target": row["target"], "representation": rep,
            "mechanisms": [source.mechanism, target.mechanism], "score": round(float(score), 5),
            "error": round(float(error), 5), "observed": coordinates(target.product),
            "transferred": coordinates(moved), "sourceSite": coordinates(x @ rotation + translation),
            "targetSite": coordinates(y), "trace": coordinates(trace),
        })

    if not cases:
        raise ValueError("The MLE results contain no exact product transfers to display")
    data = {"cases": cases, "oxygen": oxygen,
            "bonds": [[panel["product_atoms"].index(atom) for atom in names] for names in MUC_BONDS]}
    template = Path(__file__).with_name("mle_viewer_template.html").read_text(encoding="utf-8")
    (output / "mle_viewer.html").write_text(
        template.replace("__MLE_SCENES__", json.dumps(data, separators=(",", ":"))), encoding="utf-8")
    print(f"WebGL MLE viewer: {len(cases)} verified product transfers", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "outputs/biological-validation",
                        help="Directory containing mle_comparisons.csv and receiving mle_viewer.html")
    export_viewer(parser.parse_args().output)
