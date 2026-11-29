"""Test whether a match of five MLE catalytic residues transfers product geometry."""
import argparse
import csv
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
import sys

import gemmi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent / "research"))
from fast_ma import fit
from v5_fast_planar import search_fast


ROOT = Path(__file__).resolve().parents[1]
REPRESENTATIONS = ("ca", "functional")
FUNCTIONAL_ATOMS = {"K": ("NZ",), "D": ("OD1", "OD2"), "E": ("OE1", "OE2")}


@dataclass
class ChainData:
    entry: str
    chain: str
    enzyme: str
    mechanism: str
    role: str
    labels: list
    residues: list
    ca: np.ndarray
    functional: np.ndarray
    site: list
    product: np.ndarray | None
    contact: np.ndarray | None


def atom(residue, name):
    # Use the highest-occupancy deposited atom, breaking ties by altloc.
    candidates = [a for a in residue if a.name == name and a.occ > 0]
    if not candidates:
        return None
    selected = min(candidates, key=lambda a: (-a.occ, a.altloc))
    return np.array(selected.pos.tolist(), dtype=float)


def parse_panel(folder, panel):
    chains = []
    for entry, spec in panel["structures"].items():
        file = folder / f"{entry}.cif.gz"
        if sha256(file.read_bytes()).hexdigest() != spec["sha256"]:
            raise ValueError(f"Coordinate checksum mismatch: {file}")
        structure = gemmi.read_structure(str(file))
        enzyme = panel["enzymes"][spec["enzyme"]]
        for name in spec["chains"]:
            chain = structure[0][name]
            labels, residues, ca, functional = [], [], [], []
            by_number = {}
            for r in chain.get_polymer():
                position = atom(r, "CA")
                if position is None:
                    continue
                label = gemmi.find_tabulated_residue(r.name).one_letter_code.upper() or "X"
                if r.seqid.icode == " ":
                    by_number[r.seqid.num] = len(residues)
                labels.append(label)
                residues.append(str(r.seqid))
                ca.append(position)
                points = [atom(r, a) for a in FUNCTIONAL_ATOMS.get(label, ("CA",))]
                functional.append(np.mean(points, axis=0) if all(p is not None for p in points)
                                  else np.full(3, np.nan))
            site = [by_number[n] for n in enzyme["residues"]]
            if [labels[i] for i in site] != panel["site_labels"]:
                raise ValueError(f"Unexpected mapped catalytic labels in {entry}/{name}")
            if not np.isfinite(np.asarray(functional)[site]).all():
                raise ValueError(f"Incomplete curated site in {entry}/{name}")
            products = [r for r in chain if r.name == "MUC"]
            expected_product = spec["role"] in {"source", "product_test"}
            if len(products) != int(expected_product):
                raise ValueError(f"Unexpected MUC count in {entry}/{name}")
            product = None
            contact = None
            if products:
                positions = [atom(products[0], a) for a in panel["product_atoms"]]
                contact_residue, contact_atom = enzyme["carbonyl_contact"]
                contacts = [r for r in chain.get_polymer()
                            if r.seqid.num == contact_residue and r.seqid.icode == " "]
                contact = atom(contacts[0], contact_atom) if len(contacts) == 1 else None
                if any(p is None for p in positions) or contact is None:
                    raise ValueError(f"Incomplete product or contact atom in {entry}/{name}")
                product = np.asarray(positions)
            chains.append(ChainData(entry, name, spec["enzyme"], enzyme["mechanism"], spec["role"],
                                    labels, residues, np.asarray(ca), np.asarray(functional),
                                    site, product, contact))
    return chains


def product_metrics(moved, target, carbonyl):
    if target.role != "product_test":
        return {}
    errors = np.linalg.norm(moved - target.product, axis=1)
    return {
        "carbonyl_error_A": float(errors[carbonyl]),
        "product_rmsd_A": float(np.sqrt(np.mean(errors ** 2))),
        "observed_contact_A": float(np.linalg.norm(target.contact - target.product[carbonyl])),
        "transferred_contact_A": float(np.linalg.norm(target.contact - moved[carbonyl])),
    }


def compare(source, target, rep, carbonyl):
    x = getattr(source, rep)[source.site]
    y = getattr(target, rep)
    # Filter incomplete functional atom groups and map search indices back to
    # the unrestricted chain. Only labels and protein coordinates enter MA.
    eligible = np.flatnonzero(np.isfinite(y).all(axis=1))
    allowed = [[source.labels[i]] for i in source.site]
    labels = [target.labels[i] for i in eligible]
    match = search_fast(x, allowed, y[eligible], labels)
    if match["status"] == "unresolved":
        match = search_fast(x, allowed, y[eligible], labels, timeout=30, node_budget=2_000_000)
    reference_r, reference_t, reference_score, _ = fit(x, y[target.site])
    row = {
        "source": f"{source.entry}/{source.chain}", "target": f"{target.entry}/{target.chain}",
        "source_enzyme": source.enzyme, "target_enzyme": target.enzyme, "target_role": target.role,
        "same_mechanism": source.mechanism == target.mechanism, "representation": rep,
        "status": match["status"], "site_lrmsd_A": None, "matched_site": [], "exact": None,
        "expected_site": [target.residues[i] for i in target.site],
        "curated_site_lrmsd_A": float(reference_score),
        **{f"curated_{k}": v for k, v in product_metrics(
            source.product @ reference_r + reference_t, target, carbonyl).items()},
    }
    if match["status"] == "match":
        mapped = eligible[match["indices"]].tolist()
        rotation, translation, score, _ = fit(x, y[mapped])
        row.update(site_lrmsd_A=float(score), matched_site=[target.residues[i] for i in mapped],
                   exact=mapped == target.site,
                   **product_metrics(source.product @ rotation + translation, target, carbonyl))
    return row


def plot(rows, output):
    fig, axes = plt.subplots(1, 2, figsize=(8.3, 3.5), layout="constrained", sharex=True, sharey=True)
    for ax, rep, title in zip(axes, REPRESENTATIONS, ("Cα", "Functional centers")):
        for same, label, color in [(True, "Same enzyme, different crystal", "#168076"),
                                   (False, "Different enzyme and mechanism", "#b24d25")]:
            pairs = [r for r in rows if r["representation"] == rep
                     and r["same_mechanism"] == same and "carbonyl_error_A" in r]
            for enzyme, marker in [("Pf5", "o"), ("Ms", "^")]:
                group = [r for r in pairs if r["target_enzyme"] == enzyme]
                ax.scatter([r["site_lrmsd_A"] for r in group], [r["carbonyl_error_A"] for r in group],
                           color=color, marker=marker, alpha=.8, s=42, label=label if enzyme == "Pf5" else None)
        ax.set(xlabel="Matched residue LRMSD (Å)", title=title, xlim=(0, .5))
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(alpha=.17)
    axes[0].set_ylabel("Transferred product carbonyl O error (Å)")
    axes[1].legend(loc="center left", frameon=False, fontsize=8)
    fig.text(.5, .01, "Circles: 3FJ4 target chains. Triangles: 3DG7 target chains.",
             ha="center", fontsize=8)
    fig.get_layout_engine().set(rect=(0, .05, 1, .95))
    for suffix in (".pdf", ".png"):
        fig.savefig(output / f"mle_product_transfer{suffix}", dpi=260)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "outputs/biological-validation")
    args = parser.parse_args()
    folder = ROOT / "data/biological_validation/mle"
    panel = json.loads((folder / "panel.json").read_text(encoding="utf-8"))
    chains = parse_panel(folder, panel)
    sources = [chain for chain in chains if chain.role == "source"]
    carbonyl = panel["product_atoms"].index(panel["carbonyl_oxygen"])
    # Compile the search and fit kernels before imposing production timeouts.
    warm = sources[0]
    x = warm.ca[warm.site]
    search_fast(x, [[warm.labels[i]] for i in warm.site], x,
                [warm.labels[i] for i in warm.site], timeout=300)
    fit(x, x)
    rows = [compare(source, target, rep, carbonyl)
            for source in sources for target in chains if target.entry != source.entry
            for rep in REPRESENTATIONS]
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "mle_comparisons.csv").open("w", newline="", encoding="utf-8") as file:
        columns = list(dict.fromkeys(k for row in rows for k in row))
        writer = csv.DictWriter(file, columns)
        writer.writeheader()
        writer.writerows(rows)
    plot(rows, args.output)
    print(f"MLE pilot: {len(rows)} searches on {len(chains)} chains from {len(panel['structures'])} PDB entries")


if __name__ == "__main__":
    main()
