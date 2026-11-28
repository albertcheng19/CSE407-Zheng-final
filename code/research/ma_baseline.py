"""Transparent NumPy/SciPy prototype of Chen et al. (2005) MA, CA only.

Rank order is the order of motif coordinates/labels. This is a correctness
baseline, not the planned optimized C++ implementation.
"""
import heapq
import time
import numpy as np
import gemmi
from scipy.spatial import cKDTree


def read_ca(path, chain=None):
    structure = gemmi.read_structure(str(path))
    candidates = []
    for ch in structure[0]:
        if chain is not None and ch.name != chain:
            continue
        rows = []
        for res in ch:
            info = gemmi.find_tabulated_residue(res.name)
            if not info.is_amino_acid():
                continue
            atoms = [a for a in res if a.name == 'CA' and a.element.name == 'C']
            if not atoms:
                continue
            atom = sorted(atoms, key=lambda a: (-a.occ, a.altloc))[0]
            rows.append({'chain': ch.name, 'number': res.seqid.num,
                         'icode': res.seqid.icode.strip(), 'name': res.name,
                         'label': info.one_letter_code.upper(),
                         'xyz': [atom.pos.x, atom.pos.y, atom.pos.z]})
        if rows:
            candidates.append(rows)
    if not candidates:
        raise ValueError(f'No amino acid CA records: {path}, chain={chain}')
    return candidates[0]


def align(source, target):
    """Proper rotation, row-vector convention; no reflection or scaling."""
    x, y = np.asarray(source, float), np.asarray(target, float)
    xc, yc = x.mean(0), y.mean(0)
    u, _, vt = np.linalg.svd((x-xc).T @ (y-yc))
    correction = np.eye(3)
    correction[-1, -1] = np.linalg.det(u @ vt)
    rotation = u @ correction @ vt
    translation = yc - xc @ rotation
    residuals = np.linalg.norm(x @ rotation + translation - y, axis=1)
    return rotation, translation, float(np.sqrt(np.mean(residuals**2))), residuals


def search(source, allowed, target, labels, epsilon=3., k=30,
           vicinity=6., timeout=15., node_budget=100000):
    """Top-k seed triangles followed by rank-ordered DFS.

    Partial extensions check the newly added point as described in section 2.3;
    completed matches additionally enforce Criterion 2 for ALL points. Timeout
    or budget exhaustion is unresolved even if an incumbent match exists.
    """
    source, target = np.asarray(source, float), np.asarray(target, float)
    if len(source) < 3 or len(source) != len(allowed):
        raise ValueError('At least three motif points with corresponding labels required')
    if epsilon <= 0 or k < 1 or vicinity <= 0:
        raise ValueError('Positive search parameters required')
    start = time.perf_counter()
    tree = cKDTree(target)
    compatible = [{i for i, label in enumerate(labels) if label in a} for a in allowed]
    heap = []
    nodes = 0
    best = None
    exhausted = False

    def budget():
        nonlocal nodes, exhausted
        nodes += 1
        exhausted = nodes > node_budget or time.perf_counter()-start > timeout
        return exhausted

    distances = np.linalg.norm(source[:3, None] - source[None, :3], axis=2)
    for a in sorted(compatible[0]):
        if exhausted:
            break
        bs = sorted(set(tree.query_ball_point(target[a], distances[0, 1]+2*epsilon)) & compatible[1])
        cs = sorted(set(tree.query_ball_point(target[a], distances[0, 2]+2*epsilon)) & compatible[2])
        for b in bs:
            if exhausted:
                break
            if a == b or abs(np.linalg.norm(target[a]-target[b])-distances[0, 1]) > 2*epsilon:
                continue
            for c in cs:
                if budget():
                    break
                if c in (a, b):
                    continue
                if abs(np.linalg.norm(target[a]-target[c])-distances[0, 2]) > 2*epsilon:
                    continue
                if abs(np.linalg.norm(target[b]-target[c])-distances[1, 2]) > 2*epsilon:
                    continue
                ids = (a, b, c)
                _, _, rmsd, errors = align(source[:3], target[list(ids)])
                if np.all(errors < epsilon):
                    entry = (-rmsd, tuple(-i for i in ids), ids)
                    if len(heap) < k:
                        heapq.heappush(heap, entry)
                    elif entry > heap[0]:
                        heapq.heapreplace(heap, entry)
    seeds = sorted(heap, key=lambda x: (-x[0], x[2]))
    if not exhausted:
        stack = [entry[2] for entry in reversed(seeds)]
        while stack:
            if budget():
                break
            ids = stack.pop()
            r, t, rmsd, errors = align(source[:len(ids)], target[list(ids)])
            if len(ids) == len(source):
                candidate = (rmsd, ids)
                if np.all(errors < epsilon) and (best is None or candidate < best):
                    best = candidate
                continue
            pos = source[len(ids)] @ r + t
            choices = sorted((set(tree.query_ball_point(pos, vicinity)) & compatible[len(ids)]) - set(ids))
            for j in reversed(choices):
                ext = ids + (j,)
                _, _, _, err = align(source[:len(ext)], target[list(ext)])
                if err[-1] < epsilon:
                    stack.append(ext)
    return {'status': 'unresolved' if exhausted else ('match' if best else 'no_match'),
            'lrmsd': best[0] if best else None, 'indices': list(best[1]) if best else None,
            'seconds': time.perf_counter()-start, 'nodes': nodes, 'seeds': len(seeds)}
