#!/usr/bin/env python3
"""Build a non-redundant, high-quality subset of the PDB, legacy .pdb format only.

Usage: python3 build_pdb_subset.py OUT_DIR [--res 2.0] [--rfree 0.25] [--identity 30] [--workers 8]

Steps
1. Ask the RCSB Search API for protein entities from X-ray entries that pass the
   resolution / R-free filters, grouped by sequence identity; keep one
   representative (best resolution) per cluster.
2. Download each entry as {id}.pdb.gz. Entries that have no legacy .pdb file
   (very large structures, mmCIF-only) return 404 and are skipped and logged.
"""
import argparse, gzip, json, math, os, random, shutil, sys, threading, time, urllib.request, urllib.error, urllib.parse, zlib
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
FILES = "https://files.rcsb.org/download/{}.pdb.gz"
BUDGET_LOCK = threading.Lock()


def terminal(attr, op, val):
    return {"type": "terminal", "service": "text",
            "parameters": {"attribute": attr, "operator": op, "value": val}}


def query_ids(res, rfree, identity, out=None):
    q = {
        "query": {"type": "group", "logical_operator": "and", "nodes": [
            terminal("exptl.method", "exact_match", "X-RAY DIFFRACTION"),
            terminal("rcsb_entry_info.resolution_combined", "less_or_equal", res),
            terminal("refine.ls_R_factor_R_free", "less_or_equal", rfree),
            terminal("entity_poly.rcsb_entity_polymer_type", "exact_match", "Protein"),
        ]},
        "return_type": "polymer_entity",
        "request_options": {
            "return_all_hits": True,
            "group_by": {
                "aggregation_method": "sequence_identity",
                "similarity_cutoff": identity,
                "ranking_criteria_type": {
                    "sort_by": "rcsb_entry_info.resolution_combined",
                    "direction": "asc"},
            },
            "group_by_return_type": "representatives",
        },
    }
    # Both GET and POST are supported by RCSB; GET also works through proxies
    # that close connections for API POST requests.
    req = urllib.request.Request(SEARCH + "?" + urllib.parse.urlencode(
        {"json": json.dumps(q, separators=(",", ":"))}))
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                data = json.load(r) if r.status != 204 else {"result_set": []}
            break
        except urllib.error.HTTPError as e:
            detail = e.read().decode(errors="replace")
            if e.code not in (429, 500, 502, 503, 504) or attempt == 2:
                raise RuntimeError(f"Search HTTP {e.code}: {detail}") from e
            time.sleep(5 * (attempt + 1))
        except (OSError, TimeoutError):
            if attempt == 2:
                raise
            time.sleep(5 * (attempt + 1))
    if "result_set" not in data:
        raise RuntimeError(f"Search response has no result_set: {list(data)}")
    if out is not None:
        for name, value in (("search_query.json", q), ("search_response.json", data)):
            (Path(out) / name).write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
        (Path(out) / "selected_entities.txt").write_text(
            "".join(h["identifier"] + "\n" for h in data["result_set"]), encoding="utf-8")
    ids = {h["identifier"].split("_")[0] for h in data["result_set"]}
    return sorted(ids)


def valid_pdb(path):
    """Read through the gzip trailer (CRC/length) and require PDB atom records."""
    try:
        has_atoms = False
        with gzip.open(path, "rb") as f:
            for line in f:
                if line.startswith(b"ATOM  "):
                    has_atoms = True
        return has_atoms
    except (OSError, EOFError, zlib.error):
        return False


def fetch(args):
    pid, out, budget = args
    dst = os.path.join(out, pid + ".pdb.gz")
    tmp = dst + ".part"
    if os.path.exists(dst):
        if valid_pdb(dst):
            return pid, "cached", ""
        with BUDGET_LOCK:
            budget["used"] -= os.path.getsize(dst)
        print(f"Replacing incomplete file: {pid}", file=sys.stderr, flush=True)
    error = ""
    for attempt in range(3):
        try:
            with urllib.request.urlopen(FILES.format(pid), timeout=60) as r, open(tmp, "wb") as f:
                shutil.copyfileobj(r, f, length=1024 * 1024)
            if not valid_pdb(tmp):
                raise ValueError("Downloaded file is incomplete or has no PDB ATOM records")
            size = os.path.getsize(tmp)
            with BUDGET_LOCK:
                if budget["used"] + size > budget["limit"]:
                    os.remove(tmp)
                    return pid, "size_limit", ""
                os.replace(tmp, dst)
                budget["used"] += size
            return pid, "ok", ""
        except urllib.error.HTTPError as e:
            error = f"HTTP {e.code}: {e.reason}"
            if e.code == 404:
                return pid, "no_pdb_format", error
        except Exception as e:
            error = f"{type(e).__name__}: {e}"
        finally:
            if os.path.exists(tmp):
                os.remove(tmp)
        if attempt < 2:
            time.sleep(2 * (attempt + 1))
    return pid, "failed", error


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--res", type=float, default=2.0)
    ap.add_argument("--rfree", type=float, default=0.25)
    ap.add_argument("--identity", type=int, default=30, choices=[30, 50, 70, 90, 95, 100])
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--max-gb", type=float, default=10.0, help="stop downloading once this much is on disk")
    ap.add_argument("--seed", type=int, default=0, help="shuffle seed, so a size cap gives an unbiased sample")
    ap.add_argument("--reuse-selection", action="store_true", help="reuse the saved query result after checking filters")
    a = ap.parse_args()
    if a.workers < 1 or not math.isfinite(a.max_gb) or a.max_gb <= 0:
        ap.error("--workers and --max-gb must be positive")
    os.makedirs(a.out, exist_ok=True)

    if a.reuse_selection:
        saved = json.loads((Path(a.out) / "search_query.json").read_text(encoding="utf-8"))
        nodes = saved["query"]["nodes"]
        if (nodes[1]["parameters"]["value"] != a.res
                or nodes[2]["parameters"]["value"] != a.rfree
                or saved["request_options"]["group_by"]["similarity_cutoff"] != a.identity):
            ap.error("saved selection does not match requested filters")
        response = json.loads((Path(a.out) / "search_response.json").read_text(encoding="utf-8"))
        ids = sorted({h["identifier"].split("_")[0] for h in response["result_set"]})
    else:
        print("Querying RCSB Search API...", file=sys.stderr, flush=True)
        ids = query_ids(a.res, a.rfree, a.identity, a.out)
    print(f"{len(ids)} representative entries selected", file=sys.stderr, flush=True)
    with open(os.path.join(a.out, "selected_ids.txt"), "w") as f:
        f.write("\n".join(ids) + "\n")

    random.Random(a.seed).shuffle(ids)
    limit = a.max_gb * 1e9
    used = sum(os.path.getsize(os.path.join(a.out, f)) for f in os.listdir(a.out) if f.endswith(".pdb.gz"))
    budget = {"used": used, "limit": limit}
    status = {}
    batch = a.workers * 8
    counts = Counter()
    started = time.time()
    summary_path = Path(a.out) / "run_summary.json"
    def summary(state):
        payload = {"state": state, "pid": os.getpid(), "selected_entries": len(ids),
                   "processed": len(status), "counts": dict(counts), "bytes_on_disk": budget["used"],
                   "max_bytes": limit, "elapsed_seconds": round(time.time() - started, 1),
                   "resolution": a.res, "rfree": a.rfree, "identity": a.identity, "seed": a.seed}
        tmp = summary_path.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        os.replace(tmp, summary_path)
    summary("running")
    with ThreadPoolExecutor(a.workers) as ex, open(os.path.join(a.out, "download_log.tsv"), "a", buffering=1) as log:
        for i in range(0, len(ids), batch):
            if budget["used"] >= limit or counts["size_limit"]:
                print(f"size cap reached ({budget['used']/1e9:.2f} GB) after {len(status)} entries", file=sys.stderr, flush=True)
                break
            chunk = ids[i:i + batch]
            for pid, st, error in ex.map(fetch, [(c, a.out, budget) for c in chunk]):
                status[pid] = st
                counts[st] += 1
                log.write(f"{pid}\t{st}\t{error.replace(chr(9), ' ').replace(chr(10), ' ')}\n")
                if st == "failed":
                    print(f"Failed {pid}: {error}", file=sys.stderr, flush=True)
            summary("running")
            print(f"Progress {len(status)}/{len(ids)} | {budget['used']/1e6:.1f} MB | {dict(counts)}", file=sys.stderr, flush=True)
    summary("size_cap" if counts["size_limit"] or budget["used"] >= limit else "complete")
    print(f"total on disk: {budget['used']/1e9:.3f} GB", file=sys.stderr, flush=True)
    print(counts, file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
