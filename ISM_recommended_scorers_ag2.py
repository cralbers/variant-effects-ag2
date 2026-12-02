# %%
import os
import csv
import time
import traceback
import threading
import multiprocessing
import queue
import requests
import numpy as np
from pathlib import Path
from dotenv import load_dotenv
import sys

load_dotenv(dotenv_path=Path(__file__).parent / ".env")


GENE_STRAND = "+"
GENE_NAME   = "LMNA"
CHROM       = "chr1"
# LMNA_INTERVAL = genome.Interval('chr1', 156_082_572, 156_140_081)
# ism_total_interval = LMNA_INTERVAL.resize(1MB)
# ism start and end -> start and end of 1 MB interval resized around center of LMNA gene
ISM_START = int(sys.argv[1])
ISM_END = int(sys.argv[2])
CHUNK_BP        = 500   # bp per score_ism_variants() call
SEQ_LENGTH      = 1_048_576 #model input/context window
CALL_TIMEOUT_S  = 1000
MAX_WORKERS     = 16    # parallelism on AG's end. internal score_ism_variants concurrency per call
TISSUE_ONTOLOGY = "UBERON:0000948_CL:0002098"  # LV
SCORED_COL = "scored"
SCORES_CSV = str(Path(__file__).parent / f"lmna_noncoding_ag2/lmna_ism_{ISM_START}_{ISM_END}_{SEQ_LENGTH}_ag2_filt_tracks.csv")
# Dynamically picks up every non-empty AG_API_KEY_<N> env var present, in
# numeric order -- add or remove keys in .env and the worker count follows,
API_KEYS = [v for _, v in sorted(
    ((k, os.environ[k].strip()) for k in os.environ
     if k.startswith("AG_API_KEY_") and k.removeprefix("AG_API_KEY_").isdigit()),
    key=lambda kv: int(kv[0].removeprefix("AG_API_KEY_")),
) if v]

# Keep-list matches variant_scoring_osc_v3.ipynb filt_vars_df (after LV ontology).
EXPORTED_OUTPUT_TYPES = (
    "ATAC",
    "CAGE",
    "CHIP_TF",
    "CHIP_HISTONE",
    "RNA_SEQ",
    "DNASE",
    "SPLICE_SITES",
    "SPLICE_SITE_USAGE",
    "SPLICE_JUNCTIONS",
)
GENE_TRACK_OUTPUT_TYPES = frozenset({
    "RNA_SEQ", "SPLICE_SITES", "SPLICE_SITE_USAGE",
})
BASE_FIELDS = ("position", "ref", "alt", SCORED_COL)


# %%
# Note: To add a scorer/modality, EXPORTED_OUTPUT_TYPES and extract_scores()
# will need updating. Only the nine notebook-exported modalities are requested.

def _build_scorers():
    from alphagenome.models.v2 import variant_scorers

    exported = set(EXPORTED_OUTPUT_TYPES)
    scorers = []
    for key, scorer in variant_scorers.RECOMMENDED_VARIANT_SCORERS.items():
        if key in exported:
            scorers.append((key, key, scorer))
    return scorers


# %%
def fetch_reference_sequence(chrom_bare: str, start_1based: int, end_1based: int) -> str:
    url = (f"https://rest.ensembl.org/sequence/region/human/"
           f"{chrom_bare}:{start_1based}-{end_1based}")
    r = requests.get(url, headers={"Content-Type": "application/json"}, timeout=30)
    r.raise_for_status()
    return r.json()["seq"].upper()

def build_all_variant_rows(ref_seq: str, start_1based: int, score_cols: list) -> list:
    blank_scores = {c: "" for c in score_cols}
    return [
        {"position": start_1based + i, "ref": ref, "alt": alt,
         SCORED_COL: "", **blank_scores}
        for i, ref in enumerate(ref_seq)
        for alt in ([b for b in "ACGT" if b != ref] if ref in "ACGT" else list("ACGT"))
    ]

def _as_bool_mask(mask, n: int) -> np.ndarray:
    if hasattr(mask, "to_numpy"):
        mask = mask.to_numpy()
    elif hasattr(mask, "values"):
        mask = mask.values
    return np.asarray(mask, dtype=bool).reshape(n)

def _meta_cell(frame, i: int, col: str, default: str = "") -> str:
    if frame is None or getattr(frame, "empty", True) or col not in frame.columns:
        return default
    val = frame.iloc[i][col]
    if val is None:
        return default
    try:
        if val != val:  # NaN
            return default
    except (TypeError, ValueError):
        pass
    return str(val)

def _col_mask(var, output_type_name: str, n_cols: int) -> np.ndarray:
    """Track (column) filters matching filt_vars_df in variant_scoring_osc_v3."""
    if output_type_name == "SPLICE_SITES":
        return np.ones(n_cols, dtype=bool)

    mask = np.ones(n_cols, dtype=bool)
    if "biosample_curie" in var.columns:
        mask &= _as_bool_mask(var["biosample_curie"] == TISSUE_ONTOLOGY, n_cols)

    if output_type_name in ("RNA_SEQ", "SPLICE_SITE_USAGE"):
        if "Assay title" in var.columns:
            mask &= _as_bool_mask(var["Assay title"] == "total RNA-seq", n_cols)
    if output_type_name == "RNA_SEQ" and "strand" in var.columns:
        mask &= _as_bool_mask(var["strand"] == "+", n_cols)
    return mask

def _row_mask(obs, output_type_name: str, n_rows: int) -> np.ndarray:
    """Gene (row) filters matching filt_vars_df in variant_scoring_osc_v3."""
    if output_type_name in ("RNA_SEQ", "SPLICE_SITE_USAGE"):
        if obs is not None and not getattr(obs, "empty", True) and "gene_name" in obs.columns:
            return _as_bool_mask(obs["gene_name"] == GENE_NAME, n_rows)
        return np.zeros(n_rows, dtype=bool)
    return np.ones(n_rows, dtype=bool)

def _score_col_name(output_type_name: str, obs, var, i: int, j: int) -> str:
    track_name = _meta_cell(var, j, "name")
    strand = _meta_cell(var, j, "strand")
    if output_type_name == "SPLICE_JUNCTIONS":
        gene = _meta_cell(obs, i, "gene_name")
        jstart = _meta_cell(obs, i, "junction_Start")
        jend = _meta_cell(obs, i, "junction_End")
        return f"{output_type_name}|{gene}|{jstart}-{jend}|{track_name}"
    if output_type_name in GENE_TRACK_OUTPUT_TYPES:
        gene = _meta_cell(obs, i, "gene_name")
        return f"{output_type_name}|{gene}|{track_name}|{strand}"
    return f"{output_type_name}|{track_name}|{strand}"

def extract_scores(adata, output_type_name: str) -> dict:
    """One CSV column per remaining AnnData cell (no max-|score| collapse).

    Keep-rules match variant_scoring_osc_v3.ipynb filt_vars_df after LV
    ontology filtering. Non-finite values are omitted.
    """
    if output_type_name not in EXPORTED_OUTPUT_TYPES:
        return {}
    X = np.asarray(adata.X)
    if X.size == 0:
        return {}
    n_rows, n_cols = X.shape
    var, obs = adata.var, adata.obs
    col_mask = _col_mask(var, output_type_name, n_cols)
    row_mask = _row_mask(obs, output_type_name, n_rows)
    if not col_mask.any() or not row_mask.any():
        return {}

    scores = {}
    for i in np.flatnonzero(row_mask):
        for j in np.flatnonzero(col_mask):
            val = float(X[i, j])
            if not np.isfinite(val):
                continue
            scores[_score_col_name(output_type_name, obs, var, int(i), int(j))] = val
    return scores

def run_one_piece(api_key, chunk_start, chunk_end, out_queue):
    from alphagenome.data import genome
    from alphagenome.models.v2 import dna_client

    scorers = _build_scorers()
    model = dna_client.create(api_key)
    ism_interval = genome.Interval(CHROM, chunk_start, chunk_end)
    LMNA_INTERVAL = genome.Interval('chr1', 156_082_572, 156_140_081)
    seq_interval = LMNA_INTERVAL.resize(dna_client.SEQUENCE_LENGTH_1MB)

    print(f"  [worker] start {CHROM}:{chunk_start}-{chunk_end}  "
          f"ism={ism_interval}  seq={seq_interval}  "
          f"n_scorers={len(scorers)}", flush=True)

    t0 = time.time()
    try:
        result = model.score_ism_variants(
            interval=seq_interval,
            ism_interval=ism_interval,
            condition=TISSUE_ONTOLOGY,
            variant_scorers=[s for _, _, s in scorers],
            organism=dna_client.Organism.HOMO_SAPIENS,
            progress_bar=False,
            max_workers=MAX_WORKERS,
        )
        partial = {}
        for variant_scores in result:
            v = variant_scores[0].uns["variant"]
            key = (v.position, v.reference_bases, v.alternate_bases)
            row = {}
            for (_col_name, ot_name, _scorer), adata in zip(scorers, variant_scores):
                row.update(extract_scores(adata, ot_name))
            partial[key] = row
        elapsed = time.time() - t0
        print(f"  [worker] ok {CHROM}:{chunk_start}-{chunk_end}  "
              f"{len(partial)} variants  {elapsed:.1f}s", flush=True)
        out_queue.put({"status": "ok", "elapsed": elapsed, "partial": partial})
    except Exception as e:
        tb = traceback.format_exc()
        print(f"  [worker] ERROR {CHROM}:{chunk_start}-{chunk_end}:\n{tb}", flush=True)
        out_queue.put({
            "status": "error",
            "elapsed": time.time() - t0,
            "partial": {},
            "error": f"{type(e).__name__}: {e}",
            "traceback": tb,
        })

def key_dispatcher(worker_id, api_key, my_chunks, rows_by_position,
                    lock, write_csv_fn, counters, score_cols, rows_list):
    ctx = multiprocessing.get_context("spawn")

    for chunk_start, chunk_end in my_chunks:
        print(f"  [key {worker_id}] starting {CHROM}:{chunk_start}-{chunk_end} "
              f"(waiting up to {CALL_TIMEOUT_S}s)...", flush=True)
        out_queue = ctx.Queue()
        p = ctx.Process(target=run_one_piece,
                         args=(api_key, chunk_start, chunk_end, out_queue),
                         daemon=True)
        p.start()
        try:
            result = out_queue.get(timeout=CALL_TIMEOUT_S)
        except queue.Empty:
            result = {"status": "timeout", "elapsed": CALL_TIMEOUT_S, "partial": {}}
        p.join(timeout=5)
        if p.is_alive():
            p.terminate()

        ok = result["status"] == "ok"
        with lock:
            if ok:
                known = set(score_cols)
                new_cols = []
                for (pos, ref, alt), row in result["partial"].items():
                    for r in rows_by_position.get(pos, []):
                        if r["ref"] == ref and r["alt"] == alt:
                            r.update(row)
                            r[SCORED_COL] = "1"
                            for k in row:
                                if k not in known and k not in BASE_FIELDS:
                                    score_cols.append(k)
                                    known.add(k)
                                    new_cols.append(k)
                for k in new_cols:
                    for r in rows_list:
                        r.setdefault(k, "")
                write_csv_fn()
            counters["ok" if ok else "failed"] += 1
            done = counters["ok"] + counters["failed"]

        status = result["status"]
        if status == "ok":
            status_msg = f"ok  {result['elapsed']:.1f}s"
        elif status == "timeout":
            status_msg = f"TIMEOUT after {CALL_TIMEOUT_S}s"
        else:
            err = result.get("error", "unknown error")
            status_msg = f"ERROR -- {err}"
            tb = result.get("traceback")
            if tb:
                print(f"  [key {worker_id}] traceback for "
                      f"{CHROM}:{chunk_start}-{chunk_end}:\n{tb}", flush=True)
        print(f"  [key {worker_id}] {CHROM}:{chunk_start}-{chunk_end}  "
              f"{status_msg}  ({done}/{counters['total']})", flush=True)

def _write_csv(rows_list, score_cols):
    tmp = SCORES_CSV + ".tmp"
    fieldnames = list(BASE_FIELDS) + score_cols
    with open(tmp, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows_list)
    os.replace(tmp, SCORES_CSV)

def main() -> None:
    scorers = _build_scorers()
    exported_keys = [k for k, _, _ in scorers]
    score_cols = []

    print("=" * 60, flush=True)
    print("ISM debug config:", flush=True)
    print(f"  API_KEYS         = {len(API_KEYS)}", flush=True)
    print(f"  CHROM / ISM      = {CHROM}:{ISM_START}-{ISM_END}", flush=True)
    print(f"  CHUNK_BP         = {CHUNK_BP}", flush=True)
    print(f"  SEQ_LENGTH       = {SEQ_LENGTH}", flush=True)
    print(f"  CALL_TIMEOUT_S   = {CALL_TIMEOUT_S}", flush=True)
    print(f"  MAX_WORKERS      = {MAX_WORKERS}", flush=True)
    print(f"  TISSUE_ONTOLOGY  = {TISSUE_ONTOLOGY}", flush=True)
    print(f"  SCORES_CSV       = {SCORES_CSV}", flush=True)
    print(f"  exported scorers ({len(exported_keys)}): {exported_keys}", flush=True)
    print("=" * 60, flush=True)

    if not Path(SCORES_CSV).exists():
        print(f"Fetching reference sequence ({CHROM}:{ISM_START+1}-{ISM_END})...",
              flush=True)
        ref_seq = fetch_reference_sequence(CHROM.replace("chr", ""), ISM_START + 1, ISM_END)
        rows_list = build_all_variant_rows(ref_seq, ISM_START + 1, score_cols)
        _write_csv(rows_list, score_cols)
        print(f"Pre-initialised {SCORES_CSV} with {len(rows_list):,} rows "
              f"({len(ref_seq):,} positions x 3 alts).", flush=True)
    else:
        with open(SCORES_CSV, newline="") as f:
            reader = csv.DictReader(f)
            fieldnames = reader.fieldnames or []
            if "position" not in fieldnames or "ref" not in fieldnames or "alt" not in fieldnames:
                raise SystemExit(
                    f"{SCORES_CSV} is missing position/ref/alt -- delete it to start fresh."
                )
            score_cols = [c for c in fieldnames if c not in BASE_FIELDS]
            rows_list = [{**r, "position": int(r["position"])} for r in reader]
            for r in rows_list:
                r.setdefault(SCORED_COL, "")
        print(f"Loaded existing {SCORES_CSV} ({len(rows_list):,} rows, "
              f"{len(score_cols)} track columns).", flush=True)

    rows_by_position: dict = {}
    for r in rows_list:
        rows_by_position.setdefault(r["position"], []).append(r)

    def chunk_is_done(cs, ce):
        return all(
            bool(r.get(SCORED_COL))
            for pos in range(cs + 1, ce + 1)
            for r in rows_by_position.get(pos, [])
        )

    chunks = [(p, min(p + CHUNK_BP, ISM_END)) for p in range(ISM_START, ISM_END, CHUNK_BP)]
    todo = [c for c in chunks if not chunk_is_done(*c)]
    print(f"{len(chunks)} chunks total | {len(chunks) - len(todo)} already done | "
          f"{len(todo)} to run\n", flush=True)
    if not todo:
        print("All chunks complete.", flush=True)
        return

    lock = threading.Lock()
    write_csv_fn = lambda: _write_csv(rows_list, score_cols)
    key_chunks = {i: todo[i::len(API_KEYS)] for i in range(len(API_KEYS))}
    counters = {"ok": 0, "failed": 0, "total": len(todo)}

    print(f"Launching {len(API_KEYS)} key-dispatchers over {len(todo)} chunks "
          f"({CHUNK_BP} bp each)...", flush=True)
    for i in range(len(API_KEYS)):
        print(f"  key {i + 1}: {len(key_chunks[i])} chunks", flush=True)
    print(flush=True)
    run_start = time.time()

    threads = [
        threading.Thread(
            target=key_dispatcher,
            args=(i + 1, key, key_chunks[i], rows_by_position, lock, write_csv_fn,
                  counters, score_cols, rows_list),
            daemon=True,
        )
        for i, key in enumerate(API_KEYS)
    ]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    elapsed_min = (time.time() - run_start) / 60
    print(flush=True)
    print("=" * 60, flush=True)
    print(f"Finished in {elapsed_min:.1f} min | {counters['ok']} chunks ok | "
          f"{counters['failed']} chunks left blank", flush=True)
    print("Re-run the script to retry the blank cells." if counters["failed"]
          else "All chunks complete.", flush=True)

if __name__ == "__main__":
    main()
