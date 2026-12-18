#!/usr/bin/env python
# coding: utf-8

"""Score high-impact variants with AlphaGenome 2.

Improvements over ag2_variant_scoring.py:
- Retries transient gRPC errors (DEADLINE_EXCEEDED, UNAVAILABLE,
  RESOURCE_EXHAUSTED, INTERNAL) with exponential backoff + jitter.
- Sets an explicit client timeout (default 120s) on dna_client.create().
- Batches all scorers in SCORER_SET into a single score_variant() RPC per
  variant (cutting RPC count by 4-5x) while still saving one CSV per scorer.
- Checkpoints progress incrementally so interrupted runs can resume without
  re-scoring completed variants, and logs permanently failed variants.
"""

from datetime import datetime
from pathlib import Path
import os
import random
import sys
import time

import grpc
import pandas as pd
from dotenv import load_dotenv
from tqdm import tqdm

from alphagenome.data import gene_annotation
from alphagenome.data import genome
from alphagenome.models.v2 import dna_client
from alphagenome.models.v2 import variant_scorers


BOLD = "\033[1m"
RESET = "\033[0m"

CLIENT_TIMEOUT_S = 360
MAX_RETRIES = 5
RETRY_BASE_DELAY_S = 5.0
CHECKPOINT_EVERY = 10

RETRYABLE_GRPC_CODES = {
    grpc.StatusCode.DEADLINE_EXCEEDED,
    grpc.StatusCode.UNAVAILABLE,
    grpc.StatusCode.RESOURCE_EXHAUSTED,
    grpc.StatusCode.INTERNAL,
}


def lastrun():
    print()
    print(f"{BOLD}last run:{RESET}", datetime.now().strftime("%Y-%m-%d %H:%M:%S"), flush=True)


def call_with_retry(fn, *args, max_retries=MAX_RETRIES, base_delay=RETRY_BASE_DELAY_S, **kwargs):
    """Call an AlphaGenome RPC function with exponential backoff on transient gRPC errors."""
    for attempt in range(max_retries):
        try:
            return fn(*args, **kwargs)
        except grpc.RpcError as e:
            code = e.code() if hasattr(e, "code") else None
            if code not in RETRYABLE_GRPC_CODES or attempt == max_retries - 1:
                raise
            delay = base_delay * (2 ** attempt) + random.uniform(0.0, 2.0)
            print(
                f"  [retry] {code.name} on attempt {attempt + 1}/{max_retries}; "
                f"retrying in {delay:.1f}s...",
                flush=True,
            )
            time.sleep(delay)


def load_completed_keys(checkpoint_path: Path) -> set[tuple[str, int, str, str]]:
    """Load already-scored (chromosome, position, ref, alt) keys from checkpoint file."""
    if not checkpoint_path.exists():
        return set()
    completed = set()
    with checkpoint_path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            chrom, pos, ref, alt = line.split("\t")
            completed.add((chrom, int(pos), ref, alt))
    return completed


def append_completed_keys(checkpoint_path: Path, keys: list[tuple[str, int, str, str]]) -> None:
    if not keys:
        return
    with checkpoint_path.open("a", encoding="utf-8") as f:
        for chrom, pos, ref, alt in keys:
            f.write(f"{chrom}\t{pos}\t{ref}\t{alt}\n")


def append_failed_variant(
    failed_path: Path, key: tuple[str, int, str, str], error_msg: str
) -> None:
    write_header = not failed_path.exists() or failed_path.stat().st_size == 0
    chrom, pos, ref, alt = key
    safe_err = error_msg.replace("\t", " ").replace("\n", " ")
    with failed_path.open("a", encoding="utf-8") as f:
        if write_header:
            f.write("chromosome\tposition\tref\talt\terror\n")
        f.write(f"{chrom}\t{pos}\t{ref}\t{alt}\t{safe_err}\n")


def flush_scorer_buffers(
    scorer_buffers: dict[str, list[pd.DataFrame]],
    output_folder: Path,
    sequence_length: int,
    scorer_columns: dict[str, list[str]],
) -> None:
    """Append buffered tidy DataFrames to each scorer's CSV and clear buffers."""
    for scorer_name, frames in scorer_buffers.items():
        if not frames:
            continue
        batch_df = pd.concat(frames, ignore_index=True)
        csv_path = output_folder / f"{scorer_name}.{sequence_length}.scores.csv"
        file_exists = csv_path.exists() and csv_path.stat().st_size > 0

        if file_exists:
            if scorer_name not in scorer_columns:
                scorer_columns[scorer_name] = list(pd.read_csv(csv_path, nrows=0).columns)
            cols = scorer_columns[scorer_name]
            batch_df = batch_df.reindex(columns=cols)
            batch_df.to_csv(csv_path, mode="a", header=False, index=False)
        else:
            scorer_columns[scorer_name] = list(batch_df.columns)
            batch_df.to_csv(csv_path, mode="w", header=True, index=False)

        frames.clear()


def main() -> None:
    if len(sys.argv) < 5:
        raise SystemExit(
            "Usage: python ag2_variant_scoring_2.py "
            "OUTPUT_FOLDER SCORER_SET API_KEY VARIANTS_PARQUET"
        )

    output_folder = Path(sys.argv[1])
    output_folder.mkdir(parents=True, exist_ok=True)

    scorer_set = str(sys.argv[2])
    api_key_idx = int(sys.argv[3])
    variants_parquet = str(sys.argv[4])

    print(f"Output folder: {output_folder}", flush=True)
    print(f"Scorer set: {scorer_set}", flush=True)
    print(f"API key index: {api_key_idx}", flush=True)

    pd.set_option("display.max_rows", None)
    pd.set_option("display.max_columns", None)

    env_path = Path(__file__).resolve().parent / ".env"
    load_dotenv(dotenv_path=env_path)
    api_keys = [
        v
        for _, v in sorted(
            (
                (k, os.environ[k].strip())
                for k in os.environ
                if k.startswith("AG_API_KEY_")
                and k.removeprefix("AG_API_KEY_").isdigit()
            ),
            key=lambda kv: int(kv[0].removeprefix("AG_API_KEY_")),
        )
        if v
    ]
    if api_key_idx < 0 or api_key_idx >= len(api_keys):
        raise IndexError(
            f"API_KEY index {api_key_idx} out of range (found {len(api_keys)} keys in {env_path})."
        )

    dna_model = dna_client.create(api_keys[api_key_idx], timeout=CLIENT_TIMEOUT_S)
    print(f"DNA model initialized (timeout={CLIENT_TIMEOUT_S}s)", flush=True)
    lastrun()

    gtf = pd.read_feather(
        "https://storage.googleapis.com/alphagenome/reference/gencode/"
        "hg38/gencode.v46.annotation.gtf.gz.feather"
    )

    target_condition = "UBERON:0000948_CL:0002098"
    gene_symbol = "LMNA"

    organism_name = "human"
    organism_map = {
        "human": dna_client.Organism.HOMO_SAPIENS,
        "mouse": dna_client.Organism.MUS_MUSCULUS,
    }
    organism = organism_map[organism_name]

    sequence_length_label = "1MB"
    sequence_length = dna_client.SUPPORTED_SEQUENCE_LENGTHS[
        f"SEQUENCE_LENGTH_{sequence_length_label}"
    ]

    conditions = call_with_retry(dna_model.supported_conditions, organism)
    print(f"{BOLD}target condition: {RESET}")
    print(
        conditions.set_index("condition")
        .loc[[target_condition]][["biosample_type", "biosample_name"]],
        flush=True,
    )
    print()

    gene_interval = gene_annotation.get_gene_interval(gtf, gene_symbol=gene_symbol)
    interval = gene_interval.resize(sequence_length)
    print(f"{BOLD}interval:{RESET} {interval}", flush=True)
    lastrun()

    required_columns = ["chromosome", "position", "ref", "alt"]
    df = pd.read_parquet(variants_parquet, columns=required_columns)
    for column in required_columns:
        if column not in df.columns:
            raise ValueError(f"Variants file is missing required column: {column}.")
    print(f"{BOLD}Number of variants:{RESET} {len(df)}", flush=True)

    all_scorers = variant_scorers.RECOMMENDED_VARIANT_SCORERS
    scorers_dict ={'1': ['ATAC', 'ATAC_ACTIVE', 'CAGE', 'CAGE_ACTIVE', 'CHIP_HISTONE', 'CHIP_HISTONE_ACTIVE', 'CHIP_TF', 'CHIP_TF_ACTIVE',  ],
                '2': ['CONTACT_MAPS', 'DNASE', 'DNASE_ACTIVE', 'METHYLATION', 'POLYADENYLATION', 'RNA_SEQ', 'RNA_SEQ_ACTIVE', ],
                '3': ['SC_ATAC', 'SC_ATAC_ACTIVE', 'SC_GENE_EXPRESSION', 'SC_GENE_EXPRESSION_ACTIVE', 'SPLICE_JUNCTIONS', 'SPLICE_SITES', 'SPLICE_SITE_USAGE'], 
               } # 'SC_GENE_EXPRESSION_DENOISED', 
    if scorer_set not in scorers_dict:
        raise ValueError(f"Invalid SCORER_SET {scorer_set!r}; expected one of {list(scorers_dict)}.")

    scorer_titles = scorers_dict[scorer_set]
    selected_scorers = [all_scorers[name] for name in scorer_titles]

    print("\nALL SCORERS TO BE USED (batched per variant):")
    for name in scorer_titles:
        print(f"{name:<30}: {all_scorers[name]}")
    lastrun()

    checkpoint_path = output_folder / f".checkpoint_set{scorer_set}.{sequence_length}.tsv"
    failed_path = output_folder / f"failed_variants_set{scorer_set}.{sequence_length}.tsv"

    completed_keys = load_completed_keys(checkpoint_path)
    if completed_keys:
        print(f"Resuming: skipping {len(completed_keys)} already-scored variants.", flush=True)

    scorer_buffers: dict[str, list[pd.DataFrame]] = {name: [] for name in scorer_titles}
    scorer_columns: dict[str, list[str]] = {}
    pending_keys: list[tuple[str, int, str, str]] = []
    n_scored = 0
    n_failed = 0

    for row in tqdm(df.itertuples(index=False), total=len(df)):
        key = (str(row.chromosome), int(row.position), str(row.ref), str(row.alt))
        if key in completed_keys:
            continue

        variant = genome.Variant(
            chromosome=key[0],
            position=key[1],
            reference_bases=key[2],
            alternate_bases=key[3],
        )

        try:
            variant_scores = call_with_retry(
                dna_model.score_variant,
                interval=interval,
                variant=variant,
                variant_scorers=selected_scorers,
                organism=organism,
                condition=target_condition,
            )
        except Exception as e:
            n_failed += 1
            print(f"  [error] Failed variant {key}: {type(e).__name__}: {e}", flush=True)
            append_failed_variant(failed_path, key, f"{type(e).__name__}: {e}")
            continue

        for scorer_name, scorer_adata in zip(scorer_titles, variant_scores):
            tidy_df = variant_scorers.tidy_scores([scorer_adata])
            if tidy_df is not None and not tidy_df.empty:
                scorer_buffers[scorer_name].append(tidy_df)

        pending_keys.append(key)
        completed_keys.add(key)
        n_scored += 1

        if len(pending_keys) >= CHECKPOINT_EVERY:
            flush_scorer_buffers(scorer_buffers, output_folder, sequence_length, scorer_columns)
            append_completed_keys(checkpoint_path, pending_keys)
            pending_keys.clear()

    # Flush any remaining buffered variants.
    flush_scorer_buffers(scorer_buffers, output_folder, sequence_length, scorer_columns)
    append_completed_keys(checkpoint_path, pending_keys)
    pending_keys.clear()

    lastrun()
    print(f"Finished: {n_scored} newly scored, {n_failed} failed.", flush=True)
    if n_failed:
        print(f"Failed variants logged to: {failed_path}", flush=True)


if __name__ == "__main__":
    main()
