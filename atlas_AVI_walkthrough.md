# Walkthrough: AlphaGenome Atlas Variant & Raw Track Scoring from BED Regions in `atlas.ipynb`

## Changes Made

Updated [atlas.ipynb](file:///Users/coraalbers/Documents/lancaster_lab/variant-effects-ag2/atlas.ipynb) with a complete pipeline tailored for cluster execution:

1. **Imports & Multi-Key Setup (`Cell 1`)**:
   - Imports `from alphagenome.atlas import atlas`, `anndata`, `ThreadPoolExecutor`, and standard scientific libraries.
   - Loads `AG_API_KEY_1..N` (or `ALPHAGENOME_API_KEY`) from `.env` / `~/.env`.

2. **Configuration & Client Pool Initialization (`Cell 2`)**:
   - Sets `BED_FILE_PATH = 'regions.bed'`, `OUTPUT_PARQUET_PATH = 'atlas_bed_variant_scores.parquet'`, and `TRACK_METADATA_PARQUET_PATH = 'atlas_track_metadata.parquet'`.
   - Configures `TARGET_GENE_SYMBOL = 'LMNA'` (`TARGET_GENE_ENSEMBL_PREFIX = 'ENSG00000160789'`) for gene-level scorer filtering.
   - Creates a pool of `atlas.create(key)` clients across `API_KEYS` and dynamically discovers all registered experimental track scorers via `primary_client.scorer_metadata()`.

3. **Track Metadata Catalog Export (`Cell 3`)**:
   - Extracts track index, column prefix (`<SCORER>__t<NNNN>`), track name, biosample name/type, ontology CURIE, strand, transcription factor, and histone mark across all experimental scorers and saves them to `atlas_track_metadata.parquet`.

4. **Standard 3-Column BED Loader & 1 Mb Gene-Centered Window Filter (`Cell 4`)**:
   - Implements `load_bed_regions(bed_path)` to parse standard 3-column tab-separated BED files (`chrom`, `start`, `end` in 0-based half-open `[start, end)` coordinates, matching `genome.Interval`), skipping comment/track lines and normalizing chromosome prefixes (`chr1`, etc.).
   - Implements `get_gene_centered_window(...)` and `filter_bed_regions_to_gene_window(...)` using GENCODE v46 annotations (`gene_annotation.get_gene_interval(gtf_df, gene_symbol='LMNA').resize(dna_client.SEQUENCE_LENGTH_1MB)`) to filter BED regions to those within the 1 Mb window centered on `LMNA` (`chr1:155587038-156635614`).

5. **AVI, 18-Modality Feature Importance, & `LMNA`-Filtered Raw Track Extraction (`Cell 5`)**:
   - Queries `AVI_SCORE` (`avi_phred`, `avi_raw`, `avi_quantile`, `top_percentile`) and `AVI_SCORE_FEATURE_IMPORTANCE` (`top_modality`, `top_feature_importance`, and all 18 `fi_<MODALITY>` columns).
   - Pulls raw track-level scores across all experimental scorers:
     - For **non-gene-level scorers** (e.g., `ATAC`, `DNASE`, `CHIP_TF`, `CHIP_HISTONE`, `CAGE`, `PROCAP`, `POLYADENYLATION`, `CONTACT_MAPS`, `SPLICE_SITES`, `SPLICE_SITE_USAGE`), pulls all track scores `<SCORER>__t<NNNN>`.
     - For **gene-level scorers** (where `adata.obs` contains gene metadata, e.g., `RNA_SEQ`, `SPLICE_JUNCTIONS`), filters `adata.obs` rows exclusively to **`LMNA`** (`gene_name == 'LMNA'` or `gene_id` starting with `'ENSG00000160789'`).
   - Automatically chunks BED regions larger than `1,000 bp` and distributes any per-variant track queries across `atlas_clients` in parallel using `ThreadPoolExecutor`.

6. **Batch Execution, Iterative Checkpointing, & Auto-Resume (`Cell 6`)**:
   - Runs `score_all_bed_regions(bed_df, resume=True, save_every_chunk=True)` across all regions in the BED file.
   - If `atlas_bed_variant_scores.parquet` already exists on disk when starting, it automatically loads the existing Parquet file, identifies all previously scored `(region_str, position)` intervals, skips already-completed regions and chunks, and resumes from the exact next pending chunk.
   - Atomically saves progress to `atlas_bed_variant_scores.parquet` (writing to `atlas_bed_variant_scores.parquet.tmp` and replacing via `os.replace`) after each chunk so job timeouts or interruptions never corrupt the Parquet file.

---

## Validation Results

- **Notebook Structure & Syntax**: Verified that [atlas.ipynb](file:///Users/coraalbers/Documents/lancaster_lab/variant-effects-ag2/atlas.ipynb) conforms to `nbformat v4` JSON and all 6 code cells pass Python `ast.parse` validation.
- **BED Coordinate Loader**: Tested `load_bed_regions` on a 3-column BED file to confirm 0-based half-open `[start, end)` interval parsing and `chr` normalization.
