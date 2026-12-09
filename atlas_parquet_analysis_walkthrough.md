# Walkthrough: AlphaGenome Atlas Parquet Analysis (`atlas_parquet_analysis.ipynb`)

## Summary of Changes
Populated [atlas_parquet_analysis.ipynb](file:///Users/coraalbers/Documents/lancaster_lab/variant-effects-ag2/atlas_parquet_analysis.ipynb) with an 8-section, 22-cell analysis pipeline tailored to the two Parquet outputs produced by [atlas.ipynb](file:///Users/coraalbers/Documents/lancaster_lab/variant-effects-ag2/atlas.ipynb):
- `atlas_bed_variant_scores.parquet` (or chunked Parquet files matching `atlas_bed_variant_scores*.parquet`)
- `atlas_track_metadata.parquet`

### Key Analysis Modules Included

1. **Flexible Parquet Discovery & PyArrow Schema Inspection** ([atlas_parquet_analysis.ipynb](file:///Users/coraalbers/Documents/lancaster_lab/variant-effects-ag2/atlas_parquet_analysis.ipynb#L32-L246))
   - Resolves either a single `atlas_bed_variant_scores.parquet` file, a directory of Parquet shards, or a glob pattern (`ATLAS_VARIANT_PARQUET` / `ATLAS_VARIANT_PARQUET_GLOB`).
   - Uses `pyarrow.dataset` and `pyarrow.parquet` to inspect the ~4,232+ columns without loading the full wide matrix into RAM at once, partitioning columns into `region_cols`, `variant_cols`, `avi_cols`, 18 `fi_*` modality columns, `LMNA` gene-level track columns (`__LMNA` and `__LMNA_<j_start>_<j_end>`), and non-gene track columns (`<SCORER>__t<0000>`).

2. **Track Metadata Catalog Join (`atlas_track_metadata.parquet`)** ([atlas_parquet_analysis.ipynb](file:///Users/coraalbers/Documents/lancaster_lab/variant-effects-ag2/atlas_parquet_analysis.ipynb#L247-L315))
   - Parses every track column in the variant Parquet schema and joins it to `atlas_track_metadata.parquet` on `column_prefix`, `scorer`, and `track_index`.
   - Flags Heart/Cardiac tracks matching `UBERON:0000948`, `UBERON:0002084`, `CL:0000746`, `CL:0002098`, and cardiac biosample keywords.

3. **AVI Score Distributions & 18-Modality Feature Importance Profiling** ([atlas_parquet_analysis.ipynb](file:///Users/coraalbers/Documents/lancaster_lab/variant-effects-ag2/atlas_parquet_analysis.ipynb#L316-L497))
   - Loads only the lightweight core columns (`region_*`, `variant`, `avi_*`, `fi_*`) into `core_df` and summarizes variants across standard AlphaGenome AVI Phred calibration tiers (`<10`, `10-15`, `15-20`, `20-30`, `30-40`, `>=40`).
   - Renders a 3-panel figure (`analysis_outputs/avi_distributions_and_modalities.png`) and an 18-modality SHAP attribution heatmap across the top 35 highest-Phred variants (`analysis_outputs/top_variants_18modality_heatmap.png`).

4. **GENCODE v46 `LMNA` Structural Annotation & 1 Mb Genomic Landscape** ([atlas_parquet_analysis.ipynb](file:///Users/coraalbers/Documents/lancaster_lab/variant-effects-ag2/atlas_parquet_analysis.ipynb#L498-L725))
   - Loads GENCODE v46 annotations for `LMNA` (`ENSG00000160789`) from the local feather cache (`~/.cache/alphagenome/gencode.v46.annotation.gtf.gz.feather`) or GCS fallback.
   - Vectorizes distance calculations from each variant to the `LMNA` TSS (`dist_to_tss_bp`), nearest MANE Select exon (`dist_to_nearest_exon_bp`, `nearest_exon_number`), and nearest canonical splice boundary (`dist_to_splice_site_bp`), classifying variants into `LMNA Promoter [-2kb, +500bp]`, `Splice Site Proximal (<=20bp)`, `LMNA Exonic`, `LMNA Intronic`, `Proximal Flanking (<=10kb)`, and `Distal Intergenic / Enhancer (>10kb)`.
   - Plots the 1 Mb `LMNA` locus Manhattan/track view with the MANE Select exon model overlaid (`analysis_outputs/lmna_1mb_locus_avi_landscape.png`).

5. **AlphaGenome Atlas Deep-Links & BED Region Hotspot Ranking** ([atlas_parquet_analysis.ipynb](file:///Users/coraalbers/Documents/lancaster_lab/variant-effects-ag2/atlas_parquet_analysis.ipynb#L726-L884))
   - Implements `build_atlas_variant_url` (`m=variant`) and `build_atlas_locus_url` (`m=locus`, converting 0-based half-open BED intervals to 1-based closed coordinates) adhering to the multi-modality `f=` filter rules.
   - Exports and displays clickable HTML tables for the Top 25 prioritized variants (`analysis_outputs/top_avi_variants_annotated.csv`) and Top 20 BED regulatory hotspot intervals (`analysis_outputs/bed_region_hotspot_summary.csv`).

6. **`LMNA` Gene-Level Expression & Splicing Co-Plot (`RNA_SEQ` & `SPLICE_JUNCTIONS`)** ([atlas_parquet_analysis.ipynb](file:///Users/coraalbers/Documents/lancaster_lab/variant-effects-ag2/atlas_parquet_analysis.ipynb#L885-L1012))
   - Selectively loads `RNA_SEQ__t*__LMNA`, `SPLICE_JUNCTIONS__t*__LMNA_<start>_<end>`, `SPLICE_SITES`, and `SPLICE_SITE_USAGE` tracks.
   - Co-plots continuous `LMNA` RNA-seq expression shifts alongside `LMNA` splice junction and splice site disruptions across the locus (`analysis_outputs/lmna_rnaseq_and_splicing_coplot.png`), and ranks individual `LMNA` splice junctions by peak variant perturbation.

7. **Heart & Cardiac Tissue-Specific Track Analysis & Single-Variant Profiler** ([atlas_parquet_analysis.ipynb](file:///Users/coraalbers/Documents/lancaster_lab/variant-effects-ag2/atlas_parquet_analysis.ipynb#L1013-L1190))
   - Selectively projects all cardiac track columns across scorers, computes per-scorer cardiac peak magnitudes (`cardiac_max_abs_<SCORER>`), identifies the top driving cardiac biosample/TF/histone mark for each variant (`analysis_outputs/lmna_cardiac_top_variants.csv`), and provides `profile_single_variant_tracks(variant_str)` to inspect and plot the top 25 raw track effects for any single variant.

---

## Verification
- **AST Syntax & JSON Schema Validation**: Verified all 22 cells (8 Markdown, 14 Code) in [atlas_parquet_analysis.ipynb](file:///Users/coraalbers/Documents/lancaster_lab/variant-effects-ag2/atlas_parquet_analysis.ipynb) parse cleanly via Python `ast.parse` and valid `nbformat` v4.5 JSON.
