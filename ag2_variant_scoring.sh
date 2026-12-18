#!/bin/bash
#SBATCH --account=pas2905
#SBATCH --partition=nextgen
#SBATCH --job-name=high_var_scoring_all
#SBATCH --mem=64gb
#SBATCH --time=40:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/R-%x.%j.out
#SBATCH --error=logs/R-%x.%j.err
#SBATCH --nodes=1
#SBATCH --gpus-per-node=1
#SBATCH --gpus-per-task=1

cd /users/PAS2905/coraalbers/ag/variant-effects-ag2

# load the necessary modules
module load miniconda3/24.1.2-py310

# activate the alphagenome conda environment
source activate py311

# Score variants with AlphaGenome, saving one CSV per scorer.
# Usage
# -----
#     python <script>.py OUTPUT_FOLDER SCORER_SET API_KEY VARIANTS_PARQUET

# Arguments
# ---------
# OUTPUT_FOLDER : str
#     Directory for output CSVs. Created (including parent directories) if it
#     doesn't exist.
# SCORER_SET : {1, 2, 3}
#     Which group of scorers to run:
#       1 = CHIP_HISTONE, CHIP_HISTONE_ACTIVE, CHIP_TF, CHIP_TF_ACTIVE
#       2 = DNASE_ACTIVE, METHYLATION, POLYADENYLATION, RNA_SEQ, RNA_SEQ_ACTIVE
#       3 = SC_GENE_EXPRESSION_ACTIVE, SPLICE_JUNCTIONS, SPLICE_SITES,
#           SPLICE_SITE_USAGE
# API_KEY : int
#     Zero-based index into the non-empty AG_API_KEY_<n> variables, sorted by <n>.
#     E.g., 0 = AG_API_KEY_1 if keys are numbered from 1 with none empty.
#     This is the index, not the key itself.
# VARIANTS_PARQUET : str
#     Path to a parquet file with columns: chromosome, position, ref, alt.

# Output
# ------
#     OUTPUT_FOLDER/<SCORER>.<sequence_length>.scores.csv
#     One file per scorer, where <sequence_length> is in bp (e.g., 1048576).
#     Existing files with the same name are overwritten.

# Notes
# -----
# - Gene (LMNA), 1 Mb interval, organism (human), and condition
#   (UBERON:0000948_CL:0002098) are hardcoded.
# - All variants are scored against the same LMNA-centered interval.
# - API keys are loaded from
#   /users/PAS2905/coraalbers/ag/variant-effects-ag2/.env
# - Requires internet access (AlphaGenome API and GENCODE v46 annotation).

# Example (in a bash script)
# --------------------------
#     OUT=/path/to/results
#     VARIANTS=/path/to/variants.parquet

#     for SET in 1 2 3; do
#         python score_variants.py "$OUT" "$SET" 0 "$VARIANTS"
#     done
# """

OUT=high_impact_nc_variant_scores_phred30_2
VARIANTS=high_impact_nc_variants_phred30.parquet

for SET in 1 2 3; do
    python ag2_variant_scoring_2.py "$OUT" "$SET" "$SET" "$VARIANTS"
done







