#!/bin/bash
#SBATCH --account=pas2905
#SBATCH --partition=nextgen
#SBATCH --job-name=lmna_ism_noncoding
#SBATCH --mem=128gb
#SBATCH --time=30:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/R-%x.%j.out
#SBATCH --error=logs/R-%x.%j.err


cd /users/PAS2905/coraalbers/ag/variant-effects-ag2

# load the necessary modules
ml miniconda3/24.1.2-py310 cuda/12.9.1

# activate the alphagenome conda environment
source activate py311

BED_FILE='/users/PAS2905/coraalbers/ag/ag_data/noncoding_LMNA_1Mb.bed'

while IFS=$'\t' read -r chrom start end rest; do
    # Skip track/browser comments and column-header rows (e.g. chrom/start/end)
    [[ "$chrom" =~ ^(track|browser|#|chrom) ]] && continue
    [[ "$start" =~ ^[0-9]+$ && "$end" =~ ^[0-9]+$ ]] || continue

    echo "Processing Region: Chromosome $chrom from $start to $end"
    python api_based_ism_recommended_scorers_ag2.py "$start" "$end" || {
        echo "FAILED: $chrom $start $end" >&2
        continue
    }
done < "$BED_FILE"
