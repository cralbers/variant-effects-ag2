#!/bin/bash
#SBATCH --account=pas2905
#SBATCH --partition=nextgen
#SBATCH --job-name=var_scoring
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


## run script below

python ag2_variant_scoring.py