#!/usr/bin/env python
# coding: utf-8

# Score high impact variants

# # Setup

# In[1]:


# @title Imports
from alphagenome import colab_utils

from alphagenome.models.v2 import dna_client
from alphagenome.models.v2 import model_condition
from alphagenome.models.v2 import variant_scorers

from alphagenome.data import gene_annotation
from alphagenome.data import genome
from alphagenome.data import transcript
from alphagenome.data import gene_expression_data, track_data


from alphagenome.visualization import plot_components

import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import os
import gc
from dotenv import load_dotenv
import seaborn as sns
import glob
import pickle
from tqdm import tqdm
from pathlib import Path
from datetime import datetime
import sys
BOLD = "\033[1m"
RESET = "\033[0m"

OUTPUT_FOLDER = str(sys.argv[1])
os.makedirs(OUTPUT_FOLDER, exist_ok=True)

SCORER_SET = str(sys.argv[2])
API_KEY = int(sys.argv[3])
VARIANTS_PARQUET = str(sys.argv[4])

print(f'Output folder: {OUTPUT_FOLDER}')
print(f'api key number: {API_KEY}')



pd.set_option('display.max_rows', None)
pd.set_option('display.max_columns', None)

load_dotenv(dotenv_path="/users/PAS2905/coraalbers/ag/variant-effects-ag2/.env")
API_KEYS = [v for _, v in sorted(
    ((k, os.environ[k].strip()) for k in os.environ
     if k.startswith("AG_API_KEY_") and k.removeprefix("AG_API_KEY_").isdigit()),
    key=lambda kv: int(kv[0].removeprefix("AG_API_KEY_")),
) if v]


def lastrun():
    print()
    print(f"{BOLD}last run:{RESET}", datetime.now().strftime("%Y-%m-%d %H:%M:%S"))


dna_model = dna_client.create(API_KEYS[API_KEY], timeout=360)
print('dna model initialized')

lastrun()


# In[2]:


gtf = pd.read_feather(
    'https://storage.googleapis.com/alphagenome/reference/gencode/'
    'hg38/gencode.v46.annotation.gtf.gz.feather'
)

# Get the MANE transcripts (one curated transcript per locus).
gtf_transcripts = gene_annotation.filter_protein_coding(gtf)
gtf_transcripts_mane = gene_annotation.filter_to_mane_select_transcript(
    gtf_transcripts
)

# Set up transcript extractors using the information in the GTF file.
transcript_extractor_mane = transcript.TranscriptExtractor(
    gtf_transcripts_mane
)

# Filter to protein-coding genes and highly supported transcripts.
gtf_transcript = gene_annotation.filter_transcript_support_level(
    gene_annotation.filter_protein_coding(gtf), ['1']
)

# Extractor for identifying transcripts in a region.
transcript_extractor = transcript.TranscriptExtractor(gtf_transcript)

# Also define an extractor that fetches only the longest transcript per gene.
gtf_longest_transcript = gene_annotation.filter_to_longest_transcript(
    gtf_transcript
)
longest_transcript_extractor = transcript.TranscriptExtractor(
    gtf_longest_transcript
)

BASE_PATH = '/users/PAS2905/coraalbers/'

lastrun()


# In[3]:


# Set condition.
target_condition = 'UBERON:0000948_CL:0002098'
gene_symbol = 'LMNA'

# Load all conditions
conditions = dna_model.supported_conditions(dna_client.Organism.HOMO_SAPIENS)

print(f"{BOLD}target condition: {RESET}")
# print(f'target condition:')
print(conditions.set_index('condition').loc[[target_condition]][['biosample_type', 'biosample_name']])
print()

gene_interval = gene_annotation.get_gene_interval(gtf, gene_symbol=gene_symbol)
interval = gene_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)

print(f'{BOLD}interval:{RESET} {interval}')
lastrun()


# # Import high impact variants parquet file

# In[6]:


variants_df = pd.read_parquet(VARIANTS_PARQUET, columns=['chromosome', 'position', 'ref', 'alt'])


# In[7]:


variants_df.head()


# In[9]:


df = variants_df.copy()
print(f'{BOLD}Number of variants: {RESET}{len(df)}')
# print(df.columns)
required_columns = ['chromosome', 'position', 'ref', 'alt']
for column in required_columns:
  if column not in df.columns:
    raise ValueError(f'df file is missing required column: {column}.')

organism = 'human'  # @param ["human", "mouse"] {type:"string"}

# Parse organism specification.
organism_map = {
    'human': dna_client.Organism.HOMO_SAPIENS,
    'mouse': dna_client.Organism.MUS_MUSCULUS,
}
organism = organism_map[organism]

# @markdown Specify length of sequence around variants to predict:
sequence_length = '1MB'  # @param ["16KB", "100KB", "500KB", "1MB"] { type:"string" }
sequence_length = dna_client.SUPPORTED_SEQUENCE_LENGTHS[
    f'SEQUENCE_LENGTH_{sequence_length}'
]

all_scorers = variant_scorers.RECOMMENDED_VARIANT_SCORERS
scorers_dict = {'1': ['ATAC', 'ATAC_ACTIVE', 'CAGE', 'CAGE_ACTIVE', ] #'CHIP_HISTONE', 'CHIP_HISTONE_ACTIVE', 'CHIP_TF', 'CHIP_TF_ACTIVE',  ], # 
                '2': ['CONTACT_MAPS', 'DNASE',] # 'DNASE_ACTIVE', 'METHYLATION', 'POLYADENYLATION', 'RNA_SEQ', 'RNA_SEQ_ACTIVE', ], # 
                '3': 'SC_ATAC', 'SC_ATAC_ACTIVE', 'SC_GENE_EXPRESSION', ] #'SC_GENE_EXPRESSION_ACTIVE', 'SPLICE_JUNCTIONS', 'SPLICE_SITES', 'SPLICE_SITE_USAGE'], # 
               } # 'SC_GENE_EXPRESSION_DENOISED', 

scorer_titles = scorers_dict[SCORER_SET]

# print(*all_scorers, sep='\n')
print('\nALL SCORERS TO BE USED:')
for key, value in all_scorers.items():
    if key in scorer_titles:
        print(f"{key:<30}: {value}")

lastrun()


# In[ ]:


dfs = []
for k in range(len(scorer_titles)):
    scorer = scorer_titles[k]
    selected_scorers = [all_scorers[scorer]]
    print(scorer)

    # Score variants in the variants file.
    results = []
    
    for i, df_row in tqdm(df.iterrows(), total=len(df)):
        variant = genome.Variant(
          chromosome=str(df_row.chromosome),
          position=int(df_row.position),
          reference_bases=df_row.ref,
          alternate_bases=df_row.alt,
          # name=df_row.ID,
        )
        
        interval = interval
        
        variant_scores = dna_model.score_variant(
          interval=interval,
          variant=variant,
          variant_scorers=selected_scorers,
          organism=organism,
          condition=target_condition
        )
        results.append(variant_scores)
    
    df_scores = variant_scorers.tidy_scores(results)
    # if 'ontology_curie' in df_scores.columns:
    #     df_scores = df_scores[(df_scores['ontology_curie'] == LV_UB)]
    
    
    
    # @markdown Other settings:
    download_predictions = True  # @param { type: "boolean" }
    
    if download_predictions:
      df_scores.to_csv(f'{OUTPUT_FOLDER}/{scorer}.{sequence_length}.scores.csv', index=False)
    #   files.download('variant_scores.csv')
    print('completed')
    dfs.append(results)

lastrun()

print('all variants scored')


# In[ ]:





# In[ ]:




