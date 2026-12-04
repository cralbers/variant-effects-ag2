import marimo

__generated_with = "0.15.2"
app = marimo.App()


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""# Imports""")
    return


@app.cell
def _():
    from alphagenome.models.v2 import dna_client
    from alphagenome.models.v2 import model_condition
    from alphagenome.models.v2 import variant_scorers

    from alphagenome.data import gene_annotation, genome, transcript, track_data
    from alphagenome.visualization import plot_components
    import pandas as pd
    import os
    from pathlib import Path
    from tqdm import tqdm
    from dotenv import load_dotenv
    import seaborn as sns
    import matplotlib.pyplot as plt
    import matplotlib.font_manager as fm
    import re
    from datetime import datetime
    from scipy.stats import mannwhitneyu
    import urllib.parse
    import numpy as np
    from IPython.display import HTML, display
    from matplotlib.gridspec import GridSpecFromSubplotSpec
    import matplotlib.patches as mpatches
    from matplotlib.ticker import ScalarFormatter



    def lastrun():
        print()
        print("last run:", datetime.now().strftime("%Y-%m-%d %H:%M:%S"))


    pd.set_option('display.max_columns', None)
    load_dotenv(dotenv_path=".env")
    API_KEYS = [v for _, v in sorted(
        ((k, os.environ[k].strip()) for k in os.environ
         if k.startswith("AG_API_KEY_") and k.removeprefix("AG_API_KEY_").isdigit()),
        key=lambda kv: int(kv[0].removeprefix("AG_API_KEY_")),
    ) if v]

    # set Arial as default font
    font_path = "/users/PAS2905/coraalbers/ARIAL.TTF"
    fm.fontManager.addfont(font_path)

    # 2. Extract the actual font name from the file metadata
    font_name = fm.FontProperties(fname=font_path).get_name()

    # 3. Set the font globally for all plots
    plt.rcParams["font.family"] = font_name

    lastrun()
    return (
        GridSpecFromSubplotSpec,
        HTML,
        ScalarFormatter,
        display,
        dna_client,
        gene_annotation,
        lastrun,
        mannwhitneyu,
        mpatches,
        np,
        os,
        pd,
        plt,
        sns,
        urllib,
    )


@app.cell
def _():
    # !fc-list : family
    return


@app.cell
def _(dna_client, gene_annotation, pd):
    # LMNA_START = 156_082_572
    # LMNA_END = 156_140_081
    gene_symbol = "LMNA"
    # LMNA_INTERVAL = genome.Interval('chr1', 156_082_572, 156_140_081)

    BASE_PATH = '/users/PAS2905/coraalbers/'

    AG_DATA_PATH = '/users/PAS2905/coraalbers/ag/ag_data/'

    HG38_FASTA_PATH = '/users/PAS2905/coraalbers/ag/hg38.fa'
    HG38_GTF_PATH = '/users/PAS2905/coraalbers/ag/ag_data/gencode.v46.annotation.gtf.gz.feather'
    HG38_SPLICE_START_PATH = '/users/PAS2905/coraalbers/ag/ag_data/gencode.v46.splice_sites_starts.feather'
    HG38_SPLICE_END_PATH = '/users/PAS2905/coraalbers/ag/ag_data/gencode.v46.splice_sites_ends.feather'
    CALIBRATION_PATH = f'{AG_DATA_PATH}calibration_scores.pb'
    gtf = pd.read_feather(HG38_GTF_PATH)

    # CLINVAR_PATH = '/users/PAS2905/coraalbers/ag/clinvar.vcf.gz'

    HEART_UB = 'UBERON:0000948'
    LV_UB = 'UBERON:0002084'

    # MANE transcript chr1:156,114,711-156,140,081 (minus strand)
    # LMNA_INTERVAL = genome.Interval('chr1', 156_114_711, 156_140_081)
    gene_interval = gene_annotation.get_gene_interval(gtf, gene_symbol=gene_symbol)
    interval = gene_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)

    print(f'interval: {interval}')

    BASE_PATH = '/users/PAS2905/coraalbers/'
    AG_DATA_PATH = '/users/PAS2905/coraalbers/ag/ag_data/'
    HG38_GTF_PATH = f'{AG_DATA_PATH}gencode.v46.annotation.gtf.gz.feather'

    target_condition = 'UBERON:0000948_CL:0002098'



    VARIANTS_PATH = f'{BASE_PATH}ag/variant-effects/osc/outputs/ism_ccres_top1_variant_strings.txt'

    save = False


    colors = ['#4269d0',
    '#efb118',
    '#ff725c',
    '#6cc5b0',
    '#3ca951',
    '#ff8ab7',
    '#a463f2',
    '#97bbf5',
    '#9c6b4e',
    '#9498a0']
    return BASE_PATH, gene_symbol, gtf, save


@app.cell
def _():
    # plp_df = pd.read_csv('outputs/plp_clinvar_variant_scores.csv')
    # plp_df['clinvar'] = 'plp'
    # blb_df = pd.read_csv('outputs/blb_clinvar_variant_scores.csv')
    # blb_df['clinvar'] = 'blb'

    # clinvar_variants_all_df = pd.concat([plp_df, blb_df])

    # clinvar_variants_all_df.to_csv('outputs/all_clinvar_variant_scores.csv', index=False)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""## load data and setup dfs""")
    return


@app.cell
def _(lastrun, pd):
    clinvar_variants_df = pd.read_csv('outputs/all_clinvar_variant_scores_filt.csv')

    clinvar_variants_all_df = pd.read_csv('outputs/all_clinvar_variant_scores.csv')

    clinvar_atlas_scores_df = pd.read_csv('outputs/all_clinvar_atlas_scores.csv')

    print('whole df', clinvar_variants_df.output_type.unique())

    splice_list = ['SPLICE_SITES', 'SPLICE_SITE_USAGE', 'SPLICE_JUNCTIONS']
    chip_list = ['CHIP_HISTONE', 'CHIP_TF']

    splice_df = clinvar_variants_df[clinvar_variants_df['output_type'].isin(splice_list)]
    nosplice_df = clinvar_variants_df[~clinvar_variants_df['output_type'].isin(splice_list)]
    nosplice_nochip_df = nosplice_df[~nosplice_df['output_type'].isin(chip_list)]

    lastrun()
    return (
        clinvar_atlas_scores_df,
        clinvar_variants_df,
        nosplice_nochip_df,
        splice_df,
    )


@app.cell
def _(clinvar_variants_df):
    clinvar_variants_df.groupby(['output_type', 'clinvar'])['raw_score'].describe()
    return


@app.cell
def _():
    # clinvar_variants_df[clinvar_variants_df['output_type'] == 'SPLICE_JUNCTIONS']
    return


@app.cell
def _(nosplice_nochip_df):
    nosplice_nochip_df.groupby(['output_type', 'clinvar'])['raw_score'].describe()
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""# clinvar variants""")
    return


@app.cell
def _(plt, sns):
    def boxplot(df, x, y, hue):
        _ax = sns.boxplot(data=df, x=x, y=y, hue=hue, boxprops=dict(alpha=0.5), showfliers=False, hue_order=['plp', 'blb'])
        sns.stripplot(data=df, x=x, y=y, hue=hue, size=3, dodge=True, hue_order=['plp', 'blb'], ax=_ax)
        plt.xlabel('Modality')
        plt.ylabel('AVI Phred Score')
        _ax.axhline(y=1, color='black', linestyle='--', linewidth=1, alpha=0.5)
        _ax.axhline(y=0, color='black', linestyle='--', linewidth=1, alpha=0.5)
        _ax.axhline(y=-1, color='black', linestyle='--', linewidth=1, alpha=0.5)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""## output type""")
    return


@app.cell
def _(clinvar_variants_df):
    clinvar_variants_df.head()
    return


@app.cell
def _(clinvar_variants_df, plt, sns):
    sns.set_theme(style='white', palette='Set1')
    sns.set_context('talk')
    g = sns.catplot(data=clinvar_variants_df, x='output_type', y='raw_score', col='output_type', hue='clinvar', hue_order=['plp', 'blb'], palette='Set1', kind='violin', alpha=0.5, sharex=False, sharey=False, height=4, aspect=0.8)
    g.map_dataframe(sns.stripplot, x='output_type', y='raw_score', hue='clinvar', hue_order=['plp', 'blb'], palette='Set1', size=3, dodge=True)
    g.set_titles('')
    g.set_xlabels('')
    for _ax, title in zip(g.axes.flat, clinvar_variants_df['output_type'].unique()):
        _ax.set_ylabel('Raw Score')
        _ax.axhline(y=0, color='black', linestyle='--', linewidth=1, alpha=0.5)
    sns.move_legend(g, 'upper left', bbox_to_anchor=(1, 1))
    g.fig.suptitle('ClinVar Variant Effect Scores')
    plt.tight_layout()
    return


@app.cell
def _(nosplice_nochip_df, plt, sns):
    sns.set_theme(style='white', palette='Set1')
    sns.set_context('talk')
    _ax = sns.boxplot(data=nosplice_nochip_df, x='output_type', y='raw_score', hue='clinvar', boxprops=dict(alpha=0.5), showfliers=False, hue_order=['plp', 'blb'])
    sns.stripplot(data=nosplice_nochip_df, x='output_type', y='raw_score', hue='clinvar', size=3, dodge=True, hue_order=['plp', 'blb'], ax=_ax)
    _ax.set_xticklabels(labels=['ATAC', 'CAGE', 'RNA Seq', 'DNase'], rotation=0)
    sns.move_legend(_ax, 'upper left', bbox_to_anchor=(1, 1))
    plt.xlabel('Modality')
    plt.ylabel('Quantile Score')
    _ax.axhline(y=1, color='black', linestyle='--', linewidth=1, alpha=0.5)
    _ax.axhline(y=0, color='black', linestyle='--', linewidth=1, alpha=0.5)
    _ax.axhline(y=-1, color='black', linestyle='--', linewidth=1, alpha=0.5)
    return


@app.cell
def _(df):
    df_long = df.melt(
        id_vars=['sample'],               # Columns to keep fixed as identifiers
        value_vars=['day_1', 'day_2', 'day_3'], # Columns to unpivot (optional; defaults to all non-id_vars)
        var_name='timepoint',             # Name for the new column holding former headers
        value_name='measurement'          # Name for the new column holding values
    )
    return


@app.cell
def _(plt, sns, splice_df):
    sns.set_theme(style='white', palette='Set1')
    sns.set_context('talk')
    plt.figure(figsize=(6, 6))
    _ax = sns.boxplot(data=splice_df, x='output_type', y='raw_score', hue='clinvar', hue_order=['plp', 'blb'], boxprops=dict(alpha=0.5), showfliers=False)
    sns.stripplot(data=splice_df, x='output_type', y='raw_score', hue='clinvar', hue_order=['plp', 'blb'], size=3, dodge=True, ax=_ax)
    sns.move_legend(_ax, 'upper left', bbox_to_anchor=(1, 1))
    plt.xlabel('Modality')
    plt.ylabel('Quantile Score')
    _ax.axhline(y=1, color='black', linestyle='--', linewidth=1, alpha=0.5)
    _ax.axhline(y=0, color='black', linestyle='--', linewidth=1, alpha=0.5)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""## chip histone markers""")
    return


@app.cell
def _(clinvar_variants_df, plt, sns):
    sns.set_theme(style='white', palette='Set1')
    sns.set_style('white', {'text.color': 'black', 'axes.labelcolor': 'black', 'xtick.color': 'black', 'ytick.color': 'black'})
    sns.set_context('talk')
    plt.figure(figsize=(10, 4))
    _ax = sns.violinplot(data=clinvar_variants_df[clinvar_variants_df['output_type'] == 'CHIP_HISTONE'], x='histone_mark', y='raw_score', hue='clinvar', hue_order=['plp', 'blb'], split=True, gap=0.1, inner_kws=dict(color='black', box_width=5))
    for coll in _ax.collections:
        coll.set_edgecolor('black')
        coll.set_linewidth(1.2)
    sns.move_legend(_ax, 'upper left', bbox_to_anchor=(1, 1))
    plt.xlabel('Histone Marker')
    plt.ylabel('Quantile Score')
    _ax.axhline(y=1, color='black', linestyle='--', linewidth=1, alpha=0.5)
    _ax.axhline(y=0, color='black', linestyle='--', linewidth=1, alpha=0.5)
    _ax.axhline(y=-1, color='black', linestyle='--', linewidth=1, alpha=0.5)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""## chip transcription factors""")
    return


@app.cell
def _(clinvar_variants_df, plt, sns):
    sns.set_theme(style='white', palette='Set1')
    sns.set_context('talk')
    sns.set_style('white', {'text.color': 'black', 'axes.labelcolor': 'black', 'xtick.color': 'black', 'ytick.color': 'black'})
    plt.figure(figsize=(6, 6))
    _ax = sns.violinplot(data=clinvar_variants_df[clinvar_variants_df['output_type'] == 'CHIP_TF'], x='transcription_factor', y='raw_score', hue='clinvar', hue_order=['plp', 'blb'], split=True, gap=0.1)
    sns.move_legend(_ax, 'upper left', bbox_to_anchor=(1, 1))
    plt.xlabel('Transcription Factor')
    plt.ylabel('Quantile Score')
    _ax.axhline(y=1, color='black', linestyle='--', linewidth=1, alpha=0.5)
    _ax.axhline(y=0, color='black', linestyle='--', linewidth=1, alpha=0.5)
    _ax.axhline(y=-1, color='black', linestyle='--', linewidth=1, alpha=0.5)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""## splice sites""")
    return


@app.cell
def _(clinvar_variants_df, plt, sns):
    sns.set_theme(style='white', palette='Set1')
    sns.set_context('talk')
    sns.set_style('white', {'text.color': 'black', 'axes.labelcolor': 'black', 'xtick.color': 'black', 'ytick.color': 'black'})
    plt.figure(figsize=(4, 6))
    _ax = sns.violinplot(data=clinvar_variants_df[clinvar_variants_df['output_type'] == 'SPLICE_SITES'], x='track_name', y='raw_score', hue='clinvar', hue_order=['plp', 'blb'], split=True, gap=0.1)
    _ax.set_xticklabels(labels=['Donor', 'Acceptor'], rotation=0)
    sns.move_legend(_ax, 'upper left', bbox_to_anchor=(1, 1))
    plt.xlabel('Splice Site Type')
    plt.ylabel('Quantile Score')
    _ax.axhline(y=1, color='black', linestyle='--', linewidth=1, alpha=0.5)
    _ax.axhline(y=0, color='black', linestyle='--', linewidth=1, alpha=0.5)
    return


@app.cell
def _(clinvar_variants_df):
    clinvar_variants_df.output_type.unique()
    return


@app.cell
def _(clinvar_variants_df):
    clinvar_variants_list = clinvar_variants_df.variant_id.unique().tolist()
    return (clinvar_variants_list,)


@app.cell
def _(clinvar_variants_list, pd):
    vars_list = []
    for i in clinvar_variants_list:
        text = i
        items = text.replace('>', ':').split(':')
        vars_list.append(items)

    variant_df = pd.DataFrame(vars_list, columns=['CHROM', 'POS', 'REF', 'ALT'])
    variant_df.head()
    return (variant_df,)


@app.cell
def _(
    BASE_PATH,
    LMNA_INTERVAL,
    ccre_df,
    gene_symbol,
    gtf,
    plt,
    save,
    variant_df,
):
    pos = variant_df['POS'].astype(int)
    chrom = variant_df['CHROM'].iloc[0]
    gene_rows = gtf[(gtf['gene_name'] == gene_symbol) & (gtf['Feature'] == 'gene')]
    if gene_rows.empty:
        gene_start, gene_end = (LMNA_INTERVAL.start, LMNA_INTERVAL.end)
    else:
        gene_start = int(gene_rows['Start'].min())
        gene_end = int(gene_rows['End'].max())
    pad = 20000
    plot_start = min(int(pos.min()), gene_start, int(variant_df['POS'].min())) - pad
    plot_end = max(int(pos.max()), gene_end, int(variant_df['POS'].max())) + pad
    _fig, (ax_ann, ax_var) = plt.subplots(2, 1, figsize=(14, 3.8), sharex=True, gridspec_kw={'height_ratios': [1.3, 2.2], 'hspace': 0.08})
    ax_ann.broken_barh([(gene_start, gene_end - gene_start)], (2.15, 0.55), facecolor='0.25')
    ax_ann.broken_barh([(LMNA_INTERVAL.start, LMNA_INTERVAL.width)], (1.4, 0.55), facecolor='steelblue')
    for _, row in ccre_df.iterrows():
        ax_ann.axvline(x=int(row['start']), color='blue', linestyle='--', alpha=0.7)
    ax_ann.set_yticks([0.7, 1.65, 2.4])
    ax_ann.set_yticklabels(['predicted cCREs', 'MANE', f'{gene_symbol}'])
    ax_ann.set_ylim(0, 2.9)
    ax_ann.spines['top'].set_visible(False)
    ax_ann.spines['right'].set_visible(False)
    ax_ann.spines['bottom'].set_visible(False)
    ax_ann.tick_params(axis='x', bottom=False, labelbottom=False)
    ax_var.hist(pos, bins=400, color='crimson', alpha=0.85)
    ax_var.plot(pos, [0] * len(pos), '|', color='crimson', markersize=8, alpha=0.45)
    ax_var.set_xlim(plot_start, plot_end)
    ax_var.set_xlabel(f'{chrom} position (hg38)')
    ax_var.set_ylabel('SNV count')
    ax_var.spines['top'].set_visible(False)
    ax_var.spines['right'].set_visible(False)
    _fig.suptitle(f'Top 1% ISM variants (n={len(variant_df):,}) on {chrom}', y=0.98)
    plt.show()
    if save:
        _fig.savefig(f'{BASE_PATH}ag/variant-effects/osc/figs/ism_top1_variant_locations.png', dpi=300, bbox_inches='tight')
    print(f'{chrom}:{plot_start:,}-{plot_end:,}  variants {int(pos.min()):,}-{int(pos.max()):,}  n={len(variant_df):,}')
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""# AVI plots""")
    return


@app.cell
def _(clinvar_atlas_scores_df, mannwhitneyu, plt, sns):
    plp_avi_phred = clinvar_atlas_scores_df[clinvar_atlas_scores_df['clinvar'] == 'plp']['avi_phred'].dropna()
    blb_avi_phred = clinvar_atlas_scores_df[clinvar_atlas_scores_df['clinvar'] == 'blb']['avi_phred'].dropna()
    u_stat, p_value = mannwhitneyu(plp_avi_phred, blb_avi_phred, alternative='two-sided')
    print(f'U statistic: {u_stat}')
    print(f'p-value: {p_value:.9f}')
    _fig, axes = plt.subplots(nrows=1, ncols=2, figsize=(12, 5))
    sns.histplot(clinvar_atlas_scores_df, x='avi_phred', hue='clinvar', bins=30, kde=True, ax=axes[0])
    axes[0].set_title('AVI score count distribution\n(not normalized for sample size)')
    sns.histplot(clinvar_atlas_scores_df, x='avi_phred', hue='clinvar', stat='density', common_norm=False, bins=30, kde=True, ax=axes[1])
    axes[1].set_title('AVI score density distribution\n(normalized for sample size)')
    plt.tight_layout()
    plt.savefig('figs/avi_score_distributions.pdf', dpi=300, bbox_inches='tight')
    return


@app.cell
def _(HTML, clin_sig, display, np, pd, plt, save, sns, urllib):
    MODALITY_LABELS = {'MERGED_SPLICING': 'Splicing', 'MAX_ABS_RNA_SEQ': 'RNA-seq', 'MAX_ABS_ATAC': 'ATAC-seq', 'MAX_ABS_DNASE': 'DNASE-seq', 'MAX_ABS_CHIP_TF': 'ChIP-TF', 'MAX_ABS_CHIP_HISTONE': 'ChIP-Histone', 'MAX_ABS_CAGE': 'CAGE', 'MAX_ABS_PROCAP': 'PRO-cap', 'MAX_ABS_POLYADENYLATION': 'Polyadenylation', 'MAX_ABS_CONTACT_MAPS': '3D Contacts', 'ALPHAMISSENSE': 'AlphaMissense', 'CACTUS_241_WAY': 'Cactus', 'PROTEIN_TERMINATION': 'Protein Termination', 'START_LOST': 'Start Lost', 'STOP_LOST': 'Stop Lost', 'PHASTCONS_470_WAY': 'PhastCons 470', 'IS_INSERTION': 'Insertion', 'IS_DELETION': 'Deletion'}
    PHRED_THRESHOLDS = [(10, 'Top 10%', '#94a3b8'), (15, 'Top 3.16%', '#f59e0b'), (20, 'Top 1%', '#f97316'), (30, 'Top 0.1%', '#dc2626')]

    def _prepare_plot_df(scored_df: pd.DataFrame) -> pd.DataFrame:
        df = scored_df.copy()
        df['chrom_norm'] = df['CHROM'].astype(str).str.strip().map(lambda c: c if c.lower().startswith('chr') else f'chr{c}')
        df['variant_id'] = df['chrom_norm'] + ':' + df['POS'].astype(int).astype(str) + ':' + df['REF'].astype(str).str.strip().str.upper() + '>' + df['ALT'].astype(str).str.strip().str.upper()
        df['modality_label'] = df['top_modality'].map(lambda m: MODALITY_LABELS.get(m, str(m)) if pd.notna(m) else 'Unknown')
        df['atlas_url'] = df['variant_id'].map(lambda v: 'https://deepmind.google.com/science/alphagenome/atlas?' + urllib.parse.urlencode({'q': v, 'm': 'variant'}))
        return df.dropna(subset=['avi_phred']).copy()

    def plot_avi_overview(scored_df: pd.DataFrame, top_n: int=25) -> None:
        """Plots ranked top variants, score distribution, and modality counts."""
        df = _prepare_plot_df(scored_df)
        if df.empty:
            print('No valid AVI Phred scores to plot.')
            return
        top_df = df.sort_values('avi_phred', ascending=False).head(top_n)
        modalities = sorted(df['modality_label'].unique())
        palette = dict(zip(modalities, sns.color_palette('tab10', len(modalities))))
        fig_h = max(4.0, 0.35 * len(top_df) + 1.5)
        _fig, _ax = plt.subplots(figsize=(10, fig_h))
        sns.barplot(data=top_df, y='variant_id', x='avi_phred', hue='modality_label', palette=palette, dodge=False, ax=_ax)
        for thresh, label, color in PHRED_THRESHOLDS:
            _ax.axvline(thresh, color=color, linestyle='--', linewidth=1.1, alpha=0.85)
            _ax.text(thresh + 0.3, len(top_df) - 0.5, label, color=color, fontsize=8, va='bottom', rotation=90)
        _ax.set_xlabel('AVI Phred Score (-10 log10(1 - quantile))')
        _ax.set_ylabel('')
        _ax.set_title(f'Top {len(top_df)} {clin_sig.upper()} Variants by AVI Phred Score')
        _ax.legend(title='Top Modality', bbox_to_anchor=(1.02, 1), loc='upper left')
        plt.tight_layout()
        plt.show()
        _fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
        sns.histplot(df['avi_phred'], bins=min(30, max(5, len(df))), kde=len(df) >= 10, ax=axes[0], color='#2563eb')
        for thresh, label, color in PHRED_THRESHOLDS:
            axes[0].axvline(thresh, color=color, linestyle='--', linewidth=1.2, label=f'Phred {thresh} ({label})')
        axes[0].set_xlabel('AVI Phred Score')
        axes[0].set_ylabel('Variant Count')
        axes[0].set_title(f'{clin_sig.upper()} AVI Phred Distribution (n={len(df):,})')
        axes[0].legend(fontsize=8)
        mod_counts = df['modality_label'].value_counts()
        sns.barplot(x=mod_counts.values, y=mod_counts.index, hue=mod_counts.index, palette=palette, legend=False, ax=axes[1])
        axes[1].set_xlabel('Variant Count')
        axes[1].set_ylabel('')
        axes[1].set_title(f'{clin_sig.upper()} Variants by Top Contributing Modality')
        plt.tight_layout()
        if save:
            plt.savefig(f'figs/{clin_sig}_AVI_overview.pdf', dpi=300, bbox_inches='tight')
        plt.show()

    def plot_feature_importance_heatmap(scored_df: pd.DataFrame, top_n: int=25) -> None:
        """Plots a heatmap of the 18 AVI feature importance weights for the top variants."""
        fi_cols = [c for c in scored_df.columns if c.startswith('fi_')]
        if not fi_cols:
            print('No fi_* columns found. Re-run add_avi_scores(..., include_feature_importances=True).')
            return
        df = _prepare_plot_df(scored_df).sort_values('avi_phred', ascending=False).head(top_n)
        mat = df.set_index('variant_id')[fi_cols].rename(columns=lambda c: MODALITY_LABELS.get(c.removeprefix('fi_'), c.removeprefix('fi_')))
        mat = mat.loc[:, mat.fillna(0).abs().sum(axis=0) > 0]
        vmax = float(np.nanmax(np.abs(mat.values))) if mat.size else 1.0
        fig_h = max(4.0, 0.35 * len(mat) + 2.0)
        _fig, _ax = plt.subplots(figsize=(max(9, 0.65 * mat.shape[1] + 2), fig_h))
        sns.heatmap(mat, cmap='RdBu_r', center=0.0, vmin=-vmax, vmax=vmax, linewidths=0.4, cbar_kws={'label': 'Feature Attribution Weight'}, ax=_ax)
        _ax.set_xlabel('AVI Modality')
        _ax.set_ylabel('')
        _ax.set_title(f'{clin_sig.upper()} AVI Feature Importance Breakdown (Top {len(mat)} Variants)')
        plt.xticks(rotation=40, ha='right')
        plt.tight_layout()
        if save:
            plt.savefig(f'figs/{clin_sig}_AVI_feature_importance.pdf', dpi=300, bbox_inches='tight')
        plt.show()

    def plot_genomic_positions(scored_df: pd.DataFrame, chrom: str | None=None) -> None:
        """Plots AVI Phred scores along genomic coordinates (single chromosome or faceted)."""
        df = _prepare_plot_df(scored_df)
        if chrom is not None:
            norm = chrom if chrom.lower().startswith('chr') else f'chr{chrom}'
            df = df[df['chrom_norm'] == norm]
        if df.empty:
            print('No variants to plot for the selected chromosome.')
            return
        chroms = df['chrom_norm'].unique()
        modalities = sorted(df['modality_label'].unique())
        palette = dict(zip(modalities, sns.color_palette('tab10', len(modalities))))
        _fig, axes = plt.subplots(len(chroms), 1, figsize=(12, max(3.5, 3.0 * len(chroms))), squeeze=False)
        for _ax, ch in zip(axes[:, 0], chroms):
            sub = df[df['chrom_norm'] == ch].sort_values('POS')
            _ax.vlines(sub['POS'] / 1000000.0, 0, sub['avi_phred'], color='#cbd5e1', linewidth=1.0, zorder=1)
            sns.scatterplot(data=sub.assign(pos_mb=sub['POS'] / 1000000.0), x='pos_mb', y='avi_phred', hue='modality_label', palette=palette, s=65, zorder=2, ax=_ax)
            for thresh, label, color in PHRED_THRESHOLDS[1:]:
                _ax.axhline(thresh, color=color, linestyle='--', linewidth=0.9, alpha=0.7)
            _ax.set_xlabel(f'{ch} Position (Mb)')
            _ax.set_ylabel('AVI Phred')
            _ax.set_title(f'{clin_sig.upper()} AVI Scores Across {ch}')
            _ax.legend(title='Top Modality', bbox_to_anchor=(1.01, 1), loc='upper left', fontsize=8)
        plt.tight_layout()
        if save:
            plt.savefig(f'figs/{clin_sig}_AVI_genomic_positions.pdf', dpi=300, bbox_inches='tight')
        plt.show()

    def display_top_variants_table(scored_df: pd.DataFrame, top_n: int=20) -> None:
        """Displays a ranked Jupyter table with clickable AlphaGenome Atlas links."""
        df = _prepare_plot_df(scored_df).sort_values('avi_phred', ascending=False).head(top_n)
        table = pd.DataFrame({'Variant': [f'<a href="{url}" target="_blank">{vid}</a>' for vid, url in zip(df['variant_id'], df['atlas_url'])], 'AVI Phred': df['avi_phred'].map(lambda x: f'{x:.2f}'), 'AVI Raw': df['avi_raw'].map(lambda x: f'{x:.4f}' if pd.notna(x) else 'NA'), 'Top %': df['top_percentile'].map(lambda x: f'{x:.3f}%' if pd.notna(x) else 'NA'), 'Top Modality': df['modality_label']})
        display(HTML(table.to_html(escape=False, index=False)))
    return (PHRED_THRESHOLDS,)


@app.cell
def _(
    GridSpecFromSubplotSpec,
    PHRED_THRESHOLDS,
    ScalarFormatter,
    mpatches,
    os,
    pd,
    plt,
    sns,
):
    GTF_FEATHER_URL = 'https://storage.googleapis.com/alphagenome/reference/gencode/hg38/gencode.v46.annotation.gtf.gz.feather'

    def load_gencode_v46_gtf(gtf_path: str | None=None) -> pd.DataFrame:
        """Loads AlphaGenome's GENCODE v46 GTF feather (local path, cache, or GCS)."""
        cache_path = os.path.expanduser('~/.cache/alphagenome/gencode.v46.annotation.gtf.gz.feather')
        for candidate in (gtf_path, os.environ.get('ALPHAGENOME_GTF_PATH'), cache_path):
            if candidate and os.path.exists(candidate):
                return pd.read_feather(candidate)
        gtf_df = pd.read_feather(GTF_FEATHER_URL)
        os.makedirs(os.path.dirname(cache_path), exist_ok=True)
        try:
            gtf_df.to_feather(cache_path)
        except OSError:
            pass
        return gtf_df

    def _extract_region_genes(gtf_df: pd.DataFrame, chrom: str, start_bp: int, end_bp: int, *, protein_coding_only: bool=True, mane_select_only: bool=True) -> tuple[pd.DataFrame, pd.DataFrame]:
        """Extracts transcript spans and exons overlapping [start_bp, end_bp]."""
        sub = gtf_df[(gtf_df['Chromosome'] == chrom) & (gtf_df['End'] >= start_bp) & (gtf_df['Start'] <= end_bp)]
        if protein_coding_only and 'gene_type' in sub.columns:
            sub = sub[sub['gene_type'] == 'protein_coding']
        if sub.empty:
            return (pd.DataFrame(), pd.DataFrame())
        tx = sub[sub['Feature'] == 'transcript'].copy()
        if tx.empty:
            return (pd.DataFrame(), pd.DataFrame())
        if mane_select_only and 'tag' in tx.columns:
            tx['_is_mane'] = tx['tag'].fillna('').astype(str).str.contains('MANE_Select')
        else:
            tx['_is_mane'] = False
        tx['_len'] = tx['End'] - tx['Start'] + 1
        selected_tx = tx.sort_values(['_is_mane', '_len'], ascending=[False, False]).drop_duplicates(subset=['gene_id']).sort_values('Start').reset_index(drop=True)
        exons = sub[(sub['Feature'] == 'exon') & sub['transcript_id'].isin(selected_tx['transcript_id'])][['transcript_id', 'Start', 'End']].copy()
        return (selected_tx, exons)

    def _pack_gene_rows(genes_df: pd.DataFrame, min_gap_bp: float) -> list[int]:
        """Greedily assigns non-overlapping horizontal rows for gene tracks."""
        row_ends: list[float] = []
        assigned_rows: list[int] = []
        for start, end in zip(genes_df['Start'], genes_df['End']):
            placed = False
            for row_idx, last_end in enumerate(row_ends):
                if start > last_end + min_gap_bp:
                    row_ends[row_idx] = end
                    assigned_rows.append(row_idx)
                    placed = True
                    break
            if not placed:
                assigned_rows.append(len(row_ends))
                row_ends.append(end)
        return assigned_rows

    def _draw_gene_track(ax: plt.Axes, genes_df: pd.DataFrame, exons_df: pd.DataFrame, xmin_bp: float, xmax_bp: float, *, highlight_genes: set[str] | None=None, max_labels: int=35) -> None:
        """Draws gene backbones, exons, strand arrows, and gene labels on `ax`."""
        if genes_df.empty:
            _ax.text(0.5, 0.5, 'No GENCODE v46 genes in window', ha='center', va='center', transform=_ax.transAxes, fontsize=9, color='#64748b')
            _ax.set_yticks([])
            return
        span_bp = max(1.0, xmax_bp - xmin_bp)
        rows = _pack_gene_rows(genes_df, min_gap_bp=span_bp * 0.08)
        n_rows = max(rows) + 1
        exons_by_tx = {tx_id: grp[['Start', 'End']].to_numpy() for tx_id, grp in exons_df.groupby('transcript_id')}
        show_labels = len(genes_df) <= max_labels
        for gene, row_idx in zip(genes_df.itertuples(index=False), rows):
            y = n_rows - 1 - row_idx
            name = str(getattr(gene, 'gene_name', '') or gene.gene_id)
            strand = str(getattr(gene, 'Strand', '+'))
            is_hl = bool(highlight_genes and name in highlight_genes)
            if is_hl:
                color = '#dc2626'
            elif strand == '+':
                color = '#1d4ed8'
            else:
                color = '#7c3aed'
            g_start = max(gene.Start, xmin_bp) / 1000000.0
            g_end = min(gene.End, xmax_bp) / 1000000.0
            _ax.plot([g_start, g_end], [y, y], color=color, linewidth=1.4, zorder=2)
            min_exon_mb = span_bp / 1000000.0 * 0.0025
            for ex_start, ex_end in exons_by_tx.get(gene.transcript_id, ()):
                if ex_end < xmin_bp or ex_start > xmax_bp:
                    continue
                x0 = max(ex_start, xmin_bp) / 1000000.0
                x1 = min(ex_end, xmax_bp) / 1000000.0
                width = max(x1 - x0, min_exon_mb)
                _ax.add_patch(mpatches.Rectangle((x0, y - 0.22), width, 0.44, facecolor=color, edgecolor='none', zorder=3))
            if show_labels or is_hl:
                arrow = '→' if strand == '+' else '←'
                label_x = 0.5 * (g_start + g_end)
                _ax.text(label_x, y + 0.28, f'{name} {arrow}', ha='center', va='bottom', fontsize=8.5 if is_hl else 7.5, fontweight='bold' if is_hl else 'normal', color=color, clip_on=True, zorder=4)
        _ax.set_ylim(-0.6, n_rows - 0.1)
        _ax.set_yticks([])
        _ax.set_ylabel('Genes', fontsize=9)
        _ax.grid(axis='x', linestyle=':', alpha=0.5)
        _ax.grid(axis='y', visible=False)
        for spine in ('top', 'right', 'left'):
            _ax.spines[spine].set_visible(False)

    def plot_genomic_positions_1(scored_df: pd.DataFrame, gtf_df: pd.DataFrame | None=None, *, chrom: str | None=None, window: tuple[int, int] | None=None, pad_bp: int | None=None, protein_coding_only: bool=True, highlight_genes: list[str] | None=None, title: str) -> None:
        """Plots AVI Phred scores along genomic coordinates with a GENCODE v46 gene track."""
        df = _prepare_plot_df(scored_df)
        if chrom is not None:
            norm = chrom if chrom.lower().startswith('chr') else f'chr{chrom}'
            df = df[df['chrom_norm'] == norm]
        if df.empty:
            print('No variants to plot for the selected chromosome.')
            return
        if gtf_df is None:
            gtf_df = load_gencode_v46_gtf()
        chroms = df['chrom_norm'].unique()
        modalities = sorted(df['modality_label'].unique())
        palette = dict(zip(modalities, sns.color_palette('tab10', len(modalities))))
        hl_set = set(highlight_genes) if highlight_genes else None
        _fig = plt.figure(figsize=(13, max(5.0, 4.8 * len(chroms))))
        outer_gs = _fig.add_gridspec(len(chroms), 1, hspace=0.35)
        for idx, ch in enumerate(chroms):
            sub = df[df['chrom_norm'] == ch].sort_values('POS')
            if window is not None:
                xmin_bp, xmax_bp = (float(window[0]), float(window[1]))
            else:
                p_min, p_max = (float(sub['POS'].min()), float(sub['POS'].max()))
                span = p_max - p_min
                pad = float(pad_bp) if pad_bp is not None else max(25000.0, span * 0.08)
                xmin_bp, xmax_bp = (max(1.0, p_min - pad), p_max + pad)
            genes_df, exons_df = _extract_region_genes(gtf_df, ch, int(xmin_bp), int(xmax_bp), protein_coding_only=protein_coding_only)
            n_gene_rows = max(_pack_gene_rows(genes_df, min_gap_bp=max(1.0, xmax_bp - xmin_bp) * 0.08)) + 1 if not genes_df.empty else 1
            gene_ratio = min(2.5, max(0.8, 0.45 * n_gene_rows))
            inner_gs = GridSpecFromSubplotSpec(2, 1, subplot_spec=outer_gs[idx], height_ratios=[3.2, gene_ratio], hspace=0.06)
            ax_top = _fig.add_subplot(inner_gs[0])
            ax_gene = _fig.add_subplot(inner_gs[1], sharex=ax_top)
            ax_top.vlines(sub['POS'] / 1000000.0, 0, sub['avi_phred'], color='#cbd5e1', linewidth=1.0, zorder=1)
            sns.scatterplot(data=sub.assign(pos_mb=sub['POS'] / 1000000.0), x='pos_mb', y='avi_phred', hue='modality_label', palette=palette, s=65, zorder=2, ax=ax_top)
            for thresh, label, color in PHRED_THRESHOLDS[1:]:
                ax_top.axhline(thresh, color=color, linestyle='--', linewidth=0.9, alpha=0.7)
            ax_top.set_ylabel('AVI Phred')
            ax_top.set_title(f'{title.upper()} AVI Scores & GENCODE v46 Genes on {ch}')
            ax_top.tick_params(labelbottom=False)
            ax_top.set_xlabel('')
            ax_top.legend(title='Top Modality', bbox_to_anchor=(1.01, 1), loc='upper left', fontsize=8)
            _draw_gene_track(ax_gene, genes_df, exons_df, xmin_bp, xmax_bp, highlight_genes=hl_set)
            ax_gene.set_xlim(xmin_bp / 1000000.0, xmax_bp / 1000000.0)
            ax_gene.set_xlabel(f'{ch} Position (Mb)')
            fmt = ScalarFormatter(useOffset=False)
            fmt.set_scientific(False)
            ax_gene.xaxis.set_major_formatter(fmt)
        plt.show()
    gtf_df = load_gencode_v46_gtf()
    return gtf_df, plot_genomic_positions_1


@app.cell
def _(clinvar_atlas_scores_df):
    clin_sig = 'blb'
    save_1 = False
    clinvar_atlas_scores_filt_df = clinvar_atlas_scores_df[clinvar_atlas_scores_df['clinvar'] == clin_sig]
    return clin_sig, clinvar_atlas_scores_filt_df


@app.cell
def _(clinvar_atlas_scores_filt_df, gtf_df, plot_genomic_positions_1):
    plot_genomic_positions_1(clinvar_atlas_scores_filt_df, gtf_df=gtf_df, window=(156113711, 156141081))
    plot_genomic_positions_1(clinvar_atlas_scores_filt_df, gtf_df=gtf_df, chrom='chr1', highlight_genes=['LMNA'])
    return


@app.cell
def _(clinvar_atlas_scores_df, gtf_df, plot_genomic_positions_1):
    plot_genomic_positions_1(clinvar_atlas_scores_df[clinvar_atlas_scores_df['clinvar'] == 'blb'], gtf_df=gtf_df, window=(156113711, 156141081), title='blb')
    plot_genomic_positions_1(clinvar_atlas_scores_df[clinvar_atlas_scores_df['clinvar'] == 'plp'], gtf_df=gtf_df, window=(156113711, 156141081), title='plp')
    return


@app.cell
def _():
    import marimo as mo
    return (mo,)


if __name__ == "__main__":
    app.run()
