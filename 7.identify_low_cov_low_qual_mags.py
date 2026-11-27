from pathlib import Path
import pandas as pd


# Edit this placeholder in your IDE before running the script.
working_dir = Path('<working dir>')
drep_widb_fp = working_dir / 'data_tables/Widb.csv'
coverm_res_fp = working_dir / 'coverm_quant_bins_relative_abundance_tpm_rpkm_count_mean_trimmed_mean_reads_per_base.tsv'
output_fp = working_dir / 'exclude_mq_mags_low_cov.tsv'


# These two helpers are recovered unchanged from notebook cell 11.
def _pick_quality_col(df, keywords, label):
    cols = list(df.columns)
    normalized = {c: str(c).strip().lower().replace('_', ' ') for c in cols}

    # Prefer exact normalized name matches first
    for c, n in normalized.items():
        if n in keywords:
            return c

    # Fallback: keyword containment matches
    for c, n in normalized.items():
        if any(k in n for k in keywords):
            return c

    raise ValueError(f"Could not find a {label} column in drep_widb_df. Available columns: {cols}")

def _normalize_mag_id(idx):
    s = pd.Index(idx).astype(str).str.strip()
    s = s.str.replace(r'^.*/', '', regex=True)
    s = s.str.replace(r'\.(fa|fna|fasta|gz)$', '', regex=True)
    s = s.str.replace(r'\.(contigs|bin)$', '', regex=True)
    return s


# Preserve any existing result. Set output_fp to a new filename for a new run.
if output_fp.exists():
    raise FileExistsError(f'Output already exists; choose a new output_fp: {output_fp}')

# Step 1: Load the two tables needed for filtering (notebook cell 3).
# Input and output paths use the working_dir setting above.
drep_widb_df = pd.read_csv(drep_widb_fp, sep=',', index_col=0)
coverm_res_df = pd.read_csv(coverm_res_fp, sep='\t', index_col=0)

# Step 2: Remove unmapped reads and keep the Reads per base metric only.
# Calculate each MAG's maximum across all sample columns (cells 8-9).
coverm_res_df = coverm_res_df.loc[
    ~coverm_res_df.index.isin(['unmapped']),
    coverm_res_df.columns.str.contains('Reads per base'),
]
if coverm_res_df.shape[1] == 0:
    raise ValueError('No Reads per base columns were found in the CoverM table.')
max_cov_all_92_samples = coverm_res_df.max(axis=1)

# Step 3: Prepare CheckM1 quality and normalized IDs (cell 11).
comp_col = _pick_quality_col(
    drep_widb_df,
    keywords={'completeness', 'checkm completeness', 'checkm1 completeness'},
    label='completeness'
    )
cont_col = _pick_quality_col(
    drep_widb_df,
    keywords={'contamination', 'checkm contamination', 'checkm1 contamination'},
    label='contamination'
    )

# Prepare quality table
quality_df = drep_widb_df[[comp_col, cont_col]].copy()
quality_df[comp_col] = pd.to_numeric(quality_df[comp_col], errors='coerce')
quality_df[cont_col] = pd.to_numeric(quality_df[cont_col], errors='coerce')

# Robust matching between Widb MAG IDs and coverage MAG IDs
quality_df['_mag_id'] = _normalize_mag_id(quality_df.index)
cov_df = max_cov_all_92_samples.to_frame(name='max_coverage').copy()
cov_df['_mag_id'] = _normalize_mag_id(cov_df.index)


# Step 4: Inner-join quality and coverage, apply the original thresholds,
# and sort the exclusion table exactly as in notebook cell 12.
mag_stats_df = quality_df.merge(cov_df[['_mag_id', 'max_coverage']], on='_mag_id', how='inner').copy()
if mag_stats_df.empty:
    raise ValueError('No overlapping MAG IDs between Widb and CoverM after normalization.')
mag_stats_df['transformed_coverage'] = (mag_stats_df['max_coverage'] * (mag_stats_df[comp_col] / 100.0)) * 150

# First remove MAGs passing the notebook quality mask (comp > 90 and contam < 5).
mask_hq = (mag_stats_df[comp_col] > 90) & (mag_stats_df[cont_col] < 5)
remaining_after_step1_df = mag_stats_df[~mask_hq].copy()

# Then select low-coverage MAGs from those remaining.
# Final kept set in filtered_out_mags_df: transformed_coverage < 10 after removing HQ MAGs
filtered_out_mags_df = remaining_after_step1_df[remaining_after_step1_df['transformed_coverage'] < 10].copy()

filtered_out_mags_df = filtered_out_mags_df.rename(columns={
    '_mag_id': 'MAG_ID',
    comp_col: 'completeness',
    cont_col: 'contamination'
})

filtered_out_mags_df = filtered_out_mags_df[
    ['MAG_ID', 'completeness', 'contamination', 'max_coverage', 'transformed_coverage']
].sort_values(['transformed_coverage', 'completeness', 'contamination'], ascending=[True, True, False])

print(f'Total MAGs in mag_stats_df: {mag_stats_df.shape[0]}')
print(f'HQ MAGs filtered at step 1 (comp>90 and contam<5): {mask_hq.sum()}')
print(f'Remaining after step 1: {remaining_after_step1_df.shape[0]}')
print(f'Final MAG count after step 2 (transformed_coverage < 10): {filtered_out_mags_df.shape[0]}')


# Step 5: Write the five-column TSV expected by step 8. Exclusive mode
# protects existing results; change output_fp if you need a new result file.
filtered_out_mags_df.to_csv(output_fp, sep='\t', index=False, mode='x')
print(f'Exclusion table written to: {output_fp}')
