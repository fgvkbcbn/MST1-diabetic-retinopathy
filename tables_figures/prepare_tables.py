import json
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
ROOT = Path(os.environ.get('PROJECT_ROOT', os.getcwd())).resolve()
MR_DIR = Path(os.environ.get('MR_RESULTS_DIR', ROOT / '3_Results' / '3_MR_Analysis' / 'gene_level_mr'))
POWER_CSV = Path(os.environ.get('POWER_CSV', ROOT / '3_Results' / '3_MR_Analysis' / '03_power_analysis_R13' / '03_power_by_gene.csv'))
BULK_DE = Path(os.environ.get('BULK_DE_DIR', ROOT / '3_Results' / '2_Transcriptome_Analysis' / '03_bulk_de'))
NHANES_DIR = Path(os.environ.get('NHANES_RESULTS_DIR', ROOT / '3_Results' / '1_NHANES_Analysis' / 'models'))
OUT = Path(os.environ.get('TABLE_OUTPUT_DIR', ROOT / 'supplementary_tables'))
OUT.mkdir(parents=True, exist_ok=True)
orig = pd.read_csv(MR_DIR / '01_gene_mr_summary.csv')
h_harm = pd.read_csv(MR_DIR / '01_harmonised_all.csv')
h_harm = h_harm[h_harm['mr_keep'] == True]
res_all = pd.read_csv(MR_DIR / '01_gene_mr_results.csv')
rows = []
for (_, o) in orig.iterrows():
    g = o['gene']
    sub = h_harm[h_harm['gene'] == g]
    be = sub['beta.exposure'].to_numpy(dtype=float)
    se_e = sub['se.exposure'].to_numpy(dtype=float)
    bo = sub['beta.outcome'].to_numpy(dtype=float)
    se_o = sub['se.outcome'].to_numpy(dtype=float)
    n = len(sub)
    f_i = (be / se_e) ** 2
    b_ivw = float(o['ivw_b'])
    se_ivw = float(o['ivw_se'])
    w = 1.0 / se_o ** 2
    q_val = float(np.sum(w * (bo - b_ivw * be) ** 2)) if n >= 2 else np.nan
    q_df = n - 1 if n >= 2 else np.nan
    q_p = float(stats.chi2.sf(q_val, q_df)) if n >= 2 else np.nan
    row = {'gene': g, 'n_snps': n, 'method': 'IVW (multiplicative random effects, TwoSampleMR)' if n >= 2 else 'Wald ratio', 'mean_F': float(f_i.mean()), 'median_F': float(np.median(f_i)), 'min_F': float(f_i.min()), 'max_F': float(f_i.max()), 'min_F_gt_10': bool((f_i > 10).all()), 'ivw_beta': b_ivw, 'ivw_or_recomputed': float(np.exp(b_ivw)), 'ivw_ci_low': float(np.exp(b_ivw - 1.96 * se_ivw)), 'ivw_ci_high': float(np.exp(b_ivw + 1.96 * se_ivw)), 'ivw_pval_recomputed': float(2 * stats.norm.sf(abs(b_ivw / se_ivw))), 'Q': q_val, 'Q_df': q_df, 'Q_pval': q_p, 'egger_applicable': n >= 3, 'weighted_median_applicable': n >= 3, 'loo_interpretable': n >= 3, 'ivw_or_original': np.nan, 'ivw_pval_original': np.nan, 'significant_05': np.nan, 'ivw_se': se_ivw, 'ivw_padj': float(o['ivw_padj']), 'wmedian_b': float(o['wmedian_b']), 'wmedian_se': float(o['wmedian_se']), 'wmedian_pval': float(o['wmedian_pval']), 'egger_intercept': np.nan, 'egger_se': np.nan, 'egger_pval': np.nan, 'egger_slope_b': np.nan, 'egger_slope_se': np.nan, 'egger_slope_pval': np.nan, 'egger_slope_or': np.nan, 'egger_slope_ci_low': np.nan, 'egger_slope_ci_high': np.nan, 'wmedian_or': float(np.exp(o['wmedian_b'])), 'wmedian_ci_low': float(np.exp(o['wmedian_b'] - 1.96 * o['wmedian_se'])), 'wmedian_ci_high': float(np.exp(o['wmedian_b'] + 1.96 * o['wmedian_se']))}
    rows.append(row)
base_df = pd.DataFrame(rows)
summ_sub = orig[['gene', 'n_snps', 'source', 'ivw_or', 'ivw_pval', 'significant_05']].rename(columns={'ivw_or': 'ivw_or_m', 'ivw_pval': 'ivw_pval_m', 'significant_05': 'significant_05_m'})
base_df = base_df.merge(summ_sub, on=['gene', 'n_snps'], how='left')
base_df['ivw_or_original'] = base_df['ivw_or_m']
base_df['ivw_pval_original'] = base_df['ivw_pval_m']
base_df['significant_05'] = base_df['significant_05_m']
base_df = base_df.drop(columns=['ivw_or_m', 'ivw_pval_m', 'significant_05_m'])
if POWER_CSV.exists():
    pwr = pd.read_csv(POWER_CSV).drop_duplicates(subset=['gene'])
    pcols = [c for c in pwr.columns if c in ('r2_exposure', 'F_statistic', 'power_0.05', 'power_0.10', 'power_0.20', 'detectable_effect', 'power_status')]
    base_df = base_df.merge(pwr[['gene'] + pcols], on='gene', how='left')
else:
    for c in ('r2_exposure', 'F_statistic', 'power_0.05', 'power_0.10', 'power_0.20', 'detectable_effect', 'power_status'):
        base_df[c] = np.nan
    print('Power table not found; power columns left empty. Set POWER_CSV to enable them.')
eg_rows = []
egger_ref = res_all[res_all['method'] == 'MR Egger']
for (_, r) in egger_ref.iterrows():
    sub = h_harm[h_harm['gene'] == r['gene']]
    assert len(sub) == int(r['nsnp'])
    bx = sub['beta.exposure'].to_numpy(dtype=float)
    by = sub['beta.outcome'].to_numpy(dtype=float)
    seby = sub['se.outcome'].to_numpy(dtype=float)
    sgn = np.sign(bx)
    (bx_o, by_o) = (bx * sgn, by * sgn)
    w = 1.0 / seby ** 2
    X = np.column_stack([np.ones_like(bx_o), bx_o])
    XtW = X.T * w
    cov_fe = np.linalg.inv(XtW @ X)
    beta = cov_fe @ (XtW @ by_o)
    df = len(bx_o) - 2
    ms = np.sum(w * (by_o - X @ beta) ** 2) / df
    cov = cov_fe * max(1.0, ms)
    (se_int, se_slope) = (float(np.sqrt(cov[0, 0])), float(np.sqrt(cov[1, 1])))
    p_int = float(2 * stats.t.sf(abs(beta[0] / se_int), df))
    p_slope = float(2 * stats.t.sf(abs(beta[1] / se_slope), df))
    assert abs(beta[1] - r['b']) < 1e-10
    assert abs(se_slope / r['se'] - 1) < 1e-10
    assert abs(p_slope / r['pval'] - 1) < 1e-10
    eg_rows.append({'gene': r['gene'], 'egger_intercept': float(beta[0]), 'egger_se': se_int, 'egger_pval': p_int, 'egger_slope_b': float(beta[1]), 'egger_slope_se': se_slope, 'egger_slope_pval': p_slope, 'egger_slope_or': float(np.exp(beta[1])), 'egger_slope_ci_low': float(np.exp(beta[1] - 1.96 * se_slope)), 'egger_slope_ci_high': float(np.exp(beta[1] + 1.96 * se_slope))})
eg_drop = ['egger_intercept', 'egger_se', 'egger_pval', 'egger_slope_b', 'egger_slope_se', 'egger_slope_pval', 'egger_slope_or', 'egger_slope_ci_low', 'egger_slope_ci_high']
s11 = base_df.drop(columns=eg_drop).merge(pd.DataFrame(eg_rows), on='gene', how='left')
col_order = ['gene', 'n_snps', 'method', 'mean_F', 'median_F', 'min_F', 'max_F', 'min_F_gt_10', 'ivw_beta', 'ivw_or_recomputed', 'ivw_ci_low', 'ivw_ci_high', 'ivw_pval_recomputed', 'Q', 'Q_df', 'Q_pval', 'egger_applicable', 'weighted_median_applicable', 'loo_interpretable', 'source', 'ivw_or_original', 'ivw_pval_original', 'significant_05', 'r2_exposure', 'F_statistic', 'power_0.05', 'power_0.10', 'power_0.20', 'detectable_effect', 'power_status', 'ivw_se', 'ivw_padj', 'wmedian_b', 'wmedian_se', 'wmedian_pval', 'egger_intercept', 'egger_se', 'egger_pval', 'egger_slope_b', 'egger_slope_se', 'egger_slope_pval', 'egger_slope_or', 'egger_slope_ci_low', 'egger_slope_ci_high', 'wmedian_or', 'wmedian_ci_low', 'wmedian_ci_high']
s11 = s11.sort_values('gene')[col_order].reset_index(drop=True)
assert len(s11) == 372
s11.to_csv(OUT / 'Table_S11_MR_per_gene_report.csv', index=False)
mst1_row = s11[s11['gene'] == 'MST1'].iloc[0]
print('MST1 IVW OR:', mst1_row['ivw_or_recomputed'], 'Egger intercept P range:', s11['egger_pval'].min(), s11['egger_pval'].max())
A = pd.read_csv(BULK_DE / '03_de_fullmodel.csv')
R = pd.read_csv(BULK_DE / '03_de_retina.csv')
E = pd.read_csv(BULK_DE / '03_de_endothelial.csv')
I = pd.read_csv(BULK_DE / '03_de_interaction.csv')

def is_deg(df):
    return (df['padj'] < 0.05) & (df['log2FoldChange'].abs() > 0.5)
(mA, mR, mE) = (A.set_index('gene'), R.set_index('gene'), E.set_index('gene'))
common = mA.index.intersection(mR.index).intersection(mE.index)
lfc = pd.DataFrame({'A': mA.loc[common, 'log2FoldChange'], 'R': mR.loc[common, 'log2FoldChange'], 'E': mE.loc[common, 'log2FoldChange']})
sA = set(A.loc[is_deg(A), 'gene'])
sR = set(R.loc[is_deg(R), 'gene'])
sE = set(E.loc[is_deg(E), 'gene'])
upA = set(A.loc[is_deg(A) & (A['log2FoldChange'] > 0), 'gene'])
dnA = set(A.loc[is_deg(A) & (A['log2FoldChange'] < 0), 'gene'])
upR = set(R.loc[is_deg(R) & (R['log2FoldChange'] > 0), 'gene'])
dnR = set(R.loc[is_deg(R) & (R['log2FoldChange'] < 0), 'gene'])
upE = set(E.loc[is_deg(E) & (E['log2FoldChange'] > 0), 'gene'])
dnE = set(E.loc[is_deg(E) & (E['log2FoldChange'] < 0), 'gene'])
jA = mA.loc[list(sA)][['gene_symbol', 'log2FoldChange', 'padj']].join(mR[['log2FoldChange', 'padj']], rsuffix='_R').join(mE[['log2FoldChange', 'padj']], rsuffix='_E')
concR = int((np.sign(mA.loc[list(sA & sR), 'log2FoldChange']) == np.sign(mR.loc[list(sA & sR), 'log2FoldChange'])).sum())
concE = int((np.sign(mA.loc[list(sA & sE), 'log2FoldChange']) == np.sign(mE.loc[list(sA & sE), 'log2FoldChange'])).sum())
summary_rows = [('Samples (design / fraction)', '33 (18 whole retina + 15 endothelial-enriched)', '18 whole retina', '15 endothelial-enriched'), ('DESeq2 design', '~ tissue + time_point + condition', '~ time_point + condition', '~ time_point + condition'), ('DEG threshold', '|shrunk log2FC| > 0.5 and BH FDR < 0.05', '|shrunk log2FC| > 0.5 and BH FDR < 0.05', '|shrunk log2FC| > 0.5 and BH FDR < 0.05'), ('Total DEGs', str(len(sA)), str(len(sR)), str(len(sE))), ('Upregulated / downregulated DEGs', f'{len(upA)} / {len(dnA)}', f'{len(upR)} / {len(dnR)}', f'{len(upE)} / {len(dnE)}'), ('DEGs shared with design A (same direction)', f'{len(sA)} (reference)', f'{len(sA & sR)} ({len(upA & upR)} up, {len(dnA & dnR)} down)', f'{len(sA & sE)} ({len(upA & upE)} up, {len(dnA & dnE)} down)'), ('Direction agreement of design A DEGs (log2FC sign)', 'Reference', f"{int((np.sign(jA['log2FoldChange']) == np.sign(jA['log2FoldChange_R'])).sum())} of {len(sA)} ({100 * (np.sign(jA['log2FoldChange']) == np.sign(jA['log2FoldChange_R'])).mean():.1f}%)", f"{int((np.sign(jA['log2FoldChange']) == np.sign(jA['log2FoldChange_E'])).sum())} of {len(sA)} ({100 * (np.sign(jA['log2FoldChange']) == np.sign(jA['log2FoldChange_E'])).mean():.1f}%)"), ('Shared-threshold DEGs with concordant sign', 'Reference', f'{concR} of {len(sA & sR)} ({100 * concR / len(sA & sR):.0f}%)', f'{concE} of {len(sA & sE)} ({100 * concE / len(sA & sE):.0f}%)'), ('Genome-wide log2FC Pearson correlation with design A', '1.000 (reference)', f"{lfc['A'].corr(lfc['R']):.3f}", f"{lfc['A'].corr(lfc['E']):.3f}"), ('Genome-wide log2FC Spearman correlation with design A', '1.000 (reference)', f"{lfc['A'].corr(lfc['R'], method='spearman'):.3f}", f"{lfc['A'].corr(lfc['E'], method='spearman'):.3f}"), ('Interaction test ~ tissue*condition + time_point', '0 condition-by-fraction terms with FDR < 0.05 and |log2FC| > 0.5', 'Not applicable', 'Not applicable')]
s25 = pd.DataFrame(summary_rows, columns=['Metric', 'Design A combined', 'Design B whole retina', 'Design B endothelial-enriched'])
s25.to_csv(OUT / 'Table_S25_bulk_stratification_summary.csv', index=False)
key_syms = ['Cacna1b', 'Kcnq2', 'Scn2a', 'Shh', 'Gli1', 'Ptch1', 'Hhip', 'Smo', 'Rest', 'Ezh2', 'Suz12', 'Mst1', 'Mst1r', 'Irs2', 'Cryaa', 'Crybb2', 'Crygc', 'Crygs']
krows = []
for sym in key_syms:
    hit = mA[mA['gene_symbol'] == sym]
    if not len(hit):
        continue
    g = hit.index[0]
    row = {'gene_symbol': sym, 'ensembl_id': g}
    for (tag, m) in [('A_all33', mA), ('B_whole_retina', mR), ('B_endothelial', mE)]:
        r = m.loc[g]
        (l, se) = (float(r['log2FoldChange']), float(r['lfcSE']))
        row[f'{tag}_log2FC'] = l
        row[f'{tag}_CI95_low'] = l - 1.96 * se
        row[f'{tag}_CI95_high'] = l + 1.96 * se
        row[f'{tag}_P'] = r['pvalue']
        row[f'{tag}_FDR'] = r['padj']
    krows.append(row)
s26 = pd.DataFrame(krows)
s26.to_csv(OUT / 'Table_S26_key_genes_by_stratum.csv', index=False)
photo = pd.read_csv(NHANES_DIR / 'nhanes_photographic_sensitivity.csv')
univ_n = photo[photo['model'].str.startswith('photo_univariable') & (photo['term'] != '(Intercept)')]
s27_rows = [('Analytic cohort (1999-March 2020, age >=40, diabetes)', 'Self-reported DR (DIQ080)', 7197, 1606, 'Baseline analytic sample; all covariate patterns included via MICE (m = 10)', 'Pooled models use n = 7,197 after MICE'), ('VIF collinearity screening subset', 'Self-reported DR (DIQ080)', 4151, None, 'Complete cases for all six VIF-screened exposures (no imputation)', 'Used only for VIF collinearity screening, NOT as a model sample'), ('Univariable and model 2 models', 'Self-reported DR (DIQ080)', 7197, 1606, "MICE (m = 10), estimates pooled by Rubin's rules", 'Same n = 7,197 for every exposure'), ('Prespecified model 3 and primary M3R', 'Self-reported DR (DIQ080)', 7197, 1606, "MICE (m = 10), estimates pooled by Rubin's rules", 'Model 3 excludes Hb and Hct; M3R retains Hb and excludes Hct only'), ('Extended-confounder model (M4)', 'Self-reported DR (DIQ080)', 7197, 1606, "MICE (m = 10), estimates pooled by Rubin's rules", 'Adds duration, insulin, glucose drugs, BP/antihypertensives, BMI, smoking, INDFMPIR, eGFR, log UACR; attenuation reflects adjustment, not sample change')]
for (_, r) in univ_n.iterrows():
    s27_rows.append((f"Photographic univariable ({r['term']})", 'Photographic DR (OPDURL4 >=2), 2005-2008', int(r['n']), None, 'Complete case (no imputation) for this exposure plus survey/outcome design variables', f"Varies by exposure missingness ({r['term']})"))
s27_rows.append(('Photographic M3R (photo_fully_adjusted)', 'Photographic DR (OPDURL4 >=2), 2005-2008', int(photo[photo.model == 'photo_fully_adjusted']['n'].iloc[0]), None, 'Complete case (no imputation) for M3R predictors', '873 gradable-image participants minus 116 missing M3R predictors = 757'))
s27_rows.append(('Photographic extended model (M4 without renal indices)', 'Photographic DR (OPDURL4 >=2), 2005-2008', int(photo[photo.model == 'photo_extended']['n'].iloc[0]), None, 'Complete case (no imputation) for extended predictors excluding eGFR/log UACR (script: M4b formula)', 'Additional covariate missingness reduces 757 to 458'))
s27 = pd.DataFrame(s27_rows, columns=['Analysis / model', 'Outcome and cycles', 'Model sample size (n)', 'Self-reported DR cases', 'Missing-data handling', 'Reason for sample size / note'])
s27.to_csv(OUT / 'Table_S27_NHANES_sample_sizes.csv', index=False)
ref = {'s11_mst1': {'or': float(mst1_row['ivw_or_recomputed']), 'ci_low': float(mst1_row['ivw_ci_low']), 'ci_high': float(mst1_row['ivw_ci_high']), 'p': float(mst1_row['ivw_pval_original']), 'fdr': float(mst1_row['ivw_padj']), 'egger_intercept': float(mst1_row['egger_intercept']), 'egger_se': float(mst1_row['egger_se']), 'egger_p': float(mst1_row['egger_pval']), 'wmedian_or': float(mst1_row['wmedian_or']), 'wmedian_ci_low': float(mst1_row['wmedian_ci_low']), 'wmedian_ci_high': float(mst1_row['wmedian_ci_high']), 'wmedian_p': float(mst1_row['wmedian_pval'])}, 'mr_five': [], 's11_counts': {'egger_n': int(s11['egger_applicable'].sum()), 'egger_p_lt_05': int((s11['egger_pval'] < 0.05).sum())}}
orig_m = orig.set_index('gene')
for g in ['AGPAT1', 'MST1', 'CKB', 'F2RL3', 'STIM2']:
    r = orig_m.loc[g]
    ref['mr_five'].append({'gene': g, 'n_snps': int(r['n_snps']), 'or': float(np.exp(r['ivw_b'])), 'ci_low': float(np.exp(r['ivw_b'] - 1.96 * r['ivw_se'])), 'ci_high': float(np.exp(r['ivw_b'] + 1.96 * r['ivw_se'])), 'p': float(r['ivw_pval']), 'fdr': float(r['ivw_padj'])})
ref['key_genes'] = {}
for (_, r) in s26.iterrows():
    ref['key_genes'][r['gene_symbol']] = {k: None if pd.isna(r[k]) else float(r[k]) for k in s26.columns if k not in ('gene_symbol', 'ensembl_id')}
ref['bulk_strata'] = {'r_pearson_AR': float(lfc['A'].corr(lfc['R'])), 'r_pearson_AE': float(lfc['A'].corr(lfc['E'])), 'spearman_AR': float(lfc['A'].corr(lfc['R'], method='spearman')), 'spearman_AE': float(lfc['A'].corr(lfc['E'], method='spearman'))}
json.dump(ref, open(OUT / 'summary_estimates.json', 'w'), indent=2)
print('Supporting tables saved to', OUT)
