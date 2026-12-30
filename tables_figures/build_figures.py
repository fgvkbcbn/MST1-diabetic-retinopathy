import os
import textwrap
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image
ROOT = Path(os.environ.get('PROJECT_ROOT', os.getcwd())).resolve()
NHANES_DIR = Path(os.environ.get('NHANES_RESULTS_DIR', ROOT / '3_Results' / '1_NHANES_Analysis' / 'models'))
COLOC_DIR = Path(os.environ.get('COLOC_RESULTS_DIR', ROOT / '3_Results' / '3_MR_Analysis' / 'colocalization'))
TABLE_DIR = Path(os.environ.get('TABLE_OUTPUT_DIR', ROOT / 'supplementary_tables'))
CELLCHAT_DIR = Path(os.environ.get('CELLCHAT_DIR', ROOT / '3_Results' / '2_Transcriptome_Analysis' / '07_cellchat'))
CELLCHAT_PLOT_DIR = Path(os.environ.get('CELLCHAT_PLOT_DIR', ROOT / '4_Figures' / '2_Transcriptome_Analysis' / '07_cellchat'))
WGCNA_FIG_DIR = Path(os.environ.get('WGCNA_FIG_DIR', ROOT / '4_Figures' / '2_Transcriptome_Analysis' / '05_wgcna'))
SCRNA_META_DIR = Path(os.environ.get('SCRNA_META_DIR', ROOT / '3_Results' / '2_Transcriptome_Analysis' / '02_scrna_preprocess'))
TF_ENRICHR_CSV = Path(os.environ.get('TF_ENRICHR_CSV', ROOT / '3_Results' / '2_Transcriptome_Analysis' / 'tf_enrichment' / 'enrichR_574_query_targets.csv'))
FIG = Path(os.environ.get('FIGURE_OUTPUT_DIR', ROOT / 'figures'))
FIG.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.titlesize': 11, 'axes.labelsize': 10, 'axes.spines.top': False, 'axes.spines.right': False})
(RED, BLUE, GREY, DARK, TEAL) = ('#C0392B', '#2471A3', '#7F8C8D', '#2C3E50', '#1F8A70')

def save_exact(fig, name, ratio, dpi=300, tiff_name=None):
    tmp = FIG / (name + '_raw.png')
    fig.savefig(tmp, dpi=dpi, facecolor='white')
    plt.close(fig)
    im = Image.open(tmp).convert('RGB')
    w = im.size[0]
    h = int(round(w / ratio))
    im = im.resize((w, h), Image.LANCZOS)
    tmp.unlink()
    png = FIG / (name + '.png')
    im.save(png, dpi=(dpi, dpi))
    if tiff_name:
        im.save(FIG / (tiff_name + '.tiff'), compression='tiff_lzw', dpi=(300, 300))
    print(f'  {png.name}: {im.size} ratio={w / h:.4f} (target {ratio:.4f})')

def fig2():
    de = pd.read_csv(ROOT / '3_Results/2_Transcriptome_Analysis/03_bulk_de/03_de_fullmodel.csv')
    ora = pd.read_csv(ROOT / '3_Results/2_Transcriptome_Analysis/06_enrichment/06_ora_go_bp.csv')
    gsea = pd.read_csv(ROOT / '3_Results/2_Transcriptome_Analysis/06_enrichment/06_gsea_go_bp.csv')
    tf = pd.read_csv(TF_ENRICHR_CSV)
    d = de.dropna(subset=['padj']).copy()
    up_d = d[(d.log2FoldChange > 0.5) & (d.padj < 0.05)]
    dn_d = d[(d.log2FoldChange < -0.5) & (d.padj < 0.05)]
    assert len(up_d) == 673 and len(dn_d) == 117
    sig = gsea[gsea['p.adjust'] < 0.05]
    up_g = sig[sig.NES > 0].sort_values('NES', ascending=False).head(6)
    dn_g = sig[sig.NES < 0].sort_values('NES', ascending=False)
    assert len(dn_g) == 6
    sel_g = pd.concat([up_g, dn_g], ignore_index=True).sort_values('NES', ascending=False).reset_index(drop=True)
    tf_order = ['SUZ12 CHEA', 'REST CHEA', 'REST ENCODE', 'EZH2 CHEA', 'SUZ12 ENCODE', 'EZH2 ENCODE']
    tf_sub = tf.set_index('Term').loc[tf_order].reset_index()
    ratio = 12.0 / 13.4
    fig = plt.figure(figsize=(12.0, 13.4), dpi=300)
    axA = fig.add_axes([0.09, 0.795, 0.88, 0.16])
    ns_d = d[~((d.padj < 0.05) & (d.log2FoldChange.abs() > 0.5))]
    axA.scatter(ns_d.log2FoldChange, -np.log10(ns_d.padj), s=3, c='#D0D3D4', alpha=0.45, linewidths=0, zorder=1)
    axA.scatter(up_d.log2FoldChange, -np.log10(up_d.padj), s=5, c=RED, alpha=0.6, linewidths=0, zorder=2)
    axA.scatter(dn_d.log2FoldChange, -np.log10(dn_d.padj), s=5, c=BLUE, alpha=0.7, linewidths=0, zorder=2)
    axA.axvline(0.5, color='#7F8C8D', ls='--', lw=0.9, zorder=3)
    axA.axvline(-0.5, color='#7F8C8D', ls='--', lw=0.9, zorder=3)
    axA.axhline(-np.log10(0.05), color='#7F8C8D', ls='--', lw=0.9, zorder=3)
    top_lab = d[(d.padj < 0.05) & (d.log2FoldChange.abs() > 0.5)].sort_values('padj').head(10).copy()
    axA.set_ylim(-0.8, max(-np.log10(d.padj)) * 1.25)
    axA.set_xlim(min(d.log2FoldChange) - 0.5, max(d.log2FoldChange) + 0.5)
    leg_a = [Line2D([0], [0], marker='o', ls='', ms=6, color=RED, label=f'Upregulated (n = {len(up_d)})'), Line2D([0], [0], marker='o', ls='', ms=6, color=BLUE, label=f'Downregulated (n = {len(dn_d)})'), Line2D([0], [0], marker='o', ls='', ms=6, color='#D0D3D4', label='Not significant')]
    leg_a_obj = axA.legend(handles=leg_a, loc='upper left', frameon=True, facecolor='white', edgecolor='#CCCCCC', framealpha=1.0, fontsize=8.5)
    axA.set_xlabel('Shrunk log2 fold change (diabetic vs control)', fontsize=10)
    axA.set_ylabel('-log10(BH FDR)', fontsize=10)
    axA.set_title('Differential expression: diabetic vs control (DESeq2 design A; |log2FC| > 0.5, BH FDR < 0.05)', loc='left', fontsize=10.5)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    top_lab = top_lab.reset_index(drop=True)
    y_slots = np.linspace(25.4, 6.8, len(top_lab))
    placed_boxes = [leg_a_obj.get_window_extent(renderer=renderer).expanded(1.02, 1.05)]
    placed_texts = []
    for (i, r) in top_lab.iterrows():
        gx = float(r.log2FoldChange)
        gy = float(-np.log10(r.padj))
        sym = r.gene_symbol if isinstance(r.gene_symbol, str) and r.gene_symbol else r.gene
        t = axA.annotate(sym, xy=(gx, gy), xytext=(1.84, y_slots[i]), fontsize=8.4, fontstyle='italic', ha='left', va='center', zorder=6, arrowprops=dict(arrowstyle='-', color='#7F8C8D', lw=0.6, shrinkA=2, shrinkB=3))
        placed_texts.append(t)
    fig.canvas.draw()
    ax_bb = axA.get_window_extent(renderer=renderer)
    from matplotlib.text import Text as _Text
    for (i, t) in enumerate(placed_texts):
        bb = _Text.get_window_extent(t, renderer=renderer)
        assert bb.x0 >= ax_bb.x0 and bb.x1 <= ax_bb.x1 and (bb.y0 >= ax_bb.y0) and (bb.y1 <= ax_bb.y1), f'Label {i} out of bounds'
        assert not bb.expanded(1.03, 1.2).overlaps(placed_boxes[0]), f'Label {i} overlaps legend'
        placed_boxes.append(bb)
    fig.canvas.draw()
    tbs = [_Text.get_window_extent(t, renderer=renderer).expanded(1.03, 1.12) for t in placed_texts]
    for i in range(len(tbs)):
        for j in range(i + 1, len(tbs)):
            assert not tbs[i].overlaps(tbs[j]), f'Volcano labels {i} and {j} overlap'
    axA.text(-0.065, 1.06, 'A', transform=axA.transAxes, fontsize=14, fontweight='bold')
    axB = fig.add_axes([0.29, 0.525, 0.49, 0.195])
    b = ora.head(10).sort_values('p.adjust', ascending=False).reset_index(drop=True)
    yb = np.arange(len(b))
    negl = -np.log10(b['p.adjust'])
    scb = axB.scatter(b.FoldEnrichment, yb, s=b.Count * 6.5, c=negl, cmap='coolwarm', vmin=negl.min() - 3, vmax=negl.max(), edgecolors='white', linewidths=0.8, zorder=3)
    axB.set_yticks(yb, [textwrap.fill(s, 28) for s in b.Description], fontsize=8.2)
    axB.set_xlim(min(b.FoldEnrichment) - 1.2, max(b.FoldEnrichment) + 1.4)
    axB.set_ylim(-0.8, len(b) - 0.2)
    axB.set_xlabel('Fold enrichment', fontsize=9.5)
    axB.set_title('GO biological process ORA of upregulated DEGs (top 10 terms by BH FDR)', loc='left', fontsize=10, pad=8)
    axB.grid(axis='x', color='#EFEFEF', lw=0.6, zorder=0)
    axB.text(-0.44, 1.05, 'B', transform=axB.transAxes, fontsize=14, fontweight='bold')
    cbar_ax = fig.add_axes([0.8, 0.525, 0.012, 0.195])
    cb = fig.colorbar(scb, cax=cbar_ax)
    cb.set_label('-log10(BH FDR)', fontsize=8.5)
    cb.ax.tick_params(labelsize=8)
    axS = fig.add_axes([0.835, 0.525, 0.15, 0.195])
    axS.axis('off')
    axS.set_xlim(0, 1)
    axS.set_ylim(0, 1)
    axS.text(0.05, 0.95, 'Gene count', fontsize=8.5, fontweight='bold', va='top')
    for (k, sz) in enumerate([15, 30, 50, 68]):
        yy = 0.76 - k * 0.21
        axS.scatter([0.18], [yy], s=sz * 6.5, c='#B0BEC5', alpha=0.8, edgecolors='white', linewidths=0.8)
        axS.text(0.45, yy, str(sz), fontsize=8.2, va='center')
    axC = fig.add_axes([0.385, 0.255, 0.585, 0.2])
    yc = np.arange(len(sel_g))
    colors_c = [RED if v > 0 else BLUE for v in sel_g.NES]
    axC.barh(yc, sel_g.NES, height=0.64, color=colors_c, alpha=0.88, zorder=3)
    axC.axvline(0, color='black', lw=0.9, zorder=4)
    labels_c = [textwrap.fill(s, width=44, break_long_words=False, break_on_hyphens=False) for s in sel_g.Description]
    axC.set_yticks(yc, labels_c, fontsize=7.4, linespacing=1.12)
    axC.invert_yaxis()
    axC.set_xlim(-3.0, 3.85)
    axC.set_xticks([-2, -1, 0, 1, 2])
    axC.set_xlabel('Normalized enrichment score (NES; negative = lower in diabetic, positive = higher)', fontsize=9.5)
    for (i, r) in sel_g.iterrows():
        nes = float(r.NES)
        if nes > 0:
            axC.text(nes + 0.06, i, f'+{nes:.2f}', va='center', ha='left', fontsize=8.0, color=RED, fontweight='bold')
        else:
            axC.text(nes - 0.06, i, f'{nes:.2f}', va='center', ha='right', fontsize=8.0, color=BLUE, fontweight='bold')
        axC.text(3.12, i, f"{r['p.adjust']:.4f}", va='center', ha='left', fontsize=8.0)
    axC.text(3.12, -0.88, 'BH FDR', va='center', ha='left', fontsize=8.2, fontweight='bold')
    axC.set_ylim(len(sel_g) - 0.5, -1.3)
    axC.grid(axis='x', color='#F0F0F0', lw=0.6, zorder=0)
    axC.set_title('GSEA GO:BP: top six upregulated (by NES) and all six downregulated significant sets (BH FDR < 0.05)', loc='left', fontsize=10, pad=10)
    leg_c = [Patch(facecolor=RED, alpha=0.88, label='Upregulated in diabetic'), Patch(facecolor=BLUE, alpha=0.88, label='Downregulated in diabetic')]
    axC.legend(handles=leg_c, loc='lower left', bbox_to_anchor=(0.0, -0.32), ncol=2, frameon=False, fontsize=8.5)
    axC.text(-0.62, 1.09, 'C', transform=axC.transAxes, fontsize=14, fontweight='bold')
    fig.canvas.draw()
    ylabs = axC.get_yticklabels()
    ybs = [lb.get_window_extent(renderer=renderer) for lb in ylabs]
    assert min((b.x0 for b in ybs)) >= 0.008 * fig.bbox.width, f'C label left overflow: {min((b.x0 for b in ybs))}'
    for i in range(len(ybs)):
        for j in range(i + 1, len(ybs)):
            assert not ybs[i].expanded(1.0, 1.08).overlaps(ybs[j]), f'C labels {i},{j} overlap'
    axD = fig.add_axes([0.21, 0.035, 0.76, 0.125])
    yd = np.arange(len(tf_sub))
    neg_t = -np.log10(tf_sub['Adjusted.P.value'].clip(lower=1e-300))
    cols_d = [RED if 'SUZ12' in t else DARK if 'REST' in t else '#E67E22' for t in tf_sub.Term]
    axD.barh(yd, neg_t, height=0.64, color=cols_d, alpha=0.92, zorder=3)
    axD.set_yticks(yd, tf_sub.Term, fontsize=8.8, fontweight='bold')
    axD.invert_yaxis()
    axD.set_xlim(0, 66)
    for (i, r) in tf_sub.iterrows():
        p = float(r['Adjusted.P.value'])
        pstr = f'{p:.2e}' if p < 0.01 else f'{p:.2f}'
        lab_x = max(neg_t.iloc[i] + 0.6, 0.6)
        axD.text(lab_x, i, f'overlap {r.Overlap}, adj.P = {pstr}', va='center', ha='left', fontsize=8.0)
    axD.set_xlabel('-log10(adjusted P) from enrichR ENCODE/ChEA Consensus library', fontsize=9.5)
    axD.set_title('Transcription factor target enrichment among 574 upregulated DEGs (expressed-gene filter)', loc='left', fontsize=10, pad=8)
    leg_d = [Patch(facecolor=RED, label='SUZ12 target sets'), Patch(facecolor=DARK, label='REST target sets'), Patch(facecolor='#E67E22', label='EZH2 target sets')]
    axD.legend(handles=leg_d, loc='lower right', frameon=True, facecolor='white', edgecolor='#CCCCCC', framealpha=1.0, fontsize=8.0, title='Library (transcription factor)', title_fontsize=8.0)
    axD.text(-0.18, 1.05, 'D', transform=axD.transAxes, fontsize=14, fontweight='bold')
    save_exact(fig, 'Fig2_Transcriptome', ratio, tiff_name='Fig2_Transcriptome')

def fig1():
    three = pd.read_csv(NHANES_DIR / 'nhanes_three_model_table.csv')
    rev = pd.read_csv(NHANES_DIR / 'nhanes_revised_models.csv')
    photo = pd.read_csv(NHANES_DIR / 'nhanes_photographic_sensitivity.csv')
    labels = {'HbA1c': 'HbA1c (per 1 %-point)', 'Creatinine': 'Creatinine (per 1 mg/dL)', 'UricAcid': 'Uric acid (per 1 mg/dL)', 'DBP': 'Diastolic BP (per 1 mmHg)', 'Hemoglobin': 'Hemoglobin (per 1 g/dL)'}
    EXPS = ['HbA1c', 'Creatinine', 'UricAcid', 'DBP', 'Hemoglobin']
    ratio = 5.768 / 1.936
    fig = plt.figure(figsize=(17.0, 17.0 / ratio), dpi=300)
    axes = [fig.add_axes([0.13, 0.17, 0.2, 0.64]), fig.add_axes([0.445, 0.17, 0.22, 0.64]), fig.add_axes([0.8, 0.17, 0.18, 0.64])]
    a = rev[rev.model == 'M3_retain_haemoglobin'].set_index('term')
    for (i, e) in enumerate(EXPS):
        r = a.loc[e]
        c = RED if r.FDR < 0.05 else GREY
        axes[0].plot([r.CI_low, r.CI_high], [i, i], color=c, lw=2)
        axes[0].scatter(r.OR, i, s=55, color=c, zorder=3)
        lab = f'{r.FDR:.1e}' if r.FDR < 0.001 else f'{r.FDR:.3f}'
        axes[0].text(2.05, i, lab, va='center', fontsize=8, color=c)
    axes[0].axvline(1, ls='--', color='black', lw=1)
    axes[0].set_yticks(range(len(EXPS)), [labels[e] for e in EXPS])
    axes[0].invert_yaxis()
    axes[0].set_xscale('log')
    axes[0].set_xlim(0.7, 4.6)
    axes[0].set_xticks([0.75, 1, 1.5, 2, 3])
    axes[0].set_xticklabels(['0.75', '1', '1.5', '2', '3'])
    from matplotlib.ticker import NullFormatter
    axes[0].xaxis.set_minor_formatter(NullFormatter())
    axes[0].set_xlabel('Odds ratio (95% CI), log scale')
    axes[0].set_title('M3R: primary self-reported DR\n1999-2020, MICE n = 7,197\n(Right numbers: FDR)', fontsize=10, linespacing=1.15)
    models = ['1_univariable', '2_age_sex_race_cycle_adjusted', '3_fully_adjusted']
    mlab = ['Univariable', 'Age/sex/race/cycle-adjusted', 'Model 3 (excl. Hb & Hct)']
    mk = ['o', 's', '^']
    for (j, (mo, lb, mm)) in enumerate(zip(models, mlab, mk)):
        sub = three[three.Model == mo].set_index('Variable')
        vals = [sub.loc[e, 'OR'] for e in EXPS[:4]]
        lo = [sub.loc[e, 'CI_lower'] for e in EXPS[:4]]
        hi = [sub.loc[e, 'CI_upper'] for e in EXPS[:4]]
        axes[1].errorbar(vals, np.arange(4) + (j - 1) * 0.2, xerr=[np.array(vals) - np.array(lo), np.array(hi) - np.array(vals)], fmt=mm, label=lb, capsize=2, ms=5, lw=1.2)
    axes[1].axvline(1, ls='--', color='black', lw=1)
    axes[1].set_yticks(range(4), [labels[e] for e in EXPS[:4]])
    axes[1].invert_yaxis()
    axes[1].set_xlim(0.92, 1.86)
    axes[1].set_xlabel('Odds ratio (95% CI), linear scale')
    axes[1].legend(fontsize=7.5, frameon=False, loc='center right')
    axes[1].set_title('Three nested models, self-reported DR\nMICE n = 7,197 (revised weights)', fontsize=10, linespacing=1.25)
    pf = photo[photo.model == 'photo_fully_adjusted'].set_index('term')
    for (i, e) in enumerate(EXPS):
        r = pf.loc[e]
        c = RED if r.FDR < 0.05 else GREY
        axes[2].plot([r.CI_low, r.CI_high], [i, i], color=c, lw=2)
        axes[2].scatter(r.OR, i, s=55, color=c, zorder=3)
    axes[2].axvline(1, ls='--', color='black', lw=1)
    axes[2].set_yticks(range(len(EXPS)), [labels[e] for e in EXPS])
    axes[2].invert_yaxis()
    axes[2].set_xlim(0.62, 2.62)
    axes[2].set_xticks([0.75, 1, 1.5, 2, 2.5])
    axes[2].set_xlabel('Odds ratio (95% CI), linear scale')
    axes[2].set_title('Photographic DR sensitivity (M3R)\n2005-2008 complete case, n = 757 of 873', fontsize=10.5)
    for (ax, s_) in zip(axes, 'ABC'):
        ax.text(-0.06, 1.1, s_, transform=ax.transAxes, fontsize=15, fontweight='bold')
    fig.text(0.5, 0.025, 'Red: FDR < 0.05 in panels A and C (Benjamini-Hochberg); gray: FDR >= 0.05.', ha='center', fontsize=9)
    save_exact(fig, 'Fig1_NHANES_Composite', ratio, tiff_name='Fig1_NHANES_Composite')

def fig3():
    cor = pd.read_csv(ROOT / '3_Results/2_Transcriptome_Analysis/05_wgcna/05_module_trait_correlation.csv', index_col=0)
    p = pd.read_csv(ROOT / '3_Results/2_Transcriptome_Analysis/05_wgcna/05_module_trait_pvalue.csv', index_col=0)
    top = Image.open(WGCNA_FIG_DIR / '05_dendrogram.png').convert('RGB')
    ratio = 5.0 / 5.611
    fig = plt.figure(figsize=(10.0, 10.0 / ratio), dpi=300)
    axA = fig.add_axes([0.03, 0.705, 0.94, 0.265])
    axA.imshow(top)
    axA.axis('off')
    fig.text(0.012, 0.975, 'A', fontsize=16, fontweight='bold', va='top')
    ax = fig.add_axes([0.17, 0.07, 0.68, 0.56])
    order = ['MEblack', 'MEblue', 'MEbrown', 'MEgreen', 'MEgrey', 'MEpink', 'MEred', 'MEturquoise', 'MEyellow']
    c = cor.loc[order].copy()
    pv = p.loc[order].copy()
    c.columns = ['Diabetic Status', 'Retina Tissue', 'Time (3 months)', 'Time (6 months)']
    pv.columns = c.columns
    im = ax.imshow(c.values, cmap='RdBu_r', vmin=-1, vmax=1, aspect='auto')
    for i in range(c.shape[0]):
        for j in range(c.shape[1]):
            v = c.values[i, j]
            pval = pv.values[i, j]
            stars = '***' if pval < 0.001 else '**' if pval < 0.01 else '*' if pval < 0.05 else ''
            v_show = 0.0 if abs(v) < 0.005 else v
            txt = f'{v_show:.2f}{stars}'
            ax.text(j, i, txt, ha='center', va='center', color='white' if abs(v) > 0.62 else 'black', fontsize=9.5, fontweight='bold')
    ax.set_xticks(range(4), c.columns, fontsize=9.5)
    ax.set_yticks(range(len(order)), [s[2:].capitalize() if s != 'MEgrey' else 'Grey' for s in order], fontsize=9.5)
    for (s_i, col) in enumerate(['black', 'blue', 'saddlebrown', 'green', 'grey', 'pink', 'red', 'turquoise', 'gold']):
        ax.get_yticklabels()[s_i].set_color('white' if col in ('blue', 'red', 'green', 'saddlebrown') else 'black')
    for lbl in ax.get_yticklabels():
        lbl.set_color('black')
    ax.set_title('Module-trait correlations (values: correlation; stars: nominal P)', fontsize=10.5, pad=10)
    cbar = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03)
    cbar.set_label('Pearson correlation')
    ax.text(-0.15, 1.04, 'B', transform=ax.transAxes, fontsize=16, fontweight='bold')
    fig.text(0.5, 0.015, '*P < 0.05; **P < 0.01; ***P < 0.001 (unadjusted correlations across 33 samples; Retina Tissue = fraction indicator).', ha='center', fontsize=8)
    save_exact(fig, 'Fig3_WGCNA', ratio, tiff_name='Fig3_WGCNA')

def fig4():
    u = pd.read_csv(SCRNA_META_DIR / 'cell_umap_metadata.csv')
    d = pd.read_csv(SCRNA_META_DIR / 'celltype_proportions_log2fc.csv')
    ratio = 5.768 / 7.251
    fig = plt.figure(figsize=(10.0, 10.0 / ratio), dpi=300)
    axA = fig.add_axes([0.1, 0.62, 0.58, 0.34])
    COL = {'Amacrine': '#E74C3C', 'Astrocyte': '#8E6C4A', 'Bipolar': '#3498DB', 'Cones': '#E67E22', 'Endothelial': '#E91E63', 'Horizontal': '#00BCD4', 'Microglia': '#9B59B6', 'Muller': '#27AE60', 'Pericyte': '#16A085', 'Rods': '#F5C518', 'Unassigned': '#BDBDBD'}
    ANCHOR = {'Rods': (-3.6, 5.3), 'Cones': (-5.6, -7.1), 'Bipolar': (7.0, -1.9), 'Microglia': (10.1, -4.7), 'Unassigned': (11.3, 2.1), 'Muller': (1.5, -5.0), 'Amacrine': (7.3, -7.35), 'Astrocyte': (4.7, -10.9), 'Horizontal': (10.0, -9.5), 'Pericyte': (0.0, -14.5), 'Endothelial': (1.0, -16.6)}
    ORDER = ['Rods', 'Cones', 'Muller', 'Microglia', 'Bipolar', 'Pericyte', 'Endothelial', 'Astrocyte', 'Amacrine', 'Horizontal', 'Unassigned']
    for ct in ORDER:
        sub = u[u.cell_type == ct]
        axA.scatter(sub.umap_1, sub.umap_2, s=1.3 if ct != 'Unassigned' else 2.6, c=COL[ct], linewidths=0, rasterized=True, zorder=1 if ct == 'Unassigned' else 2, alpha=0.95)
    for (ct, (x, y)) in ANCHOR.items():
        axA.text(x, y, 'Müller glia' if ct == 'Muller' else ct, fontsize=9.5, ha='center', va='center')
    axA.set_xlim(-15.5, 15.5)
    axA.set_ylim(-17.6, 8.8)
    axA.set_xticks([-10, 0, 10])
    axA.set_yticks([-10, 0])
    axA.set_xlabel('umap_1')
    axA.set_ylabel('umap_2')
    axA.set_title('Retinal cell types (scRNA-seq, 3-month time point)', loc='left', fontsize=11)
    axA.spines['top'].set_visible(True)
    axA.spines['right'].set_visible(True)
    handles = [Line2D([], [], marker='o', ls='', ms=5, color=COL[c_], label=('Müller glia' if c_ == 'Muller' else c_) + (' (n=260)' if c_ == 'Unassigned' else '')) for c_ in ORDER]
    axA.legend(handles=handles, loc='center left', bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=8.5, handletextpad=0.2, labelspacing=0.45)
    axA.text(-0.16, 1.04, 'A', transform=axA.transAxes, fontsize=14, fontweight='bold')
    axB = fig.add_axes([0.16, 0.07, 0.27, 0.45])
    d = d.sort_values('log2FC_diab_vs_ctrl')
    y = np.arange(len(d))
    axB.barh(y, d.log2FC_diab_vs_ctrl, height=0.62, color=[BLUE if v < 0 else RED for v in d.log2FC_diab_vs_ctrl])
    for (i, v) in enumerate(d.log2FC_diab_vs_ctrl):
        axB.text(v + (0.06 if v >= 0 else -0.06), i, f'{v:.2f}', va='center', ha='left' if v >= 0 else 'right', fontsize=8)
    axB.set_yticks(y, ['Müller glia' if c_ == 'Muller' else c_ for c_ in d.cell_type], fontsize=8.5)
    axB.set_xlim(-3.7, 0.95)
    axB.axvline(0, color='black', lw=0.8)
    axB.set_xlabel('log$_2$ fold change (diabetic / control)', fontsize=9)
    axB.set_title('Cell proportion change among annotated cells\n(descriptive; n = 1 animal per group)', loc='left', fontsize=9.5)
    axB.text(-0.48, 1.03, 'B', transform=axB.transAxes, fontsize=14, fontweight='bold')
    sc = pd.read_csv(TABLE_DIR / 'Scissor_observed_by_celltype.csv')
    mc = sc.sort_values('Control_pct_pos', ascending=True).reset_index(drop=True)
    axC = fig.add_axes([0.615, 0.345, 0.37, 0.205])
    yc = np.arange(len(mc))
    axC.barh(yc - 0.19, mc.Control_pct_pos, height=0.34, color=BLUE, label='Control', zorder=3)
    axC.barh(yc + 0.19, mc.Diabetic_pct_pos, height=0.34, color=RED, label='Diabetic', zorder=3)
    axC.axvline(126, color='#BDC3C7', lw=0.9, ls='--')
    xtrans = axC.get_xaxis_transform()
    axC.text(147, 1.03, 'Control\npos/n', transform=xtrans, ha='center', va='bottom', fontsize=6.6, fontweight='bold', linespacing=1.05)
    axC.text(191, 1.03, 'Diabetic\npos/n', transform=xtrans, ha='center', va='bottom', fontsize=6.6, fontweight='bold', linespacing=1.05)
    for (i, r) in mc.iterrows():
        axC.text(147, i, f'{int(r.Control_n_pos)}/{int(r.Control_n_total)}', ha='center', va='center', fontsize=6.2)
        axC.text(191, i, f'{int(r.Diabetic_n_pos)}/{int(r.Diabetic_n_total)}', ha='center', va='center', fontsize=6.2)
    axC.set_yticks(yc, ['Müller glia' if c_ == 'Muller' else c_ for c_ in mc.cell_type], fontsize=6.8)
    axC.set_xlim(0, 214)
    axC.set_ylim(-0.7, len(mc) - 0.3)
    axC.set_xticks([0, 25, 50, 75, 100])
    axC.set_xlabel('Scissor-positive within type (%)', fontsize=7.5, labelpad=1)
    axC.tick_params(axis='x', labelsize=6.5)
    axC.legend(loc='center', bbox_to_anchor=(0.33, 0.24), frameon=True, facecolor='white', edgecolor='#DDDDDD', framealpha=1.0, fontsize=6.3, handlelength=1.2, labelspacing=0.3)
    axC.set_title('Scissor-positive % and exact pos/n counts', loc='left', fontsize=8.4, pad=32)
    axD = fig.add_axes([0.625, 0.075, 0.345, 0.155])
    md = sc.sort_values('share_of_control_Scissor_pos_pool_pct', ascending=False).reset_index(drop=True)
    xd = np.arange(len(md))
    axD.bar(xd - 0.2, md.share_of_control_Scissor_pos_pool_pct, 0.38, label='Control retina', color=BLUE)
    axD.bar(xd + 0.2, md.share_of_diabetic_Scissor_pos_pool_pct, 0.38, label='Diabetic retina', color=RED)
    for (i, r) in md.iterrows():
        vc = r.share_of_control_Scissor_pos_pool_pct
        vd = r.share_of_diabetic_Scissor_pos_pool_pct
        if vc >= 1.0:
            axD.text(i - 0.2, vc + 0.8, f'{vc:.1f}', ha='center', va='bottom', rotation=90, fontsize=6.5, color=BLUE, fontweight='bold')
        if vd >= 1.0:
            axD.text(i + 0.2, vd + 0.8, f'{vd:.1f}', ha='center', va='bottom', rotation=90, fontsize=6.5, color=RED, fontweight='bold')
    axD.set_xticks(xd, ['Müller' if c_ == 'Muller' else c_ for c_ in md.cell_type], rotation=45, ha='right', fontsize=6.8)
    axD.set_ylim(0, 68)
    axD.set_xlim(-0.7, len(md) - 0.3)
    axD.tick_params(axis='y', labelsize=7.5)
    axD.set_ylabel('Share (%)', fontsize=8)
    axD.legend(fontsize=6.8, frameon=True, facecolor='white', edgecolor='none', framealpha=0.95, loc='upper right')
    axD.set_title('Share of annotated Scissor-positive pool\n(2,028 control; 974 diabetic cells)', loc='left', fontsize=8.4, pad=5)
    fig.canvas.draw()
    _r = fig.canvas.get_renderer()
    for (_ax, _letter) in ((axC, 'C'), (axD, 'D')):
        _tb = _ax.title.get_window_extent(renderer=_r)
        _fig_x = 0.505
        _fig_y = (_tb.y0 + _tb.height * 0.5) / fig.bbox.height
        fig.text(_fig_x, _fig_y, _letter, fontsize=14, fontweight='bold', ha='left', va='center')
    save_exact(fig, 'Fig4_scRNA', ratio, tiff_name='Fig4_scRNA')

def fig5():
    res_dir = CELLCHAT_DIR
    sm = pd.read_csv(res_dir / '07b_cellchat_directionality_summary.csv').set_index('quantity')
    inc = pd.read_csv(res_dir / '07b_muller_incoming_by_source.csv')
    out = pd.read_csv(res_dir / '07b_muller_outgoing_by_target.csv')

    def trim(path):
        im = Image.open(path).convert('RGB')
        a = np.asarray(im.convert('L'))
        (ys, xs) = np.where(a < 245)
        pad = 8
        return im.crop((max(0, xs.min() - pad), max(0, ys.min() - pad), min(im.size[0], xs.max() + pad), min(im.size[1], ys.max() + pad)))
    imA = trim(CELLCHAT_PLOT_DIR / 'cellchat_circle_control.png')
    imB = trim(CELLCHAT_PLOT_DIR / 'cellchat_circle_diabetic.png')
    ratio = 5.768 / 4.184
    fig = plt.figure(figsize=(14.0, 14.0 / ratio), dpi=300)
    axA = fig.add_axes([0.02, 0.505, 0.46, 0.44])
    axB = fig.add_axes([0.52, 0.505, 0.46, 0.44])
    for (ax, im, title, ch) in [(axA, imA, f"Control retina: {int(sm.loc['total_pairs_network', 'control'])} inferred interactions, 154 pathways", 'A'), (axB, imB, f"Diabetic retina: {int(sm.loc['total_pairs_network', 'diabetic'])} inferred interactions, 143 pathways", 'B')]:
        ax.imshow(np.asarray(im))
        ax.set_axis_off()
        ax.set_title(title + '\n(arrow: sender to receiver; edge color: sender cell type)', fontsize=10.5, pad=4)
        ax.text(-0.03, 1.02, ch, transform=ax.transAxes, fontsize=14, fontweight='bold', va='bottom')

    def dir_panel(ax, df, cat_col, ch, ttl, summary_line):
        df = df.sort_values(df.columns[1], ascending=True)
        y = np.arange(len(df))
        ax.barh(y - 0.18, df.iloc[:, 1], 0.34, label='Control retina', color=DARK)
        ax.barh(y + 0.18, df.iloc[:, 2], 0.34, label='Diabetic retina', color='#E67E22')
        for (i, (_, r)) in enumerate(df.iterrows()):
            (c1, c2) = (int(r.iloc[1]), int(r.iloc[2]))
            ax.text(c1 + 1, i - 0.18, str(c1), va='center', fontsize=7, color=DARK)
            ax.text(c2 + 1, i + 0.18, str(c2), va='center', fontsize=7, color='#B95000')
        ax.set_yticks(y, [r.replace('Muller', 'Müller') for r in df[cat_col]], fontsize=8)
        ax.set_xlim(0, 116)
        ax.set_xlabel('Number of inferred ligand-receptor pairs', fontsize=9)
        ax.legend(fontsize=8, frameon=False, loc='lower right')
        ax.set_title(ttl + '\n' + summary_line, loc='left', fontsize=9.5, pad=8)
        ax.text(-0.2, 1.02, ch, transform=ax.transAxes, fontsize=14, fontweight='bold', va='bottom')
    axC = fig.add_axes([0.085, 0.08, 0.37, 0.32])
    dir_panel(axC, inc, 'sender', 'C', 'Incoming pairs: Müller glia as receiver', '398 to 254 (-36.2%); 249 shared, 149 control-only, 5 diabetic-only')
    axD = fig.add_axes([0.58, 0.08, 0.37, 0.32])
    dir_panel(axD, out, 'target', 'D', 'Outgoing pairs: Müller glia as sender', '294 to 182 (-38.1%); 172 shared, 122 control-only, 10 diabetic-only')
    save_exact(fig, 'Fig5_CellChat', ratio, tiff_name='Fig5_CellChat')

def fig6():
    gs = pd.read_csv(ROOT / '3_Results/2_Transcriptome_Analysis/10_gsva/10_gsva_de_go_bp.csv')
    gs['clean'] = gs['pathway'].str.replace('^GO:\\d+_', '', regex=True).str.replace('_', ' ')
    ratio = 1.0
    fig = plt.figure(figsize=(10.0, 10.0), dpi=300)
    axA = fig.add_axes([0.1, 0.63, 0.85, 0.31])
    axA.hist(gs.logFC, bins=45, color='#BDC3C7', edgecolor='white')
    axA.axvline(0, color='black', lw=1, ls='--')
    axA.set_xlabel('Mean GSVA score difference (diabetic minus control)')
    axA.set_ylabel('Number of GO:BP pathways')
    axA.set_title('Descriptive GSVA score differences (n = 1 animal per group)\n300 GO:BP sets; 5 random cell pools per group (not biological replicates)', fontsize=10.5, loc='left')
    notes = [(k, float(gs.loc[gs['clean'] == k, 'logFC'].iloc[0])) for k in ['synapse assembly', 'central nervous system neuron differentiation', 'ribosome biogenesis', 'cell killing']]
    txt = 'Representative extremes (exact table values):\n' + '\n'.join((f'{n} ({v:+.2f})' for (n, v) in notes))
    axA.text(0.98, 0.96, txt, transform=axA.transAxes, ha='right', va='top', fontsize=8.5, linespacing=1.4, bbox=dict(boxstyle='round,pad=0.4', fc='white', ec='#cccccc'))
    axA.text(-0.09, 1.04, 'A', transform=axA.transAxes, fontsize=14, fontweight='bold')
    axB = fig.add_axes([0.31, 0.07, 0.65, 0.44])
    sub = pd.concat([gs.nsmallest(8, 'logFC'), gs.nlargest(8, 'logFC')]).sort_values('logFC')
    y = np.arange(len(sub))
    axB.barh(y, sub.logFC, height=0.68, color=[BLUE if v < 0 else RED for v in sub.logFC])
    for (i, v) in enumerate(sub.logFC):
        axB.text(v + (0.012 if v > 0 else -0.012), i, f'{v:+.2f}', va='center', ha='left' if v > 0 else 'right', fontsize=8.5)
    axB.set_yticks(y, sub.clean, fontsize=8.5)
    axB.axvline(0, color='black', lw=0.8)
    axB.set_xlim(-0.75, 0.8)
    axB.set_xlabel('Mean GSVA score difference (diabetic minus control)')
    axB.set_title('Eight largest negative and positive descriptive score differences\n(bars and labels show effect size only; not population-level significance)', fontsize=10, loc='left')
    axB.text(-0.47, 1.03, 'B', transform=axB.transAxes, fontsize=14, fontweight='bold')
    save_exact(fig, 'Fig6_GSVA_Descriptive', ratio, tiff_name='Fig6_GSVA_Pathway')

def fig7cde():
    s14 = pd.read_csv(COLOC_DIR / 'coloc_prior_grid_full.csv')
    mst = s14[s14['gene'] == 'MST1']
    fixed = mst[mst['p12_method'] == 'fixed']
    gia = mst[mst['p12_method'] == 'giambartolomei']
    s15 = pd.read_csv(COLOC_DIR / 'coloc_grid_vs_primary.csv')
    print('  S15 columns:', list(s15.columns))
    ratio = 5.602 / 5.34
    fig = plt.figure(figsize=(11.0, 11.0 / ratio), dpi=300)
    nine = s14[np.isclose(s14['p1'], 0.0001) & np.isclose(s14['p2'], 0.0001) & np.isclose(s14['p12'], 1e-05)].copy()
    nine = nine.sort_values('PP_H4', ascending=True)
    axC = fig.add_axes([0.13, 0.685, 0.82, 0.26])
    axC.barh(nine['gene'], nine['PP_H4'], color=[RED if g == 'MST1' else DARK for g in nine['gene']], height=0.66)
    for (i, v) in enumerate(nine['PP_H4']):
        axC.text(v + 0.012, i, f'{v:.3f}', va='center', fontsize=8)
    axC.axvline(0.8, color='black', ls='--', lw=1)
    axC.set_xlim(0, 1.02)
    axC.set_xlabel('PP.H4 under default priors (p1 = p2 = $10^{-4}$, p12 = $10^{-5}$; ±500 kb windows)')
    axC.set_title('Colocalization PP.H4 for the nine candidate loci (coloc.abf default priors)', loc='left', fontsize=10.5)
    for lbl in axC.get_yticklabels():
        lbl.set_fontstyle('italic')
    axC.text(-0.14, 1.05, 'C', transform=axC.transAxes, fontsize=14, fontweight='bold')
    pvals = [1e-06, 1e-05, 0.0001]
    d_specs = [('fixed', 'Fixed p12 = $10^{-5}$'), ('giambartolomei', 'Giambartolomei p12 = p1 × p2 × 50')]
    for (k, (kind, name)) in enumerate(d_specs):
        sub = mst[mst['p12_method'] == kind]
        mat = np.zeros((3, 3))
        for (i, p1) in enumerate([1e-06, 1e-05, 0.0001]):
            for (j, p2) in enumerate(pvals):
                val = sub[(sub.p1.round(10) == round(p1, 10)) & (sub.p2.round(10) == round(p2, 10))]['PP_H4']
                mat[i, j] = float(val.iloc[0])
        axD = fig.add_axes([0.09 + k * 0.44, 0.36, 0.31, 0.24])
        im = axD.imshow(mat, cmap='RdYlBu_r', vmin=0, vmax=1)
        for i in range(3):
            for j in range(3):
                axD.text(j, i, f'{mat[i, j]:.3f}', ha='center', va='center', fontsize=8, color='white' if mat[i, j] < 0.3 or mat[i, j] > 0.78 else 'black', fontweight='bold')
        axD.set_xticks(range(3), ['$10^{-6}$', '$10^{-5}$', '$10^{-4}$'], fontsize=8)
        axD.set_yticks(range(3), ['$10^{-6}$', '$10^{-5}$', '$10^{-4}$'], fontsize=8)
        axD.set_xlabel('p2 (GWAS prior)', fontsize=8.5)
        if k == 0:
            axD.set_ylabel('p1 (eQTL prior)', fontsize=8.5)
        axD.set_title(name, fontsize=9.5)
        for sp in axD.spines.values():
            sp.set_visible(True)
    ax_text = fig.add_axes([0, 0.625, 1, 0.03])
    ax_text.axis('off')
    ax_text.text(0.09, 0.0, 'D   MST1 PP.H4 across the prior grid (y: p1, x: p2)', fontsize=10, fontweight='bold')
    axE = fig.add_axes([0.36, 0.06, 0.6, 0.21])
    labels_e = ['coloc.abf default\n(p12 = $10^{-5}$)', 'coloc.abf Giambartolomei\n(p1 = p2 = $10^{-4}$)', 'coloc-SuSiE default\n(p12 = $10^{-5}$, 83 SNPs)', 'coloc-SuSiE Giambartolomei\n(p12 = $5\\times10^{-7}$, 83 SNPs)']
    vals_e = [0.846125, 0.215649, 0.02312, 0.001182]
    vals_e[0] = float(nine.loc[nine.gene == 'MST1', 'PP_H4'].iloc[0])
    vals_e[1] = float(mst[(mst.p1 == 0.0001) & (mst.p2 == 0.0001) & (mst.p12_method == 'giambartolomei')]['PP_H4'].iloc[0])
    s17 = pd.read_csv(COLOC_DIR / 'MST1_coloc_susie.csv')
    vals_e[2] = float(s17.iloc[0]['PP_H4'])
    vals_e[3] = float(s17.iloc[1]['PP_H4'])
    ye = np.arange(4)
    axE.barh(ye, vals_e, color=[RED, '#E67E22', DARK, DARK], height=0.6)
    for (i, v) in enumerate(vals_e):
        axE.text(v + 0.015, i, f'{v:.3g}', va='center', fontsize=8.5)
    axE.axvline(0.8, color='black', ls='--', lw=1)
    axE.set_yticks(ye, labels_e, fontsize=8)
    axE.invert_yaxis()
    axE.set_xlim(0, 1.02)
    axE.set_xlabel('MST1 PP.H4 (dashed line: strong-evidence threshold 0.8)', fontsize=9)
    axE.set_title('MST1 sensitivity: default prior, alternative prior, coloc-SuSiE', loc='left', fontsize=9.5, pad=8)
    axE.text(-0.58, 1.05, 'E', transform=axE.transAxes, fontsize=14, fontweight='bold')
    save_exact(fig, 'Fig7_CD', ratio, tiff_name=None)

def fig8():
    s11 = pd.read_csv(TABLE_DIR / 'Table_S11_MR_per_gene_report.csv')
    five = s11[s11['gene'].isin(['AGPAT1', 'MST1', 'CKB', 'F2RL3', 'STIM2'])].sort_values('ivw_or_recomputed')
    ratio = 5.768 / 2.644
    fig = plt.figure(figsize=(14.0, 14.0 / ratio), dpi=300)
    ax = fig.add_axes([0.09, 0.19, 0.52, 0.66])
    y = np.arange(len(five))
    for (i, r) in enumerate(five.itertuples()):
        col = GREY if r.gene == 'AGPAT1' else RED if r.ivw_or_recomputed < 1 else BLUE
        (lo, hi) = (r.ivw_ci_low, r.ivw_ci_high)
        ax.plot([lo, hi], [i, i], color=col, lw=2.2)
        ax.scatter(r.ivw_or_recomputed, i, s=65, color=col, zorder=3)
    ax.axvline(1, color='black', ls='--', lw=1)
    ax.set_yticks(y, list(five.gene))
    for lbl in ax.get_yticklabels():
        lbl.set_fontstyle('italic')
        lbl.set_fontsize(10.5)
    ax.set_xscale('log')
    ax.set_xlim(0.3, 9.5)
    ax.set_xticks([0.5, 1, 2, 5])
    ax.set_xticklabels(['0.5', '1', '2', '5'])
    ax.set_xlabel('Odds ratio per 1-SD higher expression (95% CI), log scale')
    ax.set_ylim(-0.65, len(five) - 0.25)
    ax.grid(axis='x', color='#eeeeee', zorder=0)
    ax.set_axisbelow(True)
    ax.set_title('Gene-level MR (IVW, TwoSampleMR)\nAGPAT1 (extended MHC) in gray and excluded from interpretation', fontsize=10.5, loc='left')
    axT = fig.add_axes([0.63, 0.19, 0.35, 0.66])
    axT.set_xlim(0, 1)
    axT.set_ylim(-0.65, len(five) - 0.25)
    axT.axis('off')
    axT.text(0.06, len(five) - 0.55, 'OR (95% CI)', fontweight='bold', fontsize=9.5)
    axT.text(0.62, len(five) - 0.55, 'nSNP', fontweight='bold', fontsize=9.5, ha='center')
    axT.text(0.88, len(five) - 0.55, 'FDR', fontweight='bold', fontsize=9.5, ha='center')
    for (i, r) in enumerate(five.itertuples()):
        ci_str = f'{r.ivw_or_recomputed:.3f} ({r.ivw_ci_low:.3f}-{r.ivw_ci_high:.3f})'
        if r.ivw_padj < 0.001:
            exp = int(np.floor(np.log10(r.ivw_padj)))
            mant = r.ivw_padj / 10 ** exp
            fdr_str = f'${mant:.2f}\\times 10^{{{exp}}}$'
        else:
            fdr_str = f'{r.ivw_padj:.4f}'
        axT.text(0.06, i, ci_str, fontsize=9, va='center')
        axT.text(0.62, i, str(int(r.n_snps)), fontsize=9, va='center', ha='center')
        axT.text(0.88, i, fdr_str, fontsize=9, va='center', ha='center')
    save_exact(fig, 'Fig8_MR_Forest', ratio, tiff_name='Fig8_MR_Forest')

def fig7ab():
    d = pd.read_csv(TABLE_DIR / 'MST1_coloc_shared432_regional.csv')
    assert len(d) == 432
    x = d.gwas_pos.values / 1000000.0
    assert (d.SNP == 'rs140746667').sum() == 1 and (d.SNP == 'rs34071734').sum() == 1
    r_e = d[d.SNP == 'rs140746667'].iloc[0]
    r_g = d[d.SNP == 'rs34071734'].iloc[0]
    ratio = 5122333 / 4610337
    fig = plt.figure(figsize=(10.5, 10.5 / ratio), dpi=300)
    fig.text(0.055, 0.975, 'MST1 locus regional association (432 shared SNPs, GRCh38 coordinates)', fontsize=11.5, fontweight='bold', va='top')

    def _sci_tex(v):
        (mant, exp) = f'{v:.2e}'.split('e')
        return f'{mant} \\times 10^{{{int(exp)}}}'
    for (idx, (col, ttl, lead, color, sub)) in enumerate([('p_eqtl', '$\\mathit{MST1}$ cis-eQTL (eQTLGen, whole blood)', (r_e.gwas_pos, r_e.p_eqtl, 'rs140746667', f'$\\mathrm{{P}} = {_sci_tex(r_e.p_eqtl)}$'), RED, 'eQTL lead'), ('p_gwas', 'Diabetic retinopathy GWAS (FinnGen R13; shared variants)', (r_g.gwas_pos, r_g.p_gwas, 'rs34071734', f'$\\mathrm{{P}} = {_sci_tex(r_g.p_gwas)}$'), '#1F618D', 'GWAS lead')]):
        ax = fig.add_axes([0.09, 0.56 - idx * 0.45, 0.87, 0.33])
        y = -np.log10(d[col].values)
        ax.scatter(x, y, s=13, c='#BDC3C7', alpha=0.85, edgecolors='none', zorder=2)
        ax.scatter([lead[0] / 1000000.0], [-np.log10(lead[1])], s=34, c=color, zorder=5)
        ax.axhline(-np.log10(5e-08), color='#555555', ls='--', lw=0.9, zorder=3)
        ax.axvline(lead[0] / 1000000.0, color=color, ls='--', lw=0.8, alpha=0.7, zorder=3)
        top_y = max(max(y) * 1.18, -np.log10(5e-08) * 1.13)
        ax.set_ylim(0, top_y)
        ax.set_xlim(49.22, 50.18)
        ax.set_ylabel('-log10(P)', fontsize=10)
        ax.set_title(ttl, loc='left', fontsize=10.5, pad=8)
        ax.text(50.17, -np.log10(5e-08) + top_y * 0.012, 'P = $5 \\times 10^{-8}$', ha='right', va='bottom', fontsize=7.5, color='#444444')
        (lx, ly) = (lead[0] / 1000000.0, -np.log10(lead[1]))
        yfrac = 0.8 if col == 'p_eqtl' else 0.68
        ann = ax.annotate(f'{lead[2]} ({sub})\n{lead[3]}', xy=(lx, ly), xytext=(0.96, yfrac), textcoords='axes fraction', ha='right', va='center', fontsize=8.5, color='#222222', bbox=dict(boxstyle='round,pad=0.35', fc='white', ec=color, lw=0.9), arrowprops=dict(arrowstyle='->', color=color, lw=1.0, connectionstyle='arc3,rad=0.0'), zorder=6)
        fig.canvas.draw()
        _bb = ann.get_window_extent(renderer=fig.canvas.get_renderer())
        _ab = ax.get_window_extent(renderer=fig.canvas.get_renderer())
        assert _bb.x0 >= _ab.x0 and _bb.x1 <= _ab.x1 and (_bb.y1 <= _ab.y1), f'Callout box outside axes in panel {idx}'
        if idx == 0:
            ax.set_xticklabels([])
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel('Chromosome 3 position (Mb, GRCh38)', fontsize=10)
        ax.text(-0.065, 1.04, 'A' if idx == 0 else 'B', transform=ax.transAxes, fontsize=14, fontweight='bold')
    save_exact(fig, 'Fig7_AB', ratio, tiff_name=None)

def stitch_fig7():
    im_a = Image.open(FIG / 'Fig7_AB.png').convert('RGB')
    im_c = Image.open(FIG / 'Fig7_CD.png').convert('RGB')
    w = max(im_a.width, im_c.width)
    if im_a.width != w:
        im_a = im_a.resize((w, int(round(im_a.height * w / im_a.width))), Image.LANCZOS)
    if im_c.width != w:
        im_c = im_c.resize((w, int(round(im_c.height * w / im_c.width))), Image.LANCZOS)
    gap = 40
    canvas = Image.new('RGB', (w, im_a.height + im_c.height + gap), 'white')
    canvas.paste(im_a, (0, 0))
    canvas.paste(im_c, (0, im_a.height + gap))
    out = FIG / 'Fig7_MST1_Colocalization.tiff'
    canvas.save(out, compression='tiff_lzw', dpi=(300, 300))
    print(f'  {out.name}: {canvas.size} stitched 300 dpi LZW')
if __name__ == '__main__':
    fig1()
    fig2()
    fig3()
    fig4()
    fig5()
    fig6()
    fig7ab()
    fig7cde()
    stitch_fig7()
    fig8()
