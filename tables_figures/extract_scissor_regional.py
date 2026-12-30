import csv
import gzip
import json
import os
import struct
from pathlib import Path
import numpy as np
import pandas as pd
ROOT = Path(os.environ.get('PROJECT_ROOT', os.getcwd())).resolve()
DC = Path(os.environ.get('TABLE_OUTPUT_DIR', ROOT / 'supplementary_tables'))
DC.mkdir(parents=True, exist_ok=True)
RDS_PATH = Path(os.environ.get('SCISSOR_RDS', ROOT / '3_Results' / '2_Transcriptome_Analysis' / '06_scissor' / '06_scissor_result.rds'))
META_PATH = Path(os.environ.get('SCRNA_META_CSV', ROOT / '3_Results' / '2_Transcriptome_Analysis' / '02_scrna_preprocess' / 'cell_umap_metadata.csv'))
EQTL_GZ = Path(os.environ.get('EQTL_GEN_FILE', ROOT / '2_Data' / '2_MR' / '2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz'))
GWAS_GZ = Path(os.environ.get('FINNGEN_GWAS_FILE', ROOT / '2_Data' / '2_MR' / 'finngen_R13' / 'finngen_R13_DM_RETINOPATHY.gz'))
import struct
import numpy as np

class RDSReader:

    def __init__(self, data: bytes):
        self.d = data
        self.p = 2
        self.ver = self.i4()
        self.wver = self.i4()
        self.minver = self.i4()
        nenc = self.i4()
        self.p += nenc
        self.refs = []

    def i4(self) -> int:
        v = struct.unpack_from('>i', self.d, self.p)[0]
        self.p += 4
        return v

    def _str(self, n: int) -> str:
        b = self.d[self.p:self.p + n]
        self.p += n
        return b.decode('utf-8', errors='replace')

    def pair_to_dict(self, attr) -> dict:
        kv = {}
        cur = attr
        while isinstance(cur, tuple) and cur[0] == 'PAIR':
            (_, tag, car, cdr, _) = cur
            tname = tag[1] if isinstance(tag, tuple) and tag[0] == 'SYM' else str(tag)
            kv[tname] = car
            cur = cdr
        return kv

    def read_item(self):
        flags = self.i4()
        t = flags & 255
        has_attr = bool(flags & 1 << 9)
        has_tag = bool(flags & 1 << 10)
        if t in (254, 0):
            return None
        if t == 255:
            idx = flags >> 8
            if idx == 0:
                idx = self.i4()
            return self.refs[idx - 1]
        if t == 242:
            return '<EMPTYENV>'
        if t == 241:
            return '<BASEENV>'
        if t == 9:
            n = self.i4()
            return None if n == -1 else self._str(n)
        if t == 1:
            s = self.read_item()
            val = ('SYM', s)
            self.refs.append(val)
            return val
        if t in (2, 6, 17):
            attr = self.read_item() if has_attr else None
            tag = self.read_item() if has_tag else None
            car = self.read_item()
            cdr = self.read_item()
            return ('PAIR', tag, car, cdr, attr)
        if t in (10, 13):
            n = self.i4()
            vals = list(struct.unpack_from('>' + 'i' * n, self.d, self.p)) if n > 0 else []
            self.p += 4 * n
            if has_attr:
                self.read_item()
            return vals
        if t == 14:
            n = self.i4()
            vals = list(struct.unpack_from('>' + 'd' * n, self.d, self.p)) if n > 0 else []
            self.p += 8 * n
            if has_attr:
                self.read_item()
            return vals
        if t == 16:
            n = self.i4()
            vals = [self.read_item() for _ in range(n)]
            if has_attr:
                self.read_item()
            return vals
        if t == 19:
            n = self.i4()
            vals = [self.read_item() for _ in range(n)]
            attr = self.read_item() if has_attr else None
            names = None
            if isinstance(attr, tuple) and attr[0] == 'PAIR':
                kv = self.pair_to_dict(attr)
                if 'names' in kv and isinstance(kv['names'], list):
                    names = kv['names']
            if names and len(names) == len(vals):
                return {'names': names, 'byname': dict(zip(names, vals))}
            return vals
        if t == 24:
            n = self.i4()
            b = self.d[self.p:self.p + n]
            self.p += n
            if has_attr:
                self.read_item()
            return b
        if t == 238:
            info = self.read_item()
            state = self.read_item()
            attr = self.read_item()
            cname = info[0] if isinstance(info, list) and info else None
            if isinstance(cname, str) and 'compact_intseq' in cname:
                (start, len_, step) = state[:3]
                return list(range(start, start + len_ * step, step))[:len_]
            return ('ALTREP', info, state, attr)
        raise ValueError(f'Unhandled RDS type {t} at byte {self.p - 4}')

def load_rds(path: Path):
    raw = gzip.open(path, 'rb').read()
    r = RDSReader(raw)
    obj = r.read_item()
    assert r.p == len(raw), f'unconsumed RDS bytes: {len(raw) - r.p}'
    return obj

def extract_scissor():
    obj = load_rds(RDS_PATH)
    by = obj['byname']
    pos_bcs = by['Scissor_pos']
    neg_bcs = by['Scissor_neg']
    assert len(pos_bcs) == 3003 and len(neg_bcs) == 4827
    assert len(set(pos_bcs) & set(neg_bcs)) == 0
    pos_set = set(pos_bcs)
    meta = pd.read_csv(META_PATH)
    assert len(meta) == 16575 and meta['cell'].is_unique
    assert set(pos_bcs).issubset(set(meta['cell']))
    meta['is_pos'] = meta['cell'].isin(pos_set)
    annotated = meta[meta['cell_type'] != 'Unassigned'].copy()
    tot_c = int((annotated['condition'] == 'Control').sum())
    tot_d = int((annotated['condition'] == 'Diabetic').sum())
    pos_c_pool = int(annotated.loc[annotated['condition'] == 'Control', 'is_pos'].sum())
    pos_d_pool = int(annotated.loc[annotated['condition'] == 'Diabetic', 'is_pos'].sum())
    rows = []
    for (ct, g) in annotated.groupby('cell_type'):
        gc = g[g['condition'] == 'Control']
        gd = g[g['condition'] == 'Diabetic']
        (nc, nd) = (len(gc), len(gd))
        (pc, pd_) = (int(gc['is_pos'].sum()), int(gd['is_pos'].sum()))
        pooled_p = pc + pd_
        pooled_n = nc + nd
        rows.append({'cell_type': ct, 'Control_n_total': nc, 'Control_n_pos': pc, 'Control_pct_pos': pc / nc * 100.0 if nc else 0.0, 'Diabetic_n_total': nd, 'Diabetic_n_pos': pd_, 'Diabetic_pct_pos': pd_ / nd * 100.0 if nd else 0.0, 'pooled_n_total': pooled_n, 'pooled_n_pos': pooled_p, 'pooled_pct_pos': pooled_p / pooled_n * 100.0 if pooled_n else 0.0, 'share_of_control_Scissor_pos_pool_pct': pc / pos_c_pool * 100.0, 'share_of_diabetic_Scissor_pos_pool_pct': pd_ / pos_d_pool * 100.0})
    out = pd.DataFrame(rows).sort_values('cell_type').reset_index(drop=True)
    out.to_csv(DC / 'Scissor_observed_by_celltype.csv', index=False)
    summary = {'n_scissor_pos_total_rds': len(pos_bcs), 'n_scissor_neg_total_rds': len(neg_bcs), 'n_annotated_cells': int(len(annotated)), 'n_unassigned_cells': int((meta['cell_type'] == 'Unassigned').sum()), 'n_unassigned_scissor_pos': int(meta.loc[meta['cell_type'] == 'Unassigned', 'is_pos'].sum()), 'Control_annotated_total': tot_c, 'Diabetic_annotated_total': tot_d, 'Control_annotated_pos': pos_c_pool, 'Diabetic_annotated_pos': pos_d_pool, 'Control_annotated_pct_pos': pos_c_pool / tot_c * 100.0, 'Diabetic_annotated_pct_pos': pos_d_pool / tot_d * 100.0}
    with open(DC / 'Scissor_observed_summary.json', 'w') as f:
        json.dump(summary, f, indent=2)
    print('Scissor observed counts saved.')
    return out

def extract_coloc_region():
    gene_pos = 49724157
    keep = []
    with gzip.open(EQTL_GZ, 'rt', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            if row['GeneSymbol'] != 'MST1':
                continue
            pos = int(row['SNPPos'])
            gp = int(row['GenePos'])
            if abs(pos - gene_pos) <= 500000:
                keep.append((row['SNP'], pos, float(row['Pvalue'])))
    eq = pd.DataFrame(keep, columns=['SNP', 'eqtl_pos', 'p_eqtl']).drop_duplicates(subset=['SNP']).reset_index(drop=True)
    gw_rows = []
    with gzip.open(GWAS_GZ, 'rt', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            if row['#chrom'] != '3':
                continue
            pos = int(row['pos'])
            if gene_pos - 500000 <= pos <= gene_pos + 500000 and row['rsids']:
                for rs in row['rsids'].split(','):
                    gw_rows.append((rs, pos, float(row['pval'])))
    gw = pd.DataFrame(gw_rows, columns=['SNP', 'gwas_pos', 'p_gwas']).drop_duplicates(subset=['SNP'])
    eq_w = eq[eq['eqtl_pos'].sub(gene_pos).abs() <= 500000]
    gw_w = gw[gw['gwas_pos'].sub(gene_pos).abs() <= 500000]
    m = eq_w.merge(gw_w, on='SNP', how='inner')[['SNP', 'eqtl_pos', 'gwas_pos', 'p_eqtl', 'p_gwas']]
    m = m.sort_values('p_eqtl', kind='mergesort').reset_index(drop=True)
    assert len(m) == 432
    lead_e = m.loc[m.SNP == 'rs140746667'].iloc[0]
    lead_g = m.loc[m.SNP == 'rs34071734'].iloc[0]
    assert int(lead_e.gwas_pos) == 49696771 and int(lead_e.eqtl_pos) == 49734204
    assert int(lead_g.gwas_pos) == 49387571 and int(lead_g.eqtl_pos) == 49425004
    sep_grch38 = int(lead_e.gwas_pos - lead_g.gwas_pos)
    sep_grch37 = int(lead_e.eqtl_pos - lead_g.eqtl_pos)
    assert sep_grch38 == 309200 and sep_grch37 == 309200
    m.to_csv(DC / 'MST1_coloc_shared432_regional.csv', index=False)
    s16 = pd.DataFrame([{'role': 'lead_eQTL (lead in 432 shared variants)', 'snp': 'rs140746667', 'pos_grch38': int(lead_e.gwas_pos), 'pos_grch37': int(lead_e.eqtl_pos), 'p_eqtl': float(lead_e.p_eqtl), 'p_gwas': float(lead_e.p_gwas)}, {'role': 'lead_GWAS (minimum GWAS P in 432 shared variants)', 'snp': 'rs34071734', 'pos_grch38': int(lead_g.gwas_pos), 'pos_grch37': int(lead_g.eqtl_pos), 'p_eqtl': float(lead_g.p_eqtl), 'p_gwas': float(lead_g.p_gwas)}])
    s16.to_csv(DC / 'Table_S16_MST1_lead_snps.csv', index=False)
    print('MST1 regional table saved; lead separation (GRCh38):', sep_grch38, 'bp')
    return m
if __name__ == '__main__':
    extract_scissor()
    extract_coloc_region()
