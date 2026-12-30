import os
import glob
import pandas as pd
import numpy as np
ROOT = os.path.expanduser(os.environ.get('PROJECT_ROOT', os.getcwd()))
RES = os.environ.get('NHANES_RESULTS_DIR', os.path.join(ROOT, '3_Results', '1_NHANES_Analysis', 'models'))
RAW = os.environ.get('NHANES_EXTRA_XPT_DIR', os.path.join(ROOT, '2_Data', '1_NHANES', 'extra_xpt'))
os.makedirs(RES, exist_ok=True)

def read_one(pattern):
    fs = sorted(glob.glob(os.path.join(RAW, pattern)))
    if not fs:
        return None
    try:
        return pd.read_sas(fs[0], format='xport')
    except Exception as e:
        print(f'  READ FAIL {fs[0]}: {e}')
        return None

def pick(df, candidates):
    for c in candidates:
        if c in df.columns:
            return c
    return None

def clean_code(s, valid):
    s = pd.to_numeric(s, errors='coerce')
    return s.where(s.isin(valid))
frames = []
for cycle in ['1999-2000', '2001-2002', '2003-2004', '2005-2006', '2007-2008', '2009-2010', '2011-2012', '2013-2014', '2015-2016', '2017-2020']:
    row = {'CYCLE': cycle}
    d = read_one(f'{cycle}_*DIQ*.XPT')
    if d is not None:
        d = d.set_index('SEQN')
        c_dur = pick(d, ['DID040', 'DID040Q', 'DIQ160'])
        c_ins = pick(d, ['DIQ050'])
        c_oral = pick(d, ['DIQ070', 'DID070'])
        part = pd.DataFrame(index=d.index)
        if c_dur:
            part['age_at_dx'] = clean_code(d[c_dur], list(range(1, 81)))
        if c_ins:
            part['insulin_now'] = clean_code(d[c_ins], [1, 2])
        if c_oral:
            part['oral_glucose_meds'] = clean_code(d[c_oral], [1, 2])
        frames.append(part.assign(CYCLE=cycle).reset_index())
        row['DIQ_vars'] = ','.join([x for x in [c_dur, c_ins, c_oral] if x])
    else:
        row['DIQ_vars'] = 'NA'
    s = read_one(f'{cycle}_*SMQ*.XPT')
    if s is not None:
        s = s.set_index('SEQN')
        c_100 = pick(s, ['SMQ020'])
        c_now = pick(s, ['SMQ040'])
        part = pd.DataFrame(index=s.index)
        if c_100 and c_now:
            ever = clean_code(s[c_100], [1, 2])
            now = clean_code(s[c_now], [1, 2, 3])
            smoke = pd.Series(np.nan, index=s.index)
            smoke[ever == 2] = 1
            smoke[(ever == 1) & now.isin([3])] = 2
            smoke[(ever == 1) & now.isin([1, 2])] = 3
            part['smoking_3level'] = smoke
        frames.append(part.assign(CYCLE=cycle).reset_index())
        row['SMQ_vars'] = ','.join([x for x in [c_100, c_now] if x])
    b = read_one(f'{cycle}_*BPQ*.XPT')
    if b is not None:
        b = b.set_index('SEQN')
        c_bp = pick(b, ['BPQ050A', 'BPQ040A', 'BPQ020'])
        part = pd.DataFrame(index=b.index)
        if c_bp:
            part['bp_med_or_hypertension'] = clean_code(b[c_bp], [1, 2])
        frames.append(part.assign(CYCLE=cycle).reset_index())
        row['BPQ_vars'] = c_bp or 'NA'
    a = read_one(f'{cycle}_*ALB_CR*.XPT')
    if a is not None:
        a = a.set_index('SEQN')
        ca = pick(a, ['URXUMA', 'URXUMS'])
        cc = pick(a, ['URXUCR', 'URXCRS'])
        part = pd.DataFrame(index=a.index)
        if ca and cc:
            alb = pd.to_numeric(a[ca], errors='coerce')
            cr = pd.to_numeric(a[cc], errors='coerce')
            uacr = (alb / cr).where(cr > 0)
            uacr = uacr.where((uacr > 0) & (uacr < 10000))
            part['uacr_mg_g'] = uacr
        frames.append(part.assign(CYCLE=cycle).reset_index())
        row['ALB_CR_vars'] = ','.join([x for x in [ca, cc] if x])
    print(cycle, {k: v for (k, v) in row.items() if k != 'CYCLE'})
if frames:
    combo = pd.concat(frames, ignore_index=True, sort=False)
    cov = combo.groupby('SEQN', as_index=False).first()
    cov.to_csv(os.path.join(RES, 'nhanes_extra_covariates.csv'), index=False)
    print(f'\nCovariates: {cov.shape[0]} SEQN, columns {list(cov.columns)}')
photos = []
for cycle in ['2005-2006', '2007-2008']:
    p = read_one(f'{cycle}_OPXRET_*.XPT')
    if p is None:
        continue
    ca = pick(p, ['OPDUARMA'])
    cl = pick(p, ['OPDURL4'])
    st = pick(p, ['OPASCST2'])
    out = pd.DataFrame({'SEQN': p['SEQN'], 'CYCLE': cycle})
    sev = clean_code(p[cl], [1, 2, 3, 4]) if cl else pd.Series(np.nan, index=p.index)
    out['photo_severity4'] = sev
    out['photo_any_dr'] = (sev >= 2).astype(float).where(sev.notna())
    raw_any = clean_code(p[ca], [0, 1]) if ca else pd.Series(np.nan, index=p.index)
    raw_any = raw_any.mask(raw_any < 0.5, 0)
    out['photo_any_dr_raw_check'] = raw_any
    out['exam_status'] = pd.to_numeric(p[st], errors='coerce') if st else np.nan
    out['photo_gradable'] = out['photo_any_dr'].notna().astype(int)
    photos.append(out)
    print(f'{cycle}: n={len(out)}, gradable={int(out.photo_gradable.sum())}, any DR={int((out.photo_any_dr == 1).sum())}, no DR={int((out.photo_any_dr == 0).sum())}, raw-check DR={int((raw_any == 1).sum())}')
if photos:
    ph = pd.concat(photos, ignore_index=True)
    ph.to_csv(os.path.join(RES, 'nhanes_photographic_dr.csv'), index=False)
main = pd.read_csv(os.path.join(ROOT, '2_Data', '1_NHANES', 'diq_1999_2020', 'nhanes_1999_2020_diabetic_with_dr.csv'), low_memory=False)
rows = []
for (cyc, g) in main.groupby('CYCLE'):
    rows.append({'CYCLE': cyc, 'n_diabetic': len(g), 'n_DR_selfreport': int((g['DR'] == 1).sum()), 'n_DR_absent_selfreport': int((g['DR'] == 0).sum()), 'outcome_method': 'DIQ080 self-reported doctor diagnosis of diabetic retinopathy', 'retinal_photography_available': cyc in ('2005-2006', '2007-2008'), 'cycle_years': 3.2 if cyc == '2017-2020' else 2})
asc = pd.DataFrame(rows)
asc.to_csv(os.path.join(RES, 'nhanes_cycle_ascertainment.csv'), index=False)
print('\n=== Ascertainment by cycle ===')
print(asc.to_string(index=False))
print(f'\nTotal diabetic: {len(main)}, DR+: {int((main.DR == 1).sum())}')
print('Written to', RES)
