import pandas as pd
import numpy as np
import os
import warnings
warnings.filterwarnings('ignore')
PROJECT_ROOT = os.environ.get('PROJECT_ROOT', os.getcwd())
DATA_DIR = os.path.join(PROJECT_ROOT, '2_Data', '1_NHANES', 'diq_1999_2020')
RAW_XPT_DIR = os.environ.get('NHANES_RAW_XPT_DIR', os.path.join(DATA_DIR, 'raw_xpt'))
OUTPUT_DIR = DATA_DIR
CYCLES = ['1999-2000', '2001-2002', '2003-2004', '2005-2006', '2007-2008', '2009-2010', '2011-2012', '2013-2014', '2015-2016', '2017-2020']
CYCLE_YEARS = {'1999-2000': 2, '2001-2002': 2, '2003-2004': 2, '2005-2006': 2, '2007-2008': 2, '2009-2010': 2, '2011-2012': 2, '2013-2014': 2, '2015-2016': 2, '2017-2020': 3.2}
EARLY_LAB_MAPPING = {'1999-2000': {'GHB': 'LAB10', 'GLU': 'LAB10AM', 'HDL_TCHOL': 'LAB13', 'TRIGLY': 'LAB13AM', 'CBC': 'LAB25', 'BIOPRO': 'LAB18', 'CRP': 'LAB11'}, '2001-2002': {'GHB': 'L10_B', 'GLU': 'L10AM_B', 'HDL_TCHOL': 'L13_B', 'TRIGLY': 'L13AM_B', 'CBC': 'L25_B', 'BIOPRO': 'L40_B', 'CRP': 'L11_B'}, '2003-2004': {'GHB': 'L10_C', 'GLU': 'L10AM_C', 'HDL_TCHOL': 'L13_C', 'TRIGLY': 'L13AM_C', 'CBC': 'L25_C', 'BIOPRO': 'L40_C', 'CRP': 'L11_C'}}

def load_cycle_data(cycle):
    cycle_data = {}
    for file in os.listdir(RAW_XPT_DIR):
        if file.startswith(cycle + '_'):
            file_path = os.path.join(RAW_XPT_DIR, file)
            try:
                df = pd.read_sas(file_path, format='xport')
                df.columns = [c.upper() for c in df.columns]
                parts = file.replace(f'{cycle}_', '').replace('.xpt', '')
                if cycle in EARLY_LAB_MAPPING:
                    for (data_type, filename) in EARLY_LAB_MAPPING[cycle].items():
                        if parts == filename:
                            cycle_data[data_type] = df
                            break
                    else:
                        if parts.startswith('P_'):
                            data_type = parts.replace('P_', '')
                        else:
                            data_type = parts.split('_')[0] if '_' in parts else parts
                        cycle_data[data_type] = df
                else:
                    if parts.startswith('P_'):
                        data_type = parts.replace('P_', '')
                    else:
                        data_type = parts.split('_')[0] if '_' in parts else parts
                    cycle_data[data_type] = df
            except Exception as e:
                print(f'  加载失败: {file} - {e}')
    return cycle_data

def merge_cycle_data(cycle_data, cycle):
    if 'DIQ' not in cycle_data or 'DEMO' not in cycle_data:
        return None
    merged = cycle_data['DIQ'].copy()
    demo = cycle_data['DEMO'].copy()
    merged = merged.merge(demo, on='SEQN', how='left', suffixes=('', '_demo'))
    lab_types = ['GHB', 'GLU', 'HDL_TCHOL', 'TRIGLY', 'CBC', 'BIOPRO', 'CRP', 'HDL', 'TCHOL', 'HSCRP']
    for data_type in lab_types:
        if data_type in cycle_data:
            df = cycle_data[data_type].copy()
            merged = merged.merge(df, on='SEQN', how='left', suffixes=('', f'_{data_type.lower()}'))
    exam_types = ['BPX', 'BMX']
    for data_type in exam_types:
        if data_type in cycle_data:
            df = cycle_data[data_type].copy()
            merged = merged.merge(df, on='SEQN', how='left', suffixes=('', f'_{data_type.lower()}'))
    merged['CYCLE'] = cycle
    merged['CYCLE_YEARS'] = CYCLE_YEARS[cycle]
    return merged

def standardize_variables(df, cycle):
    df['DR'] = df['DIQ080'].apply(lambda x: 1 if x == 1 else 0 if x == 2 else np.nan)
    df['DIQ010_clean'] = df['DIQ010'].apply(lambda x: 1 if x == 1 else 0 if x in [2, 3] else np.nan)
    if 'LBXGH' in df.columns:
        df['HbA1c'] = df['LBXGH']
        df['HbA1c_diabetes'] = (df['HbA1c'] >= 6.5).astype(float)
        df.loc[df['HbA1c'].isna(), 'HbA1c_diabetes'] = 0
    else:
        df['HbA1c'] = np.nan
        df['HbA1c_diabetes'] = 0
    if 'LBXGLU' in df.columns:
        df['FastingGlucose'] = df['LBXGLU']
        df['FG_diabetes'] = (df['FastingGlucose'] >= 126).astype(float)
        df.loc[df['FastingGlucose'].isna(), 'FG_diabetes'] = 0
    else:
        df['FastingGlucose'] = np.nan
        df['FG_diabetes'] = 0
    df['diabetes'] = ((df['DIQ010_clean'] == 1) | (df['HbA1c_diabetes'] == 1) | (df['FG_diabetes'] == 1)).astype(int)
    if 'RIDAGEYR' in df.columns:
        df['age'] = df['RIDAGEYR']
    if 'RIAGENDR' in df.columns:
        df['sex'] = df['RIAGENDR'].apply(lambda x: 1 if x == 1 else 2 if x == 2 else np.nan)
    race_col = 'RIDRETH3' if 'RIDRETH3' in df.columns else 'RIDRETH1' if 'RIDRETH1' in df.columns else None
    if race_col:
        df['race'] = df[race_col]
    if cycle == '2017-2020':
        wt_col = 'WTMECPRP' if 'WTMECPRP' in df.columns else 'WTINTPRP' if 'WTINTPRP' in df.columns else None
    else:
        wt_col = 'WTMEC2YR' if 'WTMEC2YR' in df.columns else 'WTINT2YR' if 'WTINT2YR' in df.columns else None
    if wt_col:
        df['weight_2yr'] = df[wt_col]
    if 'SDMVPSU' in df.columns:
        df['psu'] = df['SDMVPSU']
    if 'SDMVSTRA' in df.columns:
        df['strata'] = df['SDMVSTRA']
    hdl_cols = ['LBDHDL', 'LBDHDD', 'LBXHDD']
    for col in hdl_cols:
        if col in df.columns:
            df['HDL'] = df[col]
            break
    if 'LBXTC' in df.columns:
        df['TotalChol'] = df['LBXTC']
    if 'LBXTR' in df.columns:
        df['Triglycerides'] = df['LBXTR']
    if 'BMXBMI' in df.columns:
        df['BMI'] = df['BMXBMI']
    if 'BMXWAIST' in df.columns:
        df['Waist'] = df['BMXWAIST']
    if 'BPXSY1' in df.columns:
        df['SBP'] = df['BPXSY1']
    if 'BPXDI1' in df.columns:
        df['DBP'] = df['BPXDI1']
    if 'LBXWBCSI' in df.columns:
        df['WBC'] = df['LBXWBCSI']
    if 'LBXHGB' in df.columns:
        df['Hemoglobin'] = df['LBXHGB']
    if 'LBXHCT' in df.columns:
        df['Hematocrit'] = df['LBXHCT']
    if 'LBXPLTSI' in df.columns:
        df['Platelet'] = df['LBXPLTSI']
    if 'LBXSCR' in df.columns:
        df['Creatinine'] = df['LBXSCR']
    if 'LBXSUA' in df.columns:
        df['UricAcid'] = df['LBXSUA']
    crp_cols = ['LBXCRP', 'LBXHSCRP']
    for col in crp_cols:
        if col in df.columns:
            df['CRP'] = df[col]
            break
    return df

def main():
    print('=' * 70)
    print('NHANES 1999-2020 DIQ080 数据预处理（完整版）')
    print('=' * 70)
    all_data = []
    for cycle in CYCLES:
        print(f'\n处理周期: {cycle}')
        cycle_data = load_cycle_data(cycle)
        print(f'  加载文件数: {len(cycle_data)}, 类型: {list(cycle_data.keys())}')
        merged = merge_cycle_data(cycle_data, cycle)
        if merged is not None:
            print(f'  ✓ 合并后: {len(merged)} 行, {len(merged.columns)} 列')
            merged = standardize_variables(merged, cycle)
            all_data.append(merged)
        else:
            print(f'  ✗ 合并失败，跳过')
    print('\n' + '=' * 70)
    print('合并所有周期数据')
    print('=' * 70)
    if all_data:
        df_all = pd.concat(all_data, ignore_index=True)
        print(f'\n总样本量: {len(df_all)} 行, {len(df_all.columns)} 列')
        df_all['weight_combined'] = df_all['weight_2yr'] / df_all['CYCLE_YEARS']
        print('\n筛选糖尿病患者...')
        dm = df_all[df_all['diabetes'] == 1].copy()
        print(f'  糖尿病患者总数: {len(dm)}')
        dm_with_dr = dm[dm['DR'].notna()].copy()
        print(f'  有 DR 数据的患者: {len(dm_with_dr)}')
        print(f"  DR+: {dm_with_dr['DR'].sum()}, DR-: {(dm_with_dr['DR'] == 0).sum()}")
        print(f"  DR 患病率: {round(100 * dm_with_dr['DR'].mean(), 2)}%")
        output_all = os.path.join(OUTPUT_DIR, 'nhanes_1999_2020_all.csv')
        df_all.to_csv(output_all, index=False)
        print(f'\n保存全部数据: {output_all}')
        output_dm = os.path.join(OUTPUT_DIR, 'nhanes_1999_2020_diabetic.csv')
        dm.to_csv(output_dm, index=False)
        print(f'保存糖尿病患者数据: {output_dm}')
        output_dm_dr = os.path.join(OUTPUT_DIR, 'nhanes_1999_2020_diabetic_with_dr.csv')
        dm_with_dr.to_csv(output_dm_dr, index=False)
        print(f'保存有 DR 数据的糖尿病患者: {output_dm_dr}')
        print('\n' + '=' * 70)
        print('数据质量报告')
        print('=' * 70)
        key_vars = ['DR', 'HbA1c', 'FastingGlucose', 'HDL', 'TotalChol', 'Triglycerides', 'BMI', 'SBP', 'DBP', 'Hemoglobin', 'Hematocrit', 'Platelet', 'Creatinine', 'UricAcid', 'CRP', 'WBC']
        missing_report = []
        for var in key_vars:
            if var in dm_with_dr.columns:
                n_valid = dm_with_dr[var].notna().sum()
                missing_pct = 100 * (1 - n_valid / len(dm_with_dr))
                missing_report.append({'Variable': var, 'N_Valid': n_valid, 'Missing_Pct': round(missing_pct, 1)})
        missing_df = pd.DataFrame(missing_report)
        missing_df.to_csv(os.path.join(OUTPUT_DIR, 'missing_data_report.csv'), index=False)
        print('\n关键变量缺失情况:')
        print(missing_df.to_string(index=False))
        cycle_summary = dm_with_dr.groupby('CYCLE').agg({'SEQN': 'count', 'DR': ['sum', lambda x: (x == 0).sum()], 'age': 'mean', 'sex': lambda x: (x == 2).sum() / len(x) * 100}).reset_index()
        cycle_summary.columns = ['Cycle', 'N', 'DR_Pos', 'DR_Neg', 'Mean_Age', 'Female_Pct']
        cycle_summary['DR_Prevalence'] = round(100 * cycle_summary['DR_Pos'] / (cycle_summary['DR_Pos'] + cycle_summary['DR_Neg']), 2)
        cycle_summary.to_csv(os.path.join(OUTPUT_DIR, 'cycle_summary.csv'), index=False)
        print('\n按周期样本分布:')
        print(cycle_summary.to_string(index=False))
        print('\n' + '=' * 70)
        print('预处理完成!')
        print('=' * 70)
        return dm_with_dr
    return None
if __name__ == '__main__':
    dm_with_dr = main()
