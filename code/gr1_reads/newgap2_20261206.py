"""06/12/2026 dot 2: luat ba muc cho CHL FOX TET, tai lap AUG tren cohort ngoai, LR ba muc so voi luat."""
import sys, re, json, numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
sys.stdout.reconfigure(encoding='utf-8')
OUT = 'results/gr1_newgap_20261206/'
s = pd.read_csv('data/gr1_gcn/source_samples.csv')
det = s['Resistance Determinants'].fillna('')
# A. muc I cua tung thuoc co do allele khong
RULE = {'AUG': r'blaCMY|blaCARB', 'CHL': r'floR|cmlA|catA', 'FOX': r'blaCMY', 'TET': r'tet\('}
rows = []
for d, pat in RULE.items():
    g = det.str.contains(pat)
    for c in ['S', 'I', 'R']:
        m = s[f'{d} Concl'] == c
        rows.append(dict(thuoc=d, muc=c, n=int(m.sum()), co_gene=int((m & g).sum()),
                         ti_le_co_gene=round((m & g).sum() / max(m.sum(), 1), 3)))
A = pd.DataFrame(rows); print(A.to_string()); A.to_csv(OUT + 'muc_I_theo_thuoc.csv', index=False)
# ca duong khong gene: bao nhieu la I
for d, pat in RULE.items():
    g = det.str.contains(pat); y = s[f'{d} Concl']
    fn_gop = ((y != 'S') & ~g).sum(); fn_I = ((y == 'I') & ~g).sum()
    print(d, 'bo sot khi gop I:', fn_gop, 'trong do la I:', fn_I)
# B. tai lap AUG ba muc tren cohort ngoai, nhan do that, MIC chinh xac
raw = pd.read_csv('results/gr1_evidence_20261129/external_amr_raw.csv', low_memory=False)
lab = raw[(raw.evidence == 'Laboratory Method') & (raw.antibiotic == 'amoxicillin/clavulanic acid')].copy()
lab['mic'] = pd.to_numeric(lab.measurement_value, errors='coerce')
lab = lab[lab.mic.notna() & (lab.measurement_unit == 'mg/L')]
lab['sign'] = lab.measurement_sign.fillna('=')
agg = lab.groupby('genome_id').agg(mic=('mic', 'first'), sign=('sign', 'first'), n=('mic', 'nunique'))
agg = agg[agg.n == 1]
def cls(r):  # CLSI Enterobacterales: S<=8, I=16, R>=32
    m, sg = r.mic, r.sign
    if sg in ('<=', '<'): return 'S' if m <= 8 else None
    if sg in ('>', '>='): return 'R' if m >= 16 else None
    return 'S' if m <= 8 else ('I' if m == 16 else 'R')
agg['y'] = agg.apply(cls, axis=1); agg = agg.dropna(subset=['y'])
calls = pd.read_csv('results/gr1_reannot_20261120/unified_raw_calls.csv', dtype=str)
calls = calls[calls.cohort == 'external'].drop_duplicates('key').set_index('key')
G = calls.AMR_genotypes.fillna('')
agg.index = agg.index.astype(str)
idx = agg.index.intersection(G.index)
e = agg.loc[idx].copy(); gg = G[idx]
e['pred'] = np.where(gg.str.contains('blaCMY'), 'R', np.where(gg.str.contains(r'blaCARB|blaPSE'), 'I', 'S'))
meta = pd.read_csv('results/seqgraph_data/external_meta.csv', dtype=str).set_index('Unnamed: 0')
e['serovar'] = meta.serovar.reindex(e.index)
ct = pd.crosstab(e.y, e.pred, margins=True); print(ct); ct.to_csv(OUT + 'aug_3lop_ngoai.csv')
print('acc3 ngoai', round((e.y == e.pred).mean(), 4), 'n', len(e))
print('MIC theo allele:'); print(pd.crosstab(e.pred, e.mic))
I = e[e.y == 'I']; print('ca I ngoai theo serovar va pred:'); print(pd.crosstab(I.serovar, I.pred))
e.to_csv(OUT + 'aug_ngoai_chi_tiet.csv')
# C. LR ba muc tren 18.125 cot, cung phep chia AUG, so voi luat
z = np.load('data/gr1_gcn/accessory_original.npz', allow_pickle=True)
X = z['X']; gen = pd.Series(z['genomes'])
lbl = pd.read_csv('data/gr1_gcn/AUG_label.csv', index_col=0)
assert (lbl.index == gen.values).all()
m = pd.read_csv('data/gr1_gcn/SAMN2GCA.txt', sep='\t').set_index('GenBank').BioSample
s2 = s.set_index('NCBI Accession Number')
y3 = gen.map(m).map(s2['AUG Concl']); rule3 = gen.map(m).map(pd.Series(np.where(det.str.contains('blaCMY'), 'R', np.where(det.str.contains('blaCARB'), 'I', 'S')), index=s['NCBI Accession Number']))
print('thieu', y3.isna().sum())
sp = json.load(open('data/gr1_gcn/splits.json'))['AUG']
tr = sp['train'] + sp['val']; te = sp['test']
lr = LogisticRegression(C=1.0, max_iter=3000).fit(X[tr], y3[tr])
p = lr.predict(X[te])
acc_lr = (p == y3[te].values).mean(); acc_rule = (rule3[te].values == y3[te].values).mean()
both = pd.crosstab(pd.Series(p == y3[te].values, name='LR dung'), pd.Series(rule3[te].values == y3[te].values, name='luat dung'))
print('test n', len(te), 'LR', round(acc_lr, 4), 'luat', round(acc_rule, 4)); print(both)
print(pd.crosstab(y3[te].values, p))
from scipy.stats import binomtest
b = int(((p == y3[te].values) & (rule3[te].values != y3[te].values)).sum()); c = int(((p != y3[te].values) & (rule3[te].values == y3[te].values)).sum())
pv = binomtest(b, b + c).pvalue if b + c else 1.0
print('McNemar b', b, 'c', c, 'p', round(pv, 4))
pd.DataFrame([dict(test_n=len(te), acc_LR=round(acc_lr, 4), acc_luat=round(acc_rule, 4), LR_dung_luat_sai=b, LR_sai_luat_dung=c, p=round(pv, 4))]).to_csv(OUT + 'aug_lr_vs_luat.csv', index=False)
