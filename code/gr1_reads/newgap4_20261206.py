"""06/12/2026 dot 4: luat tren toan bo 1.167 bo gen kem bootstrap; bang tra MIC theo allele so voi hoi quy GCN."""
import sys, json, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8')
OUT = 'results/gr1_newgap_20261206/'
rng = np.random.default_rng(42)
s = pd.read_csv('data/gr1_gcn/source_samples.csv')
det = s['Resistance Determinants'].fillna('')
RULE = {'AMP': r'blaCMY|blaCARB|blaTEM|blaCTX|blaOXA|blaSHV', 'AUG': r'blaCMY|blaCARB',
        'AXO': r'blaCMY|blaCTX|blaSHV', 'CHL': r'floR|cmlA|catA', 'FOX': r'blaCMY',
        'TET': r'tet\(', 'FIS': r'sul'}
# A. luat tren toan bo cohort, gop I vao R nhu tep nhan bai bao, bootstrap 2000 lan
rows = []
for d, pat in RULE.items():
    y = (s[f'{d} Concl'] != 'S').values; p = det.str.contains(pat).values
    def f(idx):
        yy, pp = y[idx], p[idx]; tp = (yy & pp).sum(); fn = (yy & ~pp).sum(); fp = (~yy & pp).sum()
        return 2 * tp / (2 * tp + fn + fp), fn / yy.sum(), fp / (~yy).sum()
    est = f(np.arange(len(y))); bs = np.array([f(rng.integers(0, len(y), len(y))) for _ in range(2000)])
    lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
    rows.append(dict(thuoc=d, n=len(y), ca_duong=int(y.sum()), FN=int((y & ~p).sum()), FP=int((~y & p).sum()),
                     F1=round(est[0], 4), F1_lo=round(lo[0], 4), F1_hi=round(hi[0], 4),
                     VME=round(est[1], 4), VME_lo=round(lo[1], 4), VME_hi=round(hi[1], 4), ME=round(est[2], 4)))
A = pd.DataFrame(rows); print(A.to_string()); A.to_csv(OUT + 'luat_toan_cohort_ci.csv', index=False)
# B. MIC: hoi quy GCN so voi bang tra theo allele (hoc tu train) va muc san gia tri pho bien
m = pd.read_csv('data/gr1_gcn/SAMN2GCA.txt', sep='\t').set_index('BioSample').GenBank
s['gid'] = s['NCBI Accession Number'].map(m)
z = np.load('data/gr1_gcn/accessory_original.npz', allow_pickle=True); gen = list(z['genomes'])
sp = json.load(open('data/gr1_gcn/splits.json'))
mic = pd.read_csv('data/gr1_gcn/mic.csv', index_col=0)
def tok(x, pat):
    return '+'.join(sorted(t for t in x.split() if pd.Series([t]).str.contains(pat).iloc[0])) or 'none'
prof = {d: pd.Series([tok(x, RULE[d]) for x in det], index=s.gid) for d in ['AMP', 'AUG', 'AXO', 'CHL', 'FOX']}
rows = []
for d in ['AMP', 'AUG', 'AXO', 'CHL', 'FOX']:
    r = pd.read_csv(f'results/gr1_gcn/regression_{d}_test_predictions.csv').set_index('genome_id')
    tr = [gen[i] for i in sp[d]['train'] + sp[d]['val']]
    assert not set(tr) & set(r.index), 'test trung train'
    lt = np.log2(r.MIC)
    pr = prof[d]; trm = np.log2(mic.loc[tr, d])
    table = trm.groupby(pr.reindex(tr).values).agg(lambda v: v.mode().iloc[0]); glob = trm.mode().iloc[0]
    look = pr.reindex(r.index).map(table).fillna(glob)
    gcn = np.round(np.log2(np.clip(r.prediction_MIC, 1e-3, None)))
    ea = lambda q: (np.abs(q - lt) <= 1).mean()
    hard = lt != glob
    rows.append(dict(thuoc=d, n_test=len(r), EA_muc_san=round(ea(glob), 4), EA_GCN=round(ea(gcn), 4), EA_bang_tra=round(ea(look), 4),
                     ca_kho=int(hard.sum()), EA_kho_GCN=round((np.abs(gcn - lt) <= 1)[hard].mean(), 4),
                     EA_kho_bang_tra=round((np.abs(look - lt) <= 1)[hard].mean(), 4),
                     dung_bac_GCN=round((gcn == lt).mean(), 4), dung_bac_bang_tra=round((look == lt).mean(), 4)))
B = pd.DataFrame(rows); print(B.to_string()); print(B.drop(columns='thuoc').mean().round(4)); B.to_csv(OUT + 'mic_bang_tra_vs_gcn.csv', index=False)
