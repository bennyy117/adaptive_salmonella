"""06/12/2026 dot 3: do lai cac mo hinh da luu khi bo ca I, va so voi luat allele tren cung tap test."""
import sys, numpy as np, pandas as pd
from scipy.stats import binomtest
sys.stdout.reconfigure(encoding='utf-8')
OUT = 'results/gr1_newgap_20261206/'
s = pd.read_csv('data/gr1_gcn/source_samples.csv')
m = pd.read_csv('data/gr1_gcn/SAMN2GCA.txt', sep='\t').set_index('GenBank').BioSample
s2 = s.set_index('NCBI Accession Number'); det = s2['Resistance Determinants'].fillna('')
RULE = {'AMP': r'blaCMY|blaCARB|blaTEM|blaCTX|blaOXA|blaSHV', 'AUG': r'blaCMY|blaCARB',
        'AXO': r'blaCMY|blaCTX|blaSHV', 'CHL': r'floR|cmlA|catA', 'FOX': r'blaCMY'}
G = 'results/gr1_gcn/'
MODELS = {'GCN goc': G + 'classification_{d}_test_predictions.csv',
          'GCN sua readout': G + 'readout_20261114/test_predictions_M1_norm_{d}.csv',
          'Tap gene G3': G + 'geneset_20261115/test_predictions_G3_wide_attn_{d}.csv',
          'LR 18125 cot': G + 'geneset_20261115/lr18125_test_{d}.csv'}
def met(y, p):
    tp = int((y & p).sum()); fn = int((y & ~p).sum()); fp = int((~y & p).sum())
    f1 = 2 * tp / max(2 * tp + fn + fp, 1)
    return f1, fn / max(y.sum(), 1), fp / max((~y).sum(), 1)
rows = []; mc = []
for d, pat in RULE.items():
    for name, path in list(MODELS.items()) + [('Luat allele', None)]:
        f = pd.read_csv(MODELS['LR 18125 cot'].format(d=d))
        if path: f = pd.read_csv(path.format(d=d))
        bs = f.genome_id.map(m); concl = bs.map(s2[f'{d} Concl'])
        y = f.y.astype(int).astype(bool).values
        p = bs.map(det).str.contains(pat).values if path is None else (f.probability.values >= 0.5)
        keep = (concl != 'I').values
        f1a, vmea, mea = met(y, p); f1b, vmeb, meb = met(y[keep], p[keep])
        rows.append(dict(thuoc=d, mo_hinh=name, n_test=len(y), ca_I=int((~keep).sum()), F1_gop_I=round(f1a, 4), VME_gop_I=round(vmea, 4),
                         ME=round(mea, 4), F1_bo_I=round(f1b, 4), VME_bo_I=round(vmeb, 4)))
        if path is None: rule_p, rule_y = p, y
    f = pd.read_csv(MODELS['Tap gene G3'].format(d=d)); g3 = f.probability.values >= 0.5
    b = int(((rule_p == rule_y) & (g3 != rule_y)).sum()); c = int(((rule_p != rule_y) & (g3 == rule_y)).sum())
    mc.append(dict(thuoc=d, luat_dung_G3_sai=b, G3_dung_luat_sai=c, p=round(binomtest(b, b + c).pvalue, 4) if b + c else 1.0))
R = pd.DataFrame(rows); print(R.to_string()); R.to_csv(OUT + 'mo_hinh_bo_I_va_luat.csv', index=False)
avg = R.groupby('mo_hinh')[['F1_gop_I', 'VME_gop_I', 'ME', 'F1_bo_I', 'VME_bo_I']].mean().round(4); print(avg); avg.to_csv(OUT + 'mo_hinh_trung_binh.csv')
M = pd.DataFrame(mc); print(M); M.to_csv(OUT + 'luat_vs_G3_mcnemar.csv', index=False)
tb = M[['luat_dung_G3_sai', 'G3_dung_luat_sai']].sum(); print('gop', tb.to_dict(), binomtest(int(tb.iloc[0]), int(tb.sum())).pvalue)
