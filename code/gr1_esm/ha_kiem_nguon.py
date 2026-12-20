"""Kiem: trong bang genome_amr cua BV-BRC, dong KHONG co laboratory_typing_method co dung la
du doan cua mo hinh (evidence = Computational Method) khong?"""
import json, sys, urllib.request, urllib.parse, time
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8"); pd.set_option('display.width',240)
UA={"Accept":"application/json","User-Agent":"research-script","Content-Type":"application/x-www-form-urlencoded"}
def post(ep, body, tries=4):
    for t in range(tries):
        try:
            rq=urllib.request.Request(f"https://www.bv-brc.org/api/{ep}/", data=body.encode(), headers=UA)
            with urllib.request.urlopen(rq, timeout=180) as r: return json.loads(r.read().decode())
        except Exception as e:
            print('  lai',t,type(e).__name__,str(e)[:90]); time.sleep(2+3*t)
    return []
ids = [l.split(',')[0] for l in open('results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv').read().splitlines()[1:41] if l]
js = post("genome_amr", "and(in(genome_id,(%s)),eq(antibiotic,ciprofloxacin))"
          "&select(genome_id,antibiotic,evidence,measurement,measurement_sign,measurement_value,"
          "laboratory_typing_method,computational_method,testing_standard)&limit(5000)" % ",".join(ids))
D = pd.DataFrame(js)
print("so dong lay ve:", len(D), "tren", len(ids), "bo gen")
print("\n=== evidence x (co laboratory_typing_method?) ===")
D['co_pp'] = D.get('laboratory_typing_method', pd.Series(index=D.index, dtype=object)).notna()
print(pd.crosstab(D.evidence, D.co_pp).to_string())
print("\n=== kieu viet gia tri theo evidence ===")
for ev, g in D.groupby('evidence'):
    print(f"  {ev}: n={len(g)}, gia tri={list(g.measurement.head(6))}, "
          f"computational_method={g.get('computational_method', pd.Series(dtype=object)).dropna().unique()[:2]}")
print("\n=== bo gen co CA HAI, xem chung lech bao nhieu ===")
lab = D[D.evidence=='Laboratory Method'].drop_duplicates('genome_id').set_index('genome_id')
com = D[D.evidence=='Computational Method'].drop_duplicates('genome_id').set_index('genome_id')
both = lab.index.intersection(com.index)
import numpy as np
GRID=np.array([2.0**k for k in range(-8,8)])
def canon(x):
    try: v=float(str(x).lstrip('<=>'))
    except Exception: return np.nan
    return GRID[np.argmin(np.abs(np.log2(GRID)-np.log2(v)))] if v>0 else np.nan
t=pd.DataFrame({'lab':[canon(lab.measurement[g]) for g in both],
                'may':[canon(com.measurement[g]) for g in both]}, index=both)
t['lech_bac']=np.log2(t.may/t.lab)
print(f"  {len(both)} bo gen co ca hai; lech (bac log2):", t.lech_bac.value_counts().sort_index().to_dict())
print(f"  khop hoan toan: {(t.lech_bac==0).mean():.3f}")
