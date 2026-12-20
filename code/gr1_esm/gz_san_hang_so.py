"""San hang so (B0): chi doan trung binh cua tap huan luyen, khong dung dac trung nao.
Neu mot cach doc khong hon san nay thi no khong du doan gi ca, chi la co ve tot vi co manh ve
trung binh. Day la moc du an van goi la 'san hang so'."""
import sys, numpy as np, pandas as pd
from pathlib import Path
ROOT=Path('.').resolve(); sys.path.insert(0,'code/gr1_esm')
sys.stdout.reconfigure(encoding="utf-8"); pd.set_option('display.width',220)
import chay_gz as G
out=Path('results/esm_qrdr_20270123')
ref,D=G.load_data(out)
D['profile']=D.apply(G.qrdr_profile,axis=1)
D['n_qrdr']=D.profile.map(lambda p:0 if p=='WT' else len(p.split('+')))
D=D[D.mic.notna()&D.serovar.notna()]; D['y']=np.log2(D.mic)
mu=D[D.n_qrdr>0]; keys=list(mu.index); Y=mu.y.to_numpy(); SV=mu.serovar.to_numpy()
sub_of={k:mu.profile[k].split('+') for k in keys}
all_subs=sorted({s for v in sub_of.values() for s in v})
rare={s:sum(1 for k in keys if s in sub_of[k]) for s in all_subs}
g_sub=np.array([min(sub_of[k],key=lambda s:rare[s]) for k in keys])
print(f"n={len(Y)}  log2 MIC: trung binh {Y.mean():.2f}  do lech chuan {Y.std():.3f}  "
      f"min {Y.min():.1f} max {Y.max():.1f}")
for nm,gr in [('bo mot thay the',g_sub),('bo mot serovar',SV)]:
    pred=np.full(len(Y),np.nan)
    for g in np.unique(gr):
        te=gr==g; tr=~te
        if tr.sum()<8: continue
        pred[te]=Y[tr].mean()
    ok=np.isfinite(pred)
    rmse=np.sqrt(((pred[ok]-Y[ok])**2).mean())
    print(f"\n=== {nm}: SAN HANG SO B0 = {rmse:.3f}  (n={ok.sum()}) ===")
    for g in np.unique(gr):
        te=gr==g; tr=~te
        if tr.sum()<8: continue
        print(f"    bo {str(g):22s} n_te={te.sum():3d}  y_te trung binh {Y[te].mean():6.2f}  "
              f"y_tr trung binh {Y[tr].mean():6.2f}  sai lech {abs(Y[te].mean()-Y[tr].mean()):5.2f}")
print("\n=== so voi ket qua CV long nhau ===")
R=pd.read_csv(out/'gz_long_nhau.csv').set_index('dac_trung')
print(R[['rmse_bo_thay_the','rmse_bo_serovar']].sort_values('rmse_bo_thay_the').to_string())
