"""V1_non (trung binh residue KHONG dot bien) co phai chi la dau van tay cua DONG khong?

Neu tu V1_non doan duoc serovar gan nhu hoan hao thi no khong phai bieu dien cua phep THAY THE;
no mang da hinh theo dong (parC T57S, S395N, A469S, T620A co o hang nghin bo gen va khac nhau theo
serovar). Khi ay chuyen no hon one-hot o phep bo mot serovar la chuyen DONG, dung cai du an da bac
bo nhieu lan, chu khong phai y tuong cua thay chay duoc."""
import sys, numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0,'code/gr1_esm'); sys.stdout.reconfigure(encoding="utf-8")
pd.set_option('display.width',220)
import chay_gz as G
from gz_long_nhau import build
out=Path('results/esm_qrdr_20270123')
ref,D=G.load_data(out)
D['profile']=D.apply(G.qrdr_profile,axis=1)
D['n_qrdr']=D.profile.map(lambda p:0 if p=='WT' else len(p.split('+')))
D=D[D.mic.notna()&D.serovar.notna()]; D['y']=np.log2(D.mic)
mu=D[D.n_qrdr>0]; keys=list(mu.index); SV=mu.serovar.to_numpy()
Xn=build(ref,mu,keys,'V1_non'); Xm=build(ref,mu,keys,'V1_mut')
X2=build(ref,mu,keys,'B2')
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import cross_val_score, StratifiedKFold
ok=pd.Series(SV).value_counts(); keep=np.isin(SV,ok[ok>=5].index)
cv=StratifiedKFold(5,shuffle=True,random_state=42)
print("=== doan SEROVAR tu tung bieu dien (do chinh xac, CV 5 fold) ===")
print(f"  san doan serovar dong nhat: {ok[ok>=5].max()/keep.sum():.3f}")
for nm,X in [('V1_non (residue khong dot bien)',Xn),('V1_mut (residue dot bien)',Xm),
             ('B2 one-hot thay the',X2)]:
    s=cross_val_score(make_pipeline(StandardScaler(),LogisticRegression(max_iter=3000,C=1.0)),
                      X[keep],SV[keep],cv=cv,scoring='accuracy')
    print(f"  {nm:34s} {s.mean():.3f}")
print("\n=== so da hinh ngoai QRDR theo serovar (nguon cua dau van tay) ===")
d3=pd.read_csv(out/'gz_khoang_cach_3d.csv',dtype={'key':str})
d3['serovar']=D.serovar.reindex(d3.key).to_numpy()
t=pd.crosstab(d3.snp,d3.serovar)
t=t.loc[t.sum(axis=1).sort_values(ascending=False).index[:8]]
print(t.to_string())
