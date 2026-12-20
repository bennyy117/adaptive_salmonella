"""HAU NGHIEM: chay lai duong tu choi nhung cham sai so tren cach doc BAC LON NHAT.

Tien dang ky chot cham tren cach doc KY VONG, va HF1 da truot theo do. Nhung do tin C1 la xac suat
cua BAC LON NHAT, nen no noi ve bac chu khong noi ve ky vong; hai thu lech nhau. Tep nay do lai de
biet bao nhieu phan cua cho truot la do lech ay. Day la HAU NGHIEM, khong duoc tinh vao so.

Giu nguyen tap 9 thuoc da chot theo quy tac rong cua tien dang ky.
"""
import sys
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width',240)
O='results/mic_tu_choi_20270125/'
D=pd.read_csv(O+'hf_do_tin.csv', dtype={'key':str})
DU=sorted(pd.read_csv(O+'hf_duong.csv').query('du_don_vi').thuoc.unique())
print("tap 9 thuoc giu nguyen nhu tien dang ky:", DU)
rng=np.random.default_rng(42)
MUC=[1.0,0.9,0.8,0.7,0.6,0.5]
def khoa(g,c):
    if c=='C1': return -g.p_max.to_numpy()
    if c=='C2': return g.entropy.to_numpy()
    if c=='C3': return g.be_rong_80.to_numpy()
    if c=='G':  return g.so_ho_gene.to_numpy()
    if c=='N':  return g.ho_so_chua_thay.to_numpy().astype(float)
    return rng.random(len(g))
rows=[]
for ab,g in D[D.thuoc.isin(DU)].groupby('thuoc'):
    sai=(np.abs(np.round(g.M2_bac_lon)-g.t)>1).to_numpy()
    for c in ['C1','C2','C3','R','G','N']:
        lan=20 if c in ('R','N','G') else 5
        acc={m:[] for m in MUC}
        for _ in range(lan):
            o=np.lexsort((rng.random(len(g)), khoa(g,c)))
            s=sai[o]
            for m in MUC:
                k=max(1,int(round(m*len(s)))); acc[m].append(float(s[:k].mean()))
        for m in MUC: rows.append(dict(thuoc=ab,cach=c,do_phu=m,ty_le_sai=float(np.mean(acc[m]))))
R=pd.DataFrame(rows); R.to_csv(O+'hf_hau_nghiem_bac.csv',index=False)
g80=R[R.do_phu==0.8].pivot(index='thuoc',columns='cach',values='ty_le_sai')
g100=R[R.do_phu==1.0].pivot(index='thuoc',columns='cach',values='ty_le_sai')
print("\n=== cham theo BAC LON NHAT (hau nghiem), do phu 0,8 ===")
print(pd.concat([g100.C1.rename('sai_goc'),g80[['C1','C2','C3','G','N','R']]],axis=1).round(4).to_string())
for c in ['C1','C2','C3','G','N']:
    print(f"  {c} tot hon ngau nhien o {int((g80[c]<g80.R).sum())} / 9 thuoc")
cat=1-(g80.C1/g100.C1)
print(f"\n  muc cat tuong doi cua C1: trung binh {cat.mean():.4f}")
print(f"  tung thuoc: {cat.round(3).to_dict()}")
print("\n(nhac lai: cham theo KY VONG nhu da chot thi C1 tot hon ngau nhien o 4 / 9)")
