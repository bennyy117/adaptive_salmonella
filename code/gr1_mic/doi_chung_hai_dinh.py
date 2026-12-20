"""Chay tiep doi chung dinh danh: neu phan bo that KHONG phai mot dinh, thi Gauss co kiem duyet
chay di dau?

Gia thuyet: o ceftriaxone, mu khop ra -15,38 (13 bac duoi san panel) KHONG phai vi kiem duyet, ma vi
phan bo that co mot dinh lon o san cong mot duoi dai len cao, ma mot Gauss don dinh khong ta duoc.
"""
import sys
import numpy as np, pandas as pd
sys.path.insert(0,'code/gr1_mic'); sys.stdout.reconfigure(encoding='utf-8')
pd.set_option('display.width',240)
import chay_hc as H
rng=np.random.default_rng(5)
n=1600
rows=[]
for ty_le_duoi in [0.0,0.02,0.05,0.10,0.20,0.35]:
    k=int(n*ty_le_duoi)
    nen=rng.normal(-1.0,0.8,size=n-k)          # dinh chinh, thap
    duoi=rng.normal(5.0,0.8,size=k)            # duoi dai len cao, nhu bo gen mang gene khang
    t_that=np.concatenate([nen,duoi])
    san=0.0
    bac=np.ceil(t_that); dau=np.where(bac<=san,'<=','='); t=np.clip(bac,san,None)
    lo,hi=H.intervals(t,dau)
    mu,sg=H.fit_const(lo,hi)
    l0=H.cens_ll(mu,sg,lo,hi).mean(); l4=H.cens_ll(mu-4,sg,lo,hi).mean()
    rows.append(dict(ty_le_duoi_cao=ty_le_duoi, ty_le_kiem_duyet=round(float((dau=='<=').mean()),3),
                     mu_khop=round(mu,2), sigma_khop=round(sg,2),
                     mu_duoi_san_bao_nhieu_bac=round(san-mu,2),
                     do_cong_khi_doi_4_bac=round(float(l0-l4),4)))
R=pd.DataFrame(rows)
print(R.to_string(index=False))
R.to_csv('results/mic_kiem_duyet_20270124/doi_chung_hai_dinh.csv',index=False)
print()
print("Doc: cang co duoi cao thi Gauss don dinh cang phai keo mu xuong va keo sigma len de phu ca hai")
print("cho, nen uoc luong diem thanh vo nghia. Day la sai DANG MO HINH, khong phai loi cua kiem duyet.")
