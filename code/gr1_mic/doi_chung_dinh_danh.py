"""Doi chung dinh danh: khi kiem duyet trai qua nang, tham so cua Gauss co kiem duyet co con
xac dinh duoc khong?

Sinh du lieu tu mot su that DA BIET, roi tang dan san cua panel, va xem uoc luong mu chay di dau.
"""
import sys
import numpy as np, pandas as pd
sys.path.insert(0,'code/gr1_mic'); sys.stdout.reconfigure(encoding='utf-8')
pd.set_option('display.width',230)
import chay_hc as H
rng=np.random.default_rng(11)
mu_that, sg_that, n = 1.0, 1.2, 1500
t_that = rng.normal(mu_that, sg_that, size=n)
rows=[]
for san in [-4.0,-2.0,-1.0,0.0,1.0,2.0,3.0]:
    bac=np.ceil(t_that); dau=np.where(bac<=san,'<=','='); t=np.clip(bac,san,None)
    lo,hi=H.intervals(t,dau)
    mu,sg=H.fit_const(lo,hi)
    # do cong cua log hop ly: chenh lech khi doi mu di 4 bac
    l0=H.cens_ll(mu,sg,lo,hi).mean(); l4=H.cens_ll(mu-4,sg,lo,hi).mean()
    rows.append(dict(san_panel=san, ty_le_kiem_duyet=round(float((dau=='<=').mean()),3),
                     mu_that=mu_that, mu_khop=round(mu,2), sigma_khop=round(sg,2),
                     mu_lech_khoi_that=round(mu-mu_that,2),
                     log_hop_ly_phang_khi_doi_4_bac=round(float(l0-l4),4)))
R=pd.DataFrame(rows)
print(R.to_string(index=False))
R.to_csv('results/mic_kiem_duyet_20270124/doi_chung_dinh_danh.csv',index=False)
print()
print("Doc: khi ty le kiem duyet vuot khoang 0,7 thi mu khop chay rat xa su that va log hop ly gan nhu")
print("phang, tuc tham so khong con xac dinh duoc tu du lieu.")
