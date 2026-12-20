import sys, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width',230)
O='results/mic_kiem_duyet_20270124/'
R=pd.read_csv(O+'hd_ket_qua.csv')
ec=R.pivot(index='thuoc',columns='nhanh',values='EA_chat')
ek=R.pivot(index='thuoc',columns='nhanh',values='EA_khoan')
ll=R.pivot(index='thuoc',columns='nhanh',values='log_hop_ly')
cen=R.groupby('thuoc').kiem_duyet.first()
n=len(ec)
print("=== CHAM DU DOAN DOT HD ===")
# HD1: hai cach tinh xep hang B2 voi M1 nguoc nhau
dao=((ec.B2>ec.M1)!=(ek.B2>ek.M1))
print(f"HD1 hai cach tinh dao thu hang B2 voi M1: {int(dao.sum())} tren {n} -> {'DAT' if dao.sum()>=6 else 'TRUOT'} (can 6)")
if dao.sum(): print("     thuoc dao:", list(ec.index[dao]))
# HD2: swing cua M1 tuong quan voi kiem duyet
sw=(ek.M1-ec.M1); r=float(np.corrcoef(cen.reindex(sw.index), sw)[0,1])
print(f"HD2 tuong quan giua swing cua M1 va ty le kiem duyet: r = {r:.3f} -> {'DAT' if r>=0.6 else 'TRUOT'} (can 0,6)")
print(f"     swing lon nhat {sw.max():.3f} ({sw.idxmax()}), nho nhat {sw.min():.3f} ({sw.idxmin()})")
# HD3, HD4
h3=int((ll.M2>ll.M1).sum()); print(f"HD3 M2 hon M1 tren log hop ly (thuoc do chung): {h3} -> {'DAT' if h3>=10 else 'TRUOT'} (can 10)")
h4=int((ec.M2>ec.M1).sum()); print(f"HD4 M2 hon M1 tren EA chat: {h4} -> {'DAT' if h4>=10 else 'TRUOT'} (can 10)")
# HD5
h5=int(((ek.B1>ek.B2)&(ek.B1>ek.M2)).sum())
print(f"HD5 tren EA khoan dung, B1 KHONG con hon ca B2 lan M2 o tu 10 thuoc: B1 hon o {h5} thuoc -> {'DAT' if (n-h5)>=10 else 'TRUOT'}")
# HD6, HD7
arms=['B0','B0m','B1','B2','B3','M1','M2']
h6=int((ec[arms].idxmax(axis=1)=='B3').sum()); print(f"HD6 B3 dung dau EA chat: {h6} -> {'DAT' if h6>=10 else 'TRUOT'} (can 10)")
h7=int((ll[arms].idxmax(axis=1)!='B3').sum()); print(f"HD7 B3 KHONG dung dau log hop ly: {h7} -> {'DAT' if h7>=7 else 'TRUOT'} (can 7)")
print("     dung dau log hop ly theo thuoc:", ll[arms].idxmax(axis=1).value_counts().to_dict())
print()
print("=== Swing cua quy uoc, tung thuoc (EA khoan dung tru EA chat, nhanh M1) ===")
T=pd.DataFrame({'kiem_duyet':cen.reindex(sw.index).round(3),'EA_chat':ec.M1.round(3),
                'EA_khoan':ek.M1.round(3),'swing':sw.round(3)}).sort_values('kiem_duyet',ascending=False)
print(T.to_string())
T.to_csv(O+'hd_swing.csv')
