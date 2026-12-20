"""06/12/2026: hai phep do moi tren du lieu co san, dong hai gap cua deck 53."""
import sys, pandas as pd, numpy as np
sys.stdout.reconfigure(encoding='utf-8')
OUT='results/gr1_newgap_20261206/'
# A. AUG ba muc S/I/R bang allele beta lactamase
s=pd.read_csv('data/gr1_gcn/source_samples.csv')
det=s['Resistance Determinants'].fillna('')
has=lambda a: det.str.contains(a,regex=False)
pred=np.where(has('blaCMY'),'R',np.where(has('blaCARB'),'I','S'))
s['pred3']=pred; y=s['AUG Concl']
ct=pd.crosstab(y,s.pred3,margins=True); print(ct); ct.to_csv(OUT+'aug_3lop_bang.csv')
acc3=(y==s.pred3).mean(); print('acc3',round(acc3,4),'n',len(s))
rows=[]
for name,lab,pr in [('Gop I vao R (nhanh graph)',y.isin(['I','R']),s.pred3.isin(['I','R'])),
                    ('Bo I (nhanh trinh tu)',y=='R',s.pred3=='R'),
                    ('Ba muc, luat allele',None,None)]:
    if lab is None: rows.append([name,len(s),'',f'{acc3:.4f}','','']);continue
    m=(y!='I') if 'Bo I' in name else np.ones(len(s),bool)
    L,P=lab[m],pr[m]; tp=(L&P).sum(); fn=(L&~P).sum(); fp=(~L&P).sum(); tn=(~L&~P).sum()
    rows.append([name,m.sum(),int(L.sum()),f'{(tp+tn)/m.sum():.4f}',f'{fn/max(L.sum(),1):.4f}',f'{fp/max((~L).sum(),1):.4f}'])
r=pd.DataFrame(rows,columns=['dinh_nghia','n','so_ca_duong','accuracy','VME','ME']);print(r);r.to_csv(OUT+'aug_dinh_nghia.csv',index=False)
# ca sai cua luat ba muc
bad=s[y!=s.pred3]; print(pd.crosstab(bad['AUG Concl'],bad.pred3)); print(bad['AUG Rslt'].value_counts())
bad[['Specimen ID','Data Year','AUG Rslt','AUG Concl','pred3','Resistance Determinants']].to_csv(OUT+'aug_ca_sai.csv',index=False)
# B. STR: thong nhat breakpoint tren cohort ngoai (nhan broth do that)
d=pd.read_csv('results/gr1_str_20261129/external_str_broth.csv')
exact=d.sign.isin(['=','>'])
def m(y,r):
    tp=((y==1)&(r==1)).sum();fn=((y==1)&(r==0)).sum();fp=((y==0)&(r==1)).sum();tn=((y==0)&(r==0)).sum()
    return dict(n=len(y),R=int(y.sum()),TP=tp,FN=fn,FP=fp,TN=tn,VME=round(fn/y.sum(),4),bao_nham=round(fp/(len(y)-y.sum()),4))
y2=d.y.copy(); y2[(d.mic==32)&(d.sign=='=')]=1   # NARMS tu 2014: >=32 la khang
res=pd.DataFrame([dict(breakpoint='Ban ghi goc, khang khi >32',**m(d.y,d.rule)),
                  dict(breakpoint='NARMS, khang khi >=32',**m(y2,d.rule))]);print(res);res.to_csv(OUT+'str_breakpoint.csv',index=False)
wt=d[(d.rule==0)&exact]; print('MIC chinh xac, khong gene STR:',wt.mic.value_counts().sort_index().to_dict())
car=d[(d.rule==1)&exact]; print('MIC chinh xac, co gene STR:',car.mic.value_counts().sort_index().to_dict())
cen=d[(d.sign=='<=')&(d.mic==32)]; print('MIC <=32 bi kiem duyet:',len(cen),'co gene',int(cen.rule.sum()))
print(d[(d.mic==32)&(d.sign=='=')].prof.value_counts())
