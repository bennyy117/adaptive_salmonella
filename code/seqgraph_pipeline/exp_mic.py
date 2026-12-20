"""Exp A (C13): MIC regression + essential agreement (+/-1 two-fold dilution).
Clinical metric a la Nguyen 2019. Internal Typhimurium (mic.csv), repeated 5x5 CV,
mechanism (allele determinants) vs accessory presence. Bootstrap CI on pooled OOF."""
import sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.feature_selection import SelectKBest, f_regression
from sklearn.model_selection import StratifiedKFold
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD)
RESULTS="/Users/nloan/Downloads/salmonella/results"
RNG=np.random.RandomState(7)
DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET"]

mic=pd.read_csv(f"{OLD}/features/mic.csv",index_col=0)
alle=pd.read_csv(f"{OLD}/features/determ_allele.csv",index_col=0)
acc=np.load(f"{OLD}/features/accessory.npz",allow_pickle=True)
accdf=pd.DataFrame(acc["X"],index=acc["genomes"],columns=acc["genes"])
common=[g for g in mic.index if g in alle.index and g in accdf.index]
mic=mic.loc[common]; alle=alle.loc[common]; accdf=accdf.loc[common]
Xalle=alle.to_numpy().astype(float); Xacc=accdf.to_numpy().astype(float)

def log2mic(v): return np.log2(v.astype(float))

def cv_predict(X, y, kind, reps=5, folds=5):
    """pooled OOF predictions over repeats -> return array (reps, N) of predictions."""
    ybin=(y>np.median(y)).astype(int)  # stratify by high/low mic
    preds=np.zeros((reps,len(y)))
    for rep in range(reps):
        skf=StratifiedKFold(folds,shuffle=True,random_state=rep)
        oof=np.zeros(len(y))
        for tr,te in skf.split(X,ybin):
            Xtr,Xte=X[tr],X[te]
            if kind=="acc":
                k=min(300,Xtr.shape[1]); sel=SelectKBest(f_regression,k=k).fit(Xtr,y[tr])
                Xtr,Xte=sel.transform(Xtr),sel.transform(Xte)
            m=RandomForestRegressor(n_estimators=300,n_jobs=-1,random_state=rep).fit(Xtr,y[tr])
            oof[te]=m.predict(Xte)
        preds[rep]=oof
    return preds

def ea_metrics(y,pred):
    err=pred-y
    return dict(EA=float((np.abs(err)<=1).mean()),         # within +/-1 dilution
                exact=float((np.abs(err)<=0.5).mean()),      # same dilution (rounded)
                rmse=float(np.sqrt((err**2).mean())),
                bias=float(err.mean()))

rows=[]
for drug in DRUGS:
    y=log2mic(mic[drug]).to_numpy()
    for kind,X in [("mechanism",Xalle),("accessory",Xacc)]:
        preds=cv_predict(X,y,"alle" if kind=="mechanism" else "acc")
        # mean over repeats per genome, then metrics; bootstrap CI over genomes
        pm=preds.mean(0)
        pt=ea_metrics(y,pm)
        N=len(y); boot={k:[] for k in pt}
        for _ in range(1000):
            idx=RNG.randint(0,N,N); m=ea_metrics(y[idx],pm[idx])
            for k in m: boot[k].append(m[k])
        ci={k:(np.percentile(boot[k],2.5),np.percentile(boot[k],97.5)) for k in pt}
        rows.append(dict(drug=drug,features=kind,n=N,
                         EA=round(pt["EA"],4),EA_lo=round(ci["EA"][0],4),EA_hi=round(ci["EA"][1],4),
                         exact=round(pt["exact"],4),rmse=round(pt["rmse"],4),bias=round(pt["bias"],4)))
        print(f"{drug:4s} {kind:10s} EA={pt['EA']:.3f} [{ci['EA'][0]:.3f},{ci['EA'][1]:.3f}] "
              f"exact={pt['exact']:.3f} rmse={pt['rmse']:.3f} bias={pt['bias']:+.3f}",flush=True)

out=pd.DataFrame(rows); out.to_csv(f"{RESULTS}/mic_essential_agreement.csv",index=False)
print("\n=== mean EA over 7 drugs ===")
print(out.groupby("features")[["EA","exact","rmse"]].mean().round(3))
print("wrote mic_essential_agreement.csv")
