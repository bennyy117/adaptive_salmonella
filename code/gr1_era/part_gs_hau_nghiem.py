"""Mo ta hau nghiem dem 58 (KHONG phai phep thu): moi ung vien vuot nguong duoc xem lai theo serovar, va mot phep thu trong tung serovar.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_gs_hau_nghiem.py > results/co_che_khac_20270115/part_gs_hau_nghiem_console.txt
"""
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/co_che_khac_20270115"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.stdout.reconfigure(encoding="utf-8")
import cat as K  # noqa: E402

pd.set_option("display.width", 240)
X, Y, serovar = K.load_external()
S = pd.read_csv(OUT / "gs_card.csv", dtype=str)
C = S[(S.property != "_KHONG_CO") & (S.source == "CARD")].copy(); C["product"] = C["product"].fillna("")
co = {str(g): set(d["product"]) for g, d in C.groupby("genome_id")}
print("MO TA HAU NGHIEM, KHONG PHAI PHEP THU\n")
f = OUT / "gs_cap.csv"
if not f.exists():
    print("chua co gs_cap.csv"); raise SystemExit
D = pd.read_csv(f)
vuot = D[D.vuot] if "vuot" in D.columns else D.head(0)
print(f"so cap vuot nguong Bonferroni: {len(vuot)}")
if not len(vuot):
    print("\nKhong co ung vien nao, nen khong co gi de xem lai theo serovar.")
    print("Nam cap co p nho nhat, de nguoi doc tu xem:")
    print(D.head(5)[["thuoc", "yeu_to", "khang_co", "khang", "nhay_co", "nhay", "p"]].to_string(index=False))
    raise SystemExit
sv = {str(g): str(s) for g, s in serovar.items()} if hasattr(serovar, "items") else {}
for r in vuot.itertuples():
    t, p_ = r.thuoc, r.yeu_to
    fams = [x for x in K.CN.FAM_DRUG.get(t, []) if x in X.columns]
    trong = (X[fams].sum(axis=1) == 0) if fams else pd.Series(True, index=X.index)
    y = Y[t]; dung = trong & y.notna()
    gs = [str(g) for g in X.index[dung]]
    nhan = {str(g): int(v) for g, v in y[dung].items()}
    print(f"\n=== {t} | {p_}")
    dong = []
    for s_ in sorted({sv.get(g, "?") for g in gs}):
        kh = [g for g in gs if sv.get(g, "?") == s_ and nhan[g] == 1]
        nh = [g for g in gs if sv.get(g, "?") == s_ and nhan[g] == 0]
        a = sum(1 for g in kh if p_ in co.get(g, set())); c = sum(1 for g in nh if p_ in co.get(g, set()))
        dong.append(dict(serovar=s_, khang=len(kh), khang_co=a, nhay=len(nh), nhay_co=c))
    B = pd.DataFrame(dong)
    print(B.to_string(index=False))
    noi = B[(B.khang >= 3) & (B.nhay >= 3)]
    if len(noi):
        a, b = int(noi.khang_co.sum()), int(noi.khang.sum() - noi.khang_co.sum())
        c, d = int(noi.nhay_co.sum()), int(noi.nhay.sum() - noi.nhay_co.sum())
        o, p2 = fisher_exact([[a, b], [c, d]], alternative="greater")
        print(f"   trong cac serovar co ca hai ben: khang {a}/{a + b} | nhay {c}/{c + d} | ti so chenh {o:.2f} | p {p2:.4g}")
    else:
        print("   khong serovar nao co ca hai ben du lon: ung vien nay hoan toan la so sanh giua serovar")
