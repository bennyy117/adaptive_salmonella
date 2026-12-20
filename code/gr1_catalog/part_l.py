"""Dot L: chuyen danh muc sua sang cohort noi bo (Typhimurium), noi no khong duoc suy ra.

  python code/gr1_catalog/part_l.py > results/gr1_catalog_20261208/part_l_console.txt
"""
import numpy as np
import pandas as pd
import cat as K

K.utf8()
Xe, Ye, serovar = K.load_external()
Xi, Yi, s, nodet = K.load_internal()
print(f"{len(Xi)} bo gen noi bo | nhan theo thuoc: {{{', '.join(f'{d}: {int(Yi[d].notna().sum())}' for d in K.DRUGS)}}}")
print("ca khang noi bo:", {d: int(Yi[d].sum()) for d in K.DRUGS})
print("CHU Y: AUG, CHL, FOX, TET co muc I (68, 11, 8, 4 bo gen) da bo, nhu cach lam o cohort ngoai.")
print("CHU Y: GEN, NAL, CIP lay tu cot Resistance Pattern, khong co muc I rieng.")

# danh muc sua suy CHI tu cohort ngoai, khong dung mot dong noi bo nao
a_ext = K.audit(Xe, Ye, K.CN.FAM_DRUG)
cat_sua = K.revise(a_ext, K.CN.FAM_DRUG)
print("danh muc sua (suy tu 8 serovar ngoai):"); print(K.fmt_cat_diff(K.CN.FAM_DRUG, cat_sua))

print("=" * 30, "L1 danh muc goc so voi danh muc sua tren 1.167 bo gen noi bo")
t_goc = K.score(Xi, Yi, K.CN.FAM_DRUG); t_sua = K.score(Xi, Yi, cat_sua)
cmp = t_goc.merge(t_sua, on=["thuoc", "n", "R"], suffixes=("_goc", "_sua"))
print(cmp[["thuoc", "n", "R", "FN_goc", "FN_sua", "FP_goc", "FP_sua",
           "bo_sot_goc", "bo_sot_sua", "bao_nham_goc", "bao_nham_sua", "f1_goc", "f1_sua"]].round(4).to_string(index=False))
cmp.round(4).to_csv(K.OUT / "l1_internal_by_drug.csv", index=False)
p_goc, p_sua = K.pooled(t_goc), K.pooled(t_sua)
print("gop danh muc goc:", p_goc)
print("gop danh muc sua:", p_sua)
d_fp = (p_goc["FP"] - p_sua["FP"]) / max(p_goc["FP"], 1)
d_fn = p_sua["FN"] - p_goc["FN"]
print(f"L1 bao nham ha {d_fp:.1%} (can tu 20%) | o bo sot tang {d_fn:+d} (can khong qua 5) -> "
      f"{'dat' if (d_fp >= 0.20 and d_fn <= 5) else 'TRUOT'}")

print("-" * 20, "L1b doi chieu: luat allele cua chinh bang NARMS (khong qua ma tran ho)")
import sys
sys.path.insert(0, str(K.ROOT / "code/gr1_residual"))
import common as C   # noqa: E402
ALLELE = {"AMP": C.GENE["AMP"], "AXO": C.GENE["AXO"], "CHL": C.GENE["C"], "FIS": C.GENE["Su"],
          "TET": C.GENE["T"], "GEN": C.GENE["Gen"]}
rows = []
for d, pat in ALLELE.items():
    y = Yi[d].dropna(); g = s.det.reindex(y.index).map(lambda x: C.has(x, pat)).to_numpy()
    yb = y.to_numpy() > 0
    rows.append(dict(thuoc=d, n=len(y), R=int(yb.sum()), FN=int((yb & ~g).sum()), FP=int((~yb & g).sum())))
print(pd.DataFrame(rows).to_string(index=False))
print("(luat allele cua dinh nghia noi bo da khong he liet aph vao GEN, nen loi nay la loi cua rieng")
print(" tang ho gene thong nhat, dung cho moi phep so cohort ngoai tu 20/11 tro di.)")

print("=" * 30, "L2 20 bo gen 'khang ma trong gene' cua 06/12")
t = C.genome_table(s.loc[Xi.index])
bad = t.index[t.nFN >= 1]
print(f"{len(bad)} bo gen co it nhat mot o khang ma trong gene")
nd = s.nodet.reindex(bad)
print("trong so do, so bo gen khong co MOT determinant nao:", int(nd.sum()))
cuu = 0
for gid in bad:
    for d in K.DRUGS:
        if Yi.at[gid, d] == 1.0:
            g_old = K.rule_pred(Xi.loc[[gid]], K.CN.FAM_DRUG, d)[0]
            g_new = K.rule_pred(Xi.loc[[gid]], cat_sua, d)[0]
            if (not g_old) and g_new:
                cuu += 1
                print(f"  cuu duoc: {gid} {d}")
print(f"L2 du doan cuu 0 o -> cuu duoc {cuu} o -> {'dat' if cuu == 0 else 'TRUOT'}")

print("=" * 30, "L3 (them, khong chot truoc) danh muc sua lam gi o 7 thuoc chinh noi bo")
print("khong doi o 7 thuoc chinh tru AXO; chi GEN, CIP, AXO co thay doi. So o doi:")
for d in K.DRUGS:
    y = Yi[d].dropna()
    po = K.rule_pred(Xi.loc[y.index], K.CN.FAM_DRUG, d)
    pn = K.rule_pred(Xi.loc[y.index], cat_sua, d)
    if (po != pn).any():
        yb = y.to_numpy() > 0
        print(f"  {d}: {int((po != pn).sum())} o doi | tot len {int(((po != pn) & (pn == yb)).sum())}"
              f" | xau di {int(((po != pn) & (po == yb)).sum())}")
