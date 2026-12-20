"""Dem thu nam muoi sau: cham GQ1 toi GQ4 theo PREREGISTRATION_GQ.md.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_gq.py > results/ung_vien_moi_20270113/part_gq_console.txt
"""
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/ung_vien_moi_20270113"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230)


def chuan(x):
    """Chuan hoa ten serovar nhu cac dem truoc, ke ca dang cong thuc khang nguyen."""
    s = str(x or "").strip().lower()
    if not s or s in ("nan", "none", "missing", "not collected", "not applicable", "unknown"):
        return None
    s = s.replace("salmonella enterica subsp. enterica serovar ", "").replace("salmonella enterica serovar ", "")
    s = s.replace("serovar ", "").replace("serotype ", "").strip()
    if "iiia" in s or "arizonae" in s or "18:z4,z23" in s:
        return "IIIa"
    for a, b in (("typhimurium var. 5-", "typhimurium"), ("typhimurium var 5-", "typhimurium"), ("i 4,[5],12:i:-", "typhimurium"),
                 ("4,[5],12:i:-", "typhimurium"), ("4,5,12:i:-", "typhimurium"), ("4,12:i:-", "typhimurium")):
        if s.startswith(a):
            s = b
    return re.sub(r"[^a-z0-9: ,-]", "", s).strip() or None


U = pd.read_csv(OUT / "gq_ung_vien.csv", dtype=str)
B = pd.read_csv(OUT / "gq_biosample.csv", dtype=str)
print(f"ung vien: {len(U)}")
rows = []
for r in U.itertuples():
    x = B[B.bo_gen == r.bo_gen]
    xml = x.xml.iloc[0] if len(x) and isinstance(x.xml.iloc[0], str) else ""
    sv = None
    for ten in ("serovar", "serotype", "sub_species", "strain"):
        m = re.search(rf'attribute_name="{ten}"[^>]*>([^<]+)<', xml, re.I) or re.search(rf'harmonized_name="{ten}"[^>]*>([^<]+)<', xml, re.I)
        if m and chuan(m.group(1)):
            sv = chuan(m.group(1)); nguon = ten; break
    else:
        nguon = None
    rows.append(dict(bo_gen=r.bo_gen, biosample=r.biosample, sv_biosample=sv, nguon_truong=nguon,
                     sv_ghi=chuan(r.sv_ghi), ss_bo_gen=chuan(r.ss_bo_gen), du_an=r.du_an))
R = pd.DataFrame(rows)
R["trung_ban_ghi"] = (R.sv_biosample.notna()) & (R.sv_biosample == R.sv_ghi)
R["trung_bo_gen"] = (R.sv_biosample.notna()) & (R.sv_biosample == R.ss_bo_gen) & (R.sv_ghi != R.ss_bo_gen)
R.to_csv(OUT / "gq_ket_qua_biosample.csv", index=False)
print("\n" + R[["bo_gen", "biosample", "sv_biosample", "nguon_truong", "sv_ghi", "ss_bo_gen", "trung_ban_ghi", "trung_bo_gen", "du_an"]].to_string(index=False))
kq = {}
doc_duoc = int(R.sv_biosample.notna().sum())
print(f"\nGQ1: BioSample doc duoc serovar {doc_duoc}/9")
kq["GQ1"] = "DAT" if doc_duoc >= 7 else "TRUOT"
if doc_duoc >= 5:
    tl = R[R.sv_biosample.notna()].trung_ban_ghi.mean()
    print(f"GQ2: trung serovar cua ban ghi BV-BRC {int(R.trung_ban_ghi.sum())}/{doc_duoc} = {tl:.3f}")
    kq["GQ2"] = "DAT" if tl >= 0.8 else "TRUOT"
else:
    print(f"GQ2: khong du ({doc_duoc} doc duoc)"); kq["GQ2"] = "KHONG PHAI PHEP THU"
n3 = int(R.trung_bo_gen.sum())
print(f"GQ3: trung bo gen thay vi ban ghi: {n3}")
kq["GQ3"] = "DAT" if n3 >= 1 else "TRUOT"
tep = sorted(OUT.glob("gq_doc_tho_*.csv"))
print(f"\nGQ4: tep doc tho: {[f.name for f in tep]}")
if len(tep) < 2:
    print("   khong du hai luot chay"); kq["GQ4"] = "KHONG PHAI PHEP THU"
else:
    ok_all, du = True, True
    Gn = pd.concat([pd.read_csv(f, dtype=str) for f in sorted((ROOT / "results/du_an_moi_20270112/gp_gene_tung").glob("*.csv"))]
                   + [pd.read_csv(f, dtype=str) for f in sorted((ROOT / "results/csdl_sai_goi_20270108/gl_gene_tung").glob("*.csv"))])
    Gn = Gn[~Gn.ho.isin(["_DA_TIM", "_KHONG_CO_LAP_RAP"])].drop_duplicates(["bo_gen", "ho"])
    for f in tep:
        d = pd.read_csv(f)
        g = str(d.bo_gen.iloc[0]); ch = float(d.chuan_mdsAB.iloc[0])
        mds = d[d.ho.isin(["mdsA", "mdsB"])].doc_ung_ho.sum()
        goi_lap_rap = sorted(set(Gn[Gn.bo_gen == g].ho))
        print(f"\n   {g} luot {d.luot.iloc[0]}: doc dung {int(d.so_doc_dung.iloc[0])}, neo mdsAB {int(mds)} doc, chuan {ch:.4f}")
        if mds < 50:
            print("      neo duoi 50 doc, khong phai phep thu"); du = False; continue
        for ho in goi_lap_rap:
            r = d[d.ho == ho]
            if not len(r):
                print(f"      {ho}: KHONG co trong csdl doc tho"); continue
            dh = int(r.doc_ung_ho.iloc[0]); phu = float(r.do_phu_tuong_doi.iloc[0])
            trang = "co, do sau binh thuong" if (dh >= 15 and phu >= 0.5) else ("co, do sau thap" if dh >= 15 else "KHONG thay")
            print(f"      {ho}: {dh} doc, do phu tuong doi {phu:.2f} -> {trang}")
            if not (dh >= 15 and phu >= 0.5):
                ok_all = False
    kq["GQ4"] = "KHONG PHAI PHEP THU" if not du else ("DAT" if ok_all else "TRUOT")
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "gq_ket_qua.csv", header=["ket_qua"])
