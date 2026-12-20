# Khoi tinh lai doc lap cho dem 34 (doc tho), se duoc chen vao verify.py sau khi cham xong.
# Duong khac: gop moi tep ket qua thanh mot bang dai roi groupby, thay cho vong lap tung bo gen cua part_fg_fh_fj.py.
print("=" * 25, "dem thu ba muoi bon: doc tho (FG, FH, FJ, FL) va lap lai do dai (FK)")
E22 = ROOT / "results/doc_tho_20261222"
_LOPT = {"AMP": "BETA-LACTAM", "AUG": "BETA-LACTAM", "AXO": "BETA-LACTAM", "FOX": "BETA-LACTAM",
         "CHL": "PHENICOL", "FIS": "SULFONAMIDE", "TET": "TETRACYCLINE"}


def _bang_dai(thu_muc):
    fr = []
    for p34 in sorted(thu_muc.glob("*.csv")):
        q34 = pd.read_csv(p34)
        q34["bo_gen"] = p34.stem
        fr.append(q34)
    return pd.concat(fr, ignore_index=True)


for _ten34, _tm34, _ds34, _ocsv in (("noi bo", E22 / "ket_qua", E22 / "danh_sach_bo_gen.csv", E22 / "fg_moi_o.csv"),
                                    ("ngoai", E22 / "ket_qua_ngoai", E22 / "danh_sach_ngoai.csv", E22 / "fl_moi_o.csv")):
    B34 = _bang_dai(_tm34)
    md34 = B34[B34.ho.isin(["mdsA", "mdsB"])].groupby("bo_gen").doc_ung_ho.sum()
    tot34 = set(md34[md34 >= 50].index)
    D34 = pd.read_csv(_ds34, dtype=str).fillna("")
    D34 = D34[D34.bo_gen.isin(tot34)].copy()
    D34["lop"] = D34.thuoc.map(_LOPT)
    G34 = B34.merge(D34[["bo_gen", "thuoc", "nhom", "lop"]], on=["bo_gen", "lop"], how="inner")
    G34["co"] = (G34.do_phu_tuong_doi >= 0.2) & (G34.doc_ung_ho >= 10)
    G34["vet"] = (G34.do_phu_tuong_doi >= 0.01) & (G34.do_phu_tuong_doi < 0.2) & (G34.doc_ung_ho >= 3)
    S34 = G34.groupby(["bo_gen", "thuoc", "nhom"]).agg(co=("co", "any"), vet=("vet", "any")).reset_index()
    S34["tt"] = np.where(S34.co, "co mat", np.where(S34.vet, "vet", "vang"))
    O34 = pd.read_csv(_ocsv, dtype=str)
    ghep = O34.merge(S34, on=["bo_gen", "thuoc", "nhom"], how="left")
    check(f"doc tho {_ten34}: so o duoc cham", len(O34), len(S34))
    check(f"doc tho {_ten34}: trang thai moi o khop giua hai duong", int((ghep.trang_thai == ghep.tt).sum()), len(O34))
    for _nh in ("bo_sot", "dung_khang", "sinh_doi_khong_khang"):
        check(f"doc tho {_ten34}: so o co mat trong nhom {_nh}",
              int(((S34.nhom == _nh) & (S34.tt == "co mat")).sum()),
              int(((O34.nhom == _nh) & (O34.trang_thai == "co mat")).sum()))
FK34 = pd.read_csv(E22 / "fk_hieu_voi_sinh_doi.csv", dtype={"bo_gen": str})
check("FK, so bo gen ngoai co hieu voi sinh doi", len(FK34), 26)
check("FK1, trung vi hieu do dai", round(float(FK34.hieu_do_dai.median()), 0), -350.0)
from scipy.stats import wilcoxon as _wx34   # noqa: E402
check("FK2, Wilcoxon mot phia", round(float(_wx34(FK34.hieu_do_dai, alternative="less").pvalue), 4), 0.2577)
check("FK kham pha, trung vi nhom khong allele",
      round(float(FK34[FK34.khong_allele.astype(str) == "True"].hieu_do_dai.median()), 0), -56096.0)
