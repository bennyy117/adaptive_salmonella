# Khoi tinh lai doc lap cho dem 36 (dot FO, FP). Duong khac: gop moi tep ket qua thanh bang dai, doi ten ho bang bang tra, groupby.
print("=" * 25, "dem thu ba muoi sau: doc tho cua o bao nham (FO) va o bo sot ngoai co allele (FP)")
E24 = ROOT / "results/doc_tho_20261224"
_DOI36 = {"blaPSE": "blaCARB", "blaHER": "blaHERA"}


def _ho36(f):
    if f in _DOI36:
        return _DOI36[f]
    for p_ in ("tet", "sul", "cat", "cmlA", "floR"):
        if f.startswith(p_):
            return p_
    return f.rsplit("-", 1)[0] if f.rsplit("-", 1)[-1].isdigit() else f


def _dai36(thu_muc):
    fr = []
    for p36 in sorted(thu_muc.glob("*.csv")):
        q36 = pd.read_csv(p36); q36["bo_gen"] = p36.stem; fr.append(q36)
    return pd.concat(fr, ignore_index=True)


_B36 = _dai36(E24 / "ket_qua_fo")
_mds36 = _B36[_B36.ho.isin(["mdsA", "mdsB"])].groupby("bo_gen").doc_ung_ho.sum()
_tot36 = set(_mds36[_mds36 >= 50].index)
_T36 = pd.read_csv(E24 / "danh_sach_fo.csv", dtype=str).fillna("")
_T36 = _T36[_T36.bo_gen.isin(_tot36)].copy()
_L36 = _T36.assign(ho_luat=_T36.ho_trong_luat.str.split("/")).explode("ho_luat")
_B36["ho_luat"] = _B36.ho.map(_ho36)
_M36 = _L36.merge(_B36[["bo_gen", "ho_luat", "do_phu_tuong_doi", "doc_ung_ho"]], on=["bo_gen", "ho_luat"], how="left").fillna({"do_phu_tuong_doi": 0, "doc_ung_ho": 0})
_M36 = _M36.sort_values("do_phu_tuong_doi").groupby(["bo_gen", "cohort", "thuoc"], as_index=False).last()
_M36["muc"] = np.select([_M36.do_phu_tuong_doi >= 0.5, (_M36.do_phu_tuong_doi >= 0.2) & (_M36.doc_ung_ho >= 10),
                         (_M36.do_phu_tuong_doi >= 0.01) & (_M36.doc_ung_ho >= 3)], ["du", "mot phan", "vet"], "vang")
check("FO: so o phan tich duoc", len(_M36), 77)
check("FO: o muc du", int((_M36.muc == "du").sum()), 66)
check("FO: o muc mot phan", int((_M36.muc == "mot phan").sum()), 6)
check("FO: o muc vet", int((_M36.muc == "vet").sum()), 5)
check("FO5: o noi bo muc du", int(((_M36.cohort == "noi") & (_M36.muc == "du")).sum()), 4)
check("FO3: trung vi do phu o bao nham", round(float(_M36.do_phu_tuong_doi.median()), 3), 0.952)
_H36 = _T36[(_T36.cohort == "ngoai") & (_T36.thuoc == "AXO") & _T36.ho_trong_luat.str.contains("blaHERA")]
_hd36 = _B36[_B36.ho == "blaHER"].set_index("bo_gen").do_phu_tuong_doi.reindex(_H36.bo_gen).fillna(0)
check("FO4: so o AXO co blaHERA", len(_H36), 23)
check("FO4: blaHER thap nhat", round(float(_hd36.min()), 3), 0.533)
_P36 = _dai36(E24 / "ket_qua_fp")
_LT36 = {"AMP": "BETA-LACTAM", "AUG": "BETA-LACTAM", "AXO": "BETA-LACTAM", "FOX": "BETA-LACTAM", "CHL": "PHENICOL", "FIS": "SULFONAMIDE", "TET": "TETRACYCLINE"}
_TP36 = pd.read_csv(E24 / "danh_sach_fp.csv", dtype=str).fillna("")
_TP36 = _TP36[_TP36.bo_gen.isin(set(_P36.bo_gen))].assign(lop=lambda d: d.thuoc.map(_LT36))
_G36 = _TP36.merge(_P36, on=["bo_gen", "lop"], how="left")
_G36["co"] = (_G36.do_phu_tuong_doi >= 0.2) & (_G36.doc_ung_ho >= 10)
_G36["vet"] = (_G36.do_phu_tuong_doi >= 0.01) & (_G36.do_phu_tuong_doi < 0.2) & (_G36.doc_ung_ho >= 3)
_S36 = _G36.groupby(["bo_gen", "thuoc"]).agg(co=("co", "any"), vet=("vet", "any")).reset_index()
check("FP: so o phan tich duoc", len(_S36), 27)
check("FP: o co mat", int(_S36.co.sum()), 7)
check("FP: o chi co vet", int((~_S36.co & _S36.vet).sum()), 1)
check("FP: o vang", int((~_S36.co & ~_S36.vet).sum()), 19)
_GP36 = pd.read_csv(E24 / "giai_phau_moi_o_sai.csv", dtype=str)
check("giai phau: o sai noi bo", int((_GP36.cohort == "noi").sum()), 49)
check("giai phau: o sai ngoai", int((_GP36.cohort == "ngoai").sum()), 125)
