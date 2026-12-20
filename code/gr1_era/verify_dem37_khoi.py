# Khoi tinh lai doc lap cho dem 37 (dot FQ, FR). Duong khac: bang dai cho FQ (explode ho luat roi merge), va ti le doc la tinh lai tu tep bieu do.
print("=" * 25, "dem thu ba muoi bay: ti le nen gene duoi mot ban sao (FQ) va doc la (FR)")
E25 = ROOT / "results/doc_tho_20261225"
_DOI37 = {"blaPSE": "blaCARB", "blaHER": "blaHERA"}


def _ho37(f):
    if f in _DOI37:
        return _DOI37[f]
    for p_ in ("tet", "sul", "cat", "cmlA", "floR"):
        if f.startswith(p_):
            return p_
    return f.rsplit("-", 1)[0] if f.rsplit("-", 1)[-1].isdigit() else f


_fr37 = []
for p37 in sorted((E25 / "ket_qua_fq").glob("*.csv")):
    if p37.stem.endswith("_hist"):
        continue
    q37 = pd.read_csv(p37); q37["bo_gen"] = p37.stem; _fr37.append(q37)
_B37 = pd.concat(_fr37, ignore_index=True)
_B37["ho_luat"] = _B37.ho.map(_ho37)
_T37 = pd.read_csv(E25 / "danh_sach_fq_fr.csv", dtype=str).fillna("")
_Q37 = _T37[_T37.nhom == "fq"].assign(ho_luat=lambda d: d.ho_trong_luat.str.split("/")).explode("ho_luat")
_M37 = _Q37.merge(_B37[["bo_gen", "ho_luat", "do_phu_tuong_doi", "doc_ung_ho"]], on=["bo_gen", "ho_luat"], how="left").fillna({"do_phu_tuong_doi": 0, "doc_ung_ho": 0})
_M37 = _M37.sort_values("do_phu_tuong_doi").groupby(["bo_gen", "cohort", "thuoc"], as_index=False).last()
_duoi37 = _M37.do_phu_tuong_doi < 0.5
check("FQ: so o goi dung", len(_M37), 190)
check("FQ1: o duoi muc du", int(_duoi37.sum()), 10)
check("FQ2: o noi bo duoi muc du", int((_duoi37 & (_M37.cohort == "noi")).sum()), 9)
check("FQ3: o duoi 0,2", int((_M37.do_phu_tuong_doi < 0.2).sum()), 0)
from scipy.stats import fisher_exact as _fe37  # noqa: E402
check("FQ2: p Fisher mot phia (lam tron 2 chu so co nghia)", float(f"{_fe37([[7, 4], [9, 142]], alternative='greater')[1]:.2e}"), 6.01e-06, tol=1e-08)
_h37 = {p.stem[:-5]: np.loadtxt(p, delimiter=",") for p in (E25 / "ket_qua_fq").glob("*_hist.csv")}
_la37 = pd.Series({k: v[:7].sum() / v.sum() for k, v in _h37.items()})
_nh37 = dict(zip(_T37.bo_gen, _T37.nhom)); _co37 = dict(zip(_T37.bo_gen, _T37.cohort))
_dn37 = _la37[[k for k in _la37.index if _nh37.get(k) == "fq" and _co37.get(k) == "noi"]]
_dg37 = _la37[[k for k in _la37.index if _nh37.get(k) == "fq" and _co37.get(k) == "ngoai"]]
check("FR3: trung vi doc la doi chung noi bo", round(float(_dn37.median()), 4), 0.0761)
check("FR1: lon nhat doi chung noi bo", round(float(_dn37.max()), 4), 0.4268)
check("FR1: doc la dich 2016AM-3081", round(float(_la37["GCA_011219865.1_PDT000669545.1"]), 4), 0.0267)
check("FR2: doc la Kentucky blaVIM", round(float(_la37["192955.369"]), 4), 0.15)
check("FR2: lon nhat doi chung ngoai", round(float(_dg37.max()), 4), 0.3241)
