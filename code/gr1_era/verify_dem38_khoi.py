# Khoi tinh lai doc lap cho dem 38 (dot FS). Duong khac: bang dai (explode ho luat, merge, groupby) thay cho vong lap cua part_fs.py.
print("=" * 25, "dem thu ba muoi tam: plasmid duoi muc mot ban sao o chung hoi cuu (FS)")
E26 = ROOT / "results/doc_tho_20261226"
import common as _C38  # noqa: E402
_s38, _, _ = _C38.load()
_lag38 = dict(zip(_s38.index.astype(str), _s38.lag))
_DOI38 = {"blaPSE": "blaCARB", "blaHER": "blaHERA"}


def _ho38(f):
    if f in _DOI38:
        return _DOI38[f]
    for p_ in ("tet", "sul", "cat", "cmlA", "floR"):
        if f.startswith(p_):
            return p_
    return f.rsplit("-", 1)[0] if f.rsplit("-", 1)[-1].isdigit() else f


_fr38 = []
for p38 in sorted((E26 / "ket_qua_fs").glob("*.csv")):
    if not p38.stem.endswith("_hist"):
        q38 = pd.read_csv(p38); q38["bo_gen"] = p38.stem; _fr38.append(q38)
_B38 = pd.concat(_fr38, ignore_index=True); _B38["ho_luat"] = _B38.ho.map(_ho38)
_T38 = pd.read_csv(E26 / "danh_sach_fs.csv", dtype=str).fillna("")
_L38 = _T38.assign(ho_luat=_T38.ho_trong_luat.str.split("/")).explode("ho_luat")
_M38 = _L38.merge(_B38[["bo_gen", "ho_luat", "do_phu_tuong_doi"]], on=["bo_gen", "ho_luat"], how="left").fillna({"do_phu_tuong_doi": 0})
_M38 = _M38.groupby(["bo_gen", "thuoc"], as_index=False).do_phu_tuong_doi.max()
_FQ38 = pd.read_csv(ROOT / "results/doc_tho_20261225/fq_moi_o.csv", dtype={"bo_gen": str})
_A38 = pd.concat([_M38.rename(columns={"do_phu_tuong_doi": "dp"}), _FQ38[_FQ38.cohort == "noi"][["bo_gen", "thuoc", "do_phu"]].rename(columns={"do_phu": "dp"})])
_G38 = _A38.groupby("bo_gen").dp.min().to_frame("dp_min")
_G38["hc"] = [_lag38[k] >= 2 for k in _G38.index]
check("FS: so bo gen gop", len(_G38), 120)
check("FS1: bo gen hoi cuu co plasmid duoi mot ban sao", int(((_G38.dp_min < 0.5) & _G38.hc).sum()), 0)
check("FS1: so bo gen hoi cuu", int(_G38.hc.sum()), 59)
check("FS1: bo gen ngay co plasmid duoi mot ban sao", int(((_G38.dp_min < 0.5) & ~_G38.hc).sum()), 8)
check("FS2: trung vi do phu o hoi cuu", round(float(_A38[_A38.bo_gen.map(lambda k: _lag38[k] >= 2)].dp.median()), 3), 1.264)
