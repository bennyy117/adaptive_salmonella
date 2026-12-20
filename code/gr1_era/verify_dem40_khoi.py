# Khoi tinh lai doc lap cho dem 40 (dot FU, FV). Duong khac: khoang cach bang so thuc 64 bit theo tung serovar, viet lai tu dau; FV tinh lai tu tep bieu do.
print("=" * 25, "dem thu bon muoi: ban ghi lech serovar (FU) va nhom A (FV)")
E28 = ROOT / "results/lech_ban_ghi_20261228"
_G40 = pd.read_csv(E28 / "fu_bo_gen.csv", dtype={"bo_gen": str})
_lech40 = {}
for _s40, _g40 in _G40.groupby("serovar"):
    _M40 = np.stack([np.unpackbits(np.load(ROOT / "results/dong_20261227/ho_so" / f"{k}.npz")["co"])[:200_000] for k in _g40.bo_gen]).astype(np.float64)
    _n40 = _M40.sum(axis=1)
    _D40 = (_n40[:, None] + _n40[None, :] - 2 * (_M40 @ _M40.T)) / 200_000
    np.fill_diagonal(_D40, np.inf)
    for k, dmin, nk in zip(_g40.bo_gen, _D40.min(axis=1), _n40):
        _lech40[k] = bool(dmin > 0.05 or nk < 100_000)
_G40["lech2"] = _G40.bo_gen.map(_lech40)
check("FU3: so ban ghi lech serovar", int(_G40.lech2.sum()), 26)
check("FU1: lech o bo gen co o sai", int((_G40.lech2 & _G40.o_sai).sum()), 5)
check("FU1: so bo gen co o sai", int(_G40.o_sai.sum()), 83)
check("FU2: lech o bo gen co o sai ngoai nhom Z", int((_G40.lech2 & _G40.o_sai & ~_G40.Z).sum()), 3)


def _bd40(f):
    h = np.array([int(x) for x in f.read_text(encoding="utf-8").strip().split(",")])
    return float((np.arange(71) * h).sum() / (70 * h.sum())), float(h[:7].sum() / h.sum())


_DC40 = pd.read_csv(E28 / "fv_doi_chung.csv", dtype={"bo_gen": str})
_A40 = pd.read_csv(E28 / "ena_run_fv.tsv", sep="\t", dtype=str)
_FA40 = [_bd40(E28 / "ket_qua_fv" / f"{k}_hist.csv") for k in _A40.bo_gen]
check("FV1: bo gen nhom A trong khoang doi chung", sum(1 for kh, _ in _FA40 if _DC40.khop.min() <= kh <= _DC40.khop.max()), 8)
check("FV2: doc la lon nhat cua nhom A", round(max(la for _, la in _FA40), 4), 0.0749)
