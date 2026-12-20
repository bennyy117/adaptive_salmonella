# Khoi tinh lai doc lap cho dem 35 (dot FM, FN va bang 21 bo gen). Duong khac: tinh truc tiep tu bang tho bang groupby va merge.
print("=" * 25, "dem thu ba muoi lam: lo hoi cuu (FM), dong MLST (FN), bang 21 bo gen")
from scipy.stats import fisher_exact as _fe35  # noqa: E402
sys.path.insert(0, str(ROOT / "code/gr1_era")); import ngoai30 as _N35  # noqa: E402
E23 = ROOT / "results/gr1_era_20261223"
_ALS35, _SV35, _nam35, _Xe35, _Ye35, _cn35, _cg35, _Xi35, _Yi35 = _N35.nap()
_k35 = pd.Index([str(k) for k in _Ye35.index])
_Ys35 = _Ye35.copy(); _Ys35.index = _k35
_Xs35 = _Xe35.copy(); _Xs35.index = [str(k) for k in _Xe35.index]
_th35 = [d for d in K.PRIMARY if d in _Ys35.columns]
_R35 = (_Ys35[_th35] > 0)
_S35 = (_Ys35[_th35] == 0)
_luat35 = pd.DataFrame({d: _Xs35.reindex(_k35)[[f for f in _cn35[d] if f in _Xs35.columns]].gt(0).any(axis=1) for d in _th35})
_trong35 = pd.Series([_ALS35.get(k, "") == "" for k in _k35], index=_k35)
_Z35 = _trong35 & _R35.any(axis=1)
_F35 = (_S35 & _luat35).any(axis=1)
check("FM: so bo gen Z ngoai", int(_Z35.sum()), 13)
check("FM: so bo gen F ngoai", int(_F35.sum()), 51)
_bv35 = pd.read_csv(E23 / "fm_bvbrc_meta.csv", dtype=str)[["genome_id", "biosample_accession", "completion_date"]].drop_duplicates("genome_id")
_en35 = pd.read_csv(E23 / "fm_ena_run.tsv", sep="\t", dtype=str)
_en35["d"] = pd.to_datetime(_en35.first_public, errors="coerce")
_s35 = _en35.groupby("sample_accession", as_index=False).d.min()
_m35 = pd.DataFrame({"genome_id": _k35}).merge(_bv35, on="genome_id", how="left").merge(
    _s35, left_on="biosample_accession", right_on="sample_accession", how="left")
_m35["ngt"] = _m35.d.dt.year
_m35["ngt"] = _m35.ngt.fillna(pd.to_datetime(_m35.completion_date, errors="coerce", utc=True).dt.year)
_m35["nthu"] = _m35.genome_id.map(_nam35)
_m35["tre"] = _m35.ngt - _m35.nthu
_m35 = _m35[_m35.tre >= 0].copy()
_m35["hc"] = _m35.tre >= 2
_m35["Z"] = _m35.genome_id.map(_Z35); _m35["F"] = _m35.genome_id.map(_F35)
_ct35 = pd.crosstab(_m35.hc, _m35.Z)
check("FM2: Z o hoi cuu", int(_ct35.loc[True, True]), 11)
check("FM2: so bo gen hoi cuu", int(_ct35.loc[True].sum()), 1530)
check("FM2: Z o ngay", int(_ct35.loc[False, True]), 1)
check("FM2: so bo gen ngay", int(_ct35.loc[False].sum()), 782)
check("FM2: p Fisher mot phia", round(float(_fe35([[11, 1519], [1, 781]], alternative="greater")[1]), 4), 0.0499)
_cf35 = pd.crosstab(_m35.hc, _m35.F)
check("FM hau nghiem: F o hoi cuu", int(_cf35.loc[True, True]), 47)
check("FM hau nghiem: F o ngay", int(_cf35.loc[False, True]), 3)
_zb35 = _bv35[_bv35.genome_id.isin(_Z35[_Z35].index)].biosample_accession.dropna()
_zn35 = sorted(int(x[4:]) for x in _zb35 if x.startswith("SAMN"))
_T35 = sum(1 for i, a in enumerate(_zn35) if any(abs(a - b) <= 2 for j, b in enumerate(_zn35) if j != i))
check("FM4: T, so bo gen Z co Z khac lech BioSample khong qua 2", _T35, 0)
_me35 = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).rename(columns={"Unnamed: 0": "key"})
_st35 = dict(zip(_me35.key, _me35.mlst))
_df35 = pd.DataFrame({"k": _k35, "sv": [_SV35.get(k, "") for k in _k35], "st": [_st35.get(k) for k in _k35]}).dropna(subset=["st"])
_Qm35 = (_R35 & _luat35).any(axis=1)
_Pm35 = _trong35 & (_Ys35[_th35].notna().any(axis=1)) & ~_R35.any(axis=1)
_df35["Q"] = _df35.k.map(_Qm35); _df35["P"] = _df35.k.map(_Pm35)
_nw35 = _df35[_df35.sv == "Newport"]
_f35 = (_nw35.st == "MLST.senterica_achtman_2.118").mean()
_q35 = (int(((_nw35.st == "MLST.senterica_achtman_2.118") & _nw35.Q).sum()) + _f35) / (int(_nw35.Q.sum()) + 1)
_p35 = (int(((_nw35.st == "MLST.senterica_achtman_2.118") & _nw35.P).sum()) + _f35) / (int(_nw35.P.sum()) + 1)
check("FN hau nghiem: log q tren p cua Newport ST118", round(float(np.log(_q35 / _p35)), 3), -2.22)
_H35 = pd.read_csv(ROOT / "results/gr1_catalog_20261208/hoi_lab_bo_gen.csv", dtype=str).fillna("")
_A35 = _H35[_H35.nhom.str.startswith("A")]
_O35 = pd.read_csv(ROOT / "results/doc_tho_20261222/fg_moi_o.csv", dtype=str)
_OA35 = _O35[(_O35.nhom == "bo_sot") & _O35.bo_gen.isin(_A35.genome)]
check("bang 21: nhom A hoi cuu", int((pd.to_numeric(_A35.do_tre) >= 2).sum()), 15)
check("bang 21: nhom A trong chuoi so mau", int(_A35.chuoi.str.startswith("C").sum()), 9)
check("bang 21: nhom A co mau dung canh trung", int((_A35.mau_cho_trong_2_so != "").sum()), 4)
check("bang 21: o nhom A co gene trong doc tho", int((_OA35.trang_thai == "co mat").sum()), 0)
check("bang 21: so o nhom A", len(_OA35), 33)
