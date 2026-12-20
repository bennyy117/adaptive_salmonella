
# Khoi tinh lai doc lap cho dem 42 (dot GC; GA va GB them sau khi cham). Duong khac: doc MIC bang bang diem gay viet lai, khong dung ham cua part_gc.
print("=" * 25, "dem thu bon muoi hai: khang sinh do theo phep xoay (GC)")
E30 = ROOT / "results/xoay_20261230"
_A42 = pd.read_csv(E30 / "gc_bvbrc_amr.csv", dtype=str)
_A42 = _A42[_A42.evidence == "Laboratory Method"]
_BP42 = {"ampicillin": 16, "amoxicillin/clavulanic acid": 16, "ceftriaxone": 2, "chloramphenicol": 16, "sulfisoxazole": 512, "cefoxitin": 16, "tetracycline": 8}
_R42 = {}
for _r in _A42.itertuples():
    _ab = str(_r.antibiotic).lower()
    if _ab not in _BP42:
        continue
    _v = float(_r.measurement_value) * (2 if str(_r.measurement_sign) == ">" else 1)
    _R42[(_r.genome_id, _ab)] = int(str(_r.measurement_sign) != "<=" and _v >= _BP42[_ab])
check("GC1: 590.12894 khang ampicillin, tetracycline, ceftriaxone, cefoxitin, sulfisoxazole, amox clav",
      [_R42[("590.12894", a)] for a in ("ampicillin", "tetracycline", "ceftriaxone", "cefoxitin", "sulfisoxazole", "amoxicillin/clavulanic acid")], [1, 1, 1, 1, 1, 1])
check("GC1: 590.12894 nhay chloramphenicol", _R42[("590.12894", "chloramphenicol")], 0)
check("GC: ba ban ghi ngoai cohort con lai nhay ca bay thuoc", sum(v for (g, a), v in _R42.items() if g != "590.12894"), 0)
# GC2 tinh lai: anh xa gene sang thuoc viet tay (blaCMY-2: AMP AUG AXO FOX; blaTEM-1: AMP; sul2: FIS; tet(A): TET), nhan cohort tu K.load_external
_Xe42, _Ye42, _ = K.load_external()
_Ye42.index = [str(k) for k in _Ye42.index]
_ma42 = {"AMP": "ampicillin", "AUG": "amoxicillin/clavulanic acid", "AXO": "ceftriaxone", "CHL": "chloramphenicol", "FIS": "sulfisoxazole", "FOX": "cefoxitin", "TET": "tetracycline"}
_gen42 = {"590.12893": {"AMP", "AUG", "AXO", "FOX", "FIS", "TET"}, "590.12899": {"AMP", "TET"}, "590.12900": set()}
_cap42 = [("590.12893", "590.12894"), ("590.12899", "590.12900"), ("590.12900", "590.12901")]
_k1_42 = _k_42 = 0
for _g, _n in _cap42:
    for _d, _ab in _ma42.items():
        _a = _Ye42.at[_g, _d] if _g in _Ye42.index else np.nan
        _b = _R42.get((_n, _ab)) if _n not in _Ye42.index else _Ye42.at[_n, _d]
        if pd.isna(_a) or _b is None or pd.isna(_b) or int(_a) == int(_b):
            continue
        _du = int(_d in _gen42[_g])
        _k1_42 += int(_du == int(_b)); _k_42 += int(_du == int(_a))
check("GC2: o khac nhau khop ban ghi k cong 1", _k1_42, 9)
check("GC2: o khac nhau khop ban ghi k", _k_42, 0)
# GA va GB tinh lai: doc truc tiep tep lang gieng, chuan hoa rut gon viet lai; GB tu bieu do doc
print("=" * 25, "dem thu bon muoi hai: lang gieng cua ban ghi lech (GA) va doc tho cua bo xoay (GB)")
_L42 = pd.read_csv(E30 / "ga_lang_gieng.tsv", sep="\t", dtype=str)
_bang42 = ["Anatum", "Enteritidis", "Heidelberg", "Infantis", "Kentucky", "Montevideo", "Newport", "Saintpaul"]


def _cn42(a, b):
    for x in (a, b):
        x = "" if pd.isna(x) else str(x)
        lx = x.lower()
        if not lx.strip():
            continue
        if "iiia" in lx or "arizonae" in lx:
            return "IIIa"
        if "typhimurium" in lx or "4,[5],12:i" in lx or "4,5,12:i" in lx or "4,12:i" in lx:
            return "Typhimurium"
        for bb in _bang42:
            if bb.lower() in lx:
                return bb
        return "khac"
    return ""


_L42["sv"] = [_cn42(a, b) for a, b in zip(_L42.serovar, _L42.serotype)]
_L42["so"] = _L42.run_accession.str.extract(r"(\d+)$")[0].astype(float)
_K42 = pd.read_csv(E30 / "ga_ket_qua.csv", dtype=str)
_dem42 = {"lech": [0, 0], "doi_chung": [0, 0]}
for _r in _K42[_K42.ly_do.isna()].itertuples():
    _d = _L42[(_L42.bo_gen == _r.bo_gen) & (_L42.vai_tro == _r.vai_tro) & (_L42.study_accession == _r.study)].drop_duplicates("run_accession").sort_values("so")
    _runs = _d.run_accession.tolist(); _i = _runs.index(_r.luot)
    _lg = [_d.sv.iloc[j] for j in (_i - 1, _i + 1) if 0 <= j < len(_runs) and _d.sv.iloc[j] != ""]
    _dem42[_r.vai_tro][0] += 1; _dem42[_r.vai_tro][1] += int(_r.T in _lg)
check("GA1: ban ghi lech du dieu kien, khop lang gieng", _dem42["lech"], [22, 6])
check("GA4: doi chung du dieu kien, khop lang gieng", _dem42["doi_chung"], [88, 22])
for _acc, _gt in (("SRR3664707", 0.1986), ("SRR3664702", 0.1977), ("SRR3664706", 0.7444), ("SRR3664703", 0.7428)):
    _h = np.array([int(x) for x in (E30 / "ket_qua_gb" / f"{_acc}_hist.csv").read_text(encoding="utf-8").strip().split(",")])
    check(f"GB: do khop LT2 trung binh cua doc {_acc}", round(float((np.arange(71) * _h).sum() / (70 * _h.sum())), 4), _gt)
