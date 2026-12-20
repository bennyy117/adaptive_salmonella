
# Khoi tinh lai doc lap cho dem 47 (dot GH). Duong khac: doc MIC va gene bang ma viet lai, dem lai so lan khop o PRJNA817369.
print("=" * 25, "dem thu bon muoi bay: ba ung vien cua phep quet (GH)")
E35 = ROOT / "results/kiem_ung_vien_20270104"
_A47 = pd.read_csv(E35 / "gh_bvbrc_amr.csv", dtype=str)
_G47 = pd.read_csv(E35 / "gh_gene.csv", dtype=str)
_bp47 = {"ampicillin": ("AMP", 16), "amoxicillin/clavulanic acid": ("AUG", 16), "ceftriaxone": ("AXO", 2), "chloramphenicol": ("CHL", 16),
         "sulfisoxazole": ("FIS", 512), "cefoxitin": ("FOX", 16), "tetracycline": ("TET", 8)}
_kh47 = {}
for _r in _A47.itertuples():
    _ab = str(_r.antibiotic).lower()
    if _ab not in _bp47:
        continue
    _d, _ng = _bp47[_ab]
    _ph = str(_r.resistant_phenotype).lower()
    if _ph in ("resistant", "intermediate", "susceptible"):
        _v = int(_ph != "susceptible")
    else:
        try:
            _x = float(_r.measurement_value) * (2 if str(_r.measurement_sign) == ">" else 1)
        except ValueError:
            continue
        _v = int(str(_r.measurement_sign) not in ("<=", "<") and _x >= _ng)
    _kh47.setdefault((_r.genome_id, _d), set()).add(_v)
_kh47 = {k: v.pop() for k, v in _kh47.items() if len(v) == 1}
_lop47 = set(_G47[_G47.bo_gen == "590.17313"].lop.dropna())
check("GH1: bo gen 590.17313 co lop SULFONAMIDE va TETRACYCLINE", {"SULFONAMIDE", "TETRACYCLINE"} <= _lop47, True)
check("GH1: ban ghi 590.17313 nhay ca bay thuoc", sum(_kh47.get(("590.17313", t), 9) for t in ("AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET")), 0)
check("GH2: ban ghi 590.12692 khang FIS va TET", [_kh47.get(("590.12692", "FIS")), _kh47.get(("590.12692", "TET"))], [1, 1])


def _lu47(g):
    h = _G47[(_G47.bo_gen == g) & ~_G47.ho.isin(["_DA_TIM", "mdsA", "mdsB"])]
    bl = h[h.lop == "BETA-LACTAM"].ho.tolist()
    ampc = [x for x in bl if x.startswith(("blaCMY", "blaFOX", "blaDHA", "blaACC", "blaMOX", "blaACT", "blaMIR"))]
    ctx = [x for x in bl if x.startswith("blaCTX-M")]
    return {"AMP": int(bool(bl)), "AUG": int(bool(ampc)), "FOX": int(bool(ampc)), "AXO": int(bool(ampc or ctx)),
            "CHL": int((h.lop == "PHENICOL").any()), "FIS": int((h.lop == "SULFONAMIDE").any()), "TET": int((h.lop == "TETRACYCLINE").any())}


_P47 = pd.read_csv(E35 / "gh_cap_prjna817369.csv", dtype=str)
_kb47 = _kc47 = 0
for _c in _P47.itertuples():
    _la, _lb = _lu47(_c.a), _lu47(_c.b)
    for _t in ("AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"):
        _pa, _pb = _kh47.get((_c.a, _t)), _kh47.get((_c.b, _t))
        if _pa is None or _pb is None or _pa == _pb:
            continue
        _kb47 += int(_la[_t] == _pb) + int(_lb[_t] == _pa)
        _kc47 += int(_la[_t] == _pa) + int(_lb[_t] == _pb)
check("GH3: so cap PRJNA817369", len(_P47), 10)
check("GH3: lan so khop ban kia, khop chinh no", [_kb47, _kc47], [19, 9])
