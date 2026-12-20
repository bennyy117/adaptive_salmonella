
# Khoi tinh lai doc lap cho dem 44 (dot GE). Duong khac: doc MIC va gene bang luat viet lai, khong dung ham cua part_ge.
print("=" * 25, "dem thu bon muoi bon: gene co di theo sau cap trao khong (GE)")
E32 = ROOT / "results/trao_20270101"
_T44 = pd.read_csv(E32 / "ge_cap.csv", dtype=str)
_A44 = pd.read_csv(E32 / "ge_bvbrc_amr.csv", dtype=str)
_G44 = pd.read_csv(E32 / "ge_gene.csv", dtype=str)
_bp44 = {"ampicillin": ("AMP", 16), "amoxicillin/clavulanic acid": ("AUG", 16), "ceftriaxone": ("AXO", 2), "chloramphenicol": ("CHL", 16),
         "sulfisoxazole": ("FIS", 512), "cefoxitin": ("FOX", 16), "tetracycline": ("TET", 8)}
_kh44 = {}
for _r in _A44.itertuples():
    _ab = str(_r.antibiotic).lower()
    if _ab not in _bp44:
        continue
    _d, _ng = _bp44[_ab]
    _ph = str(_r.resistant_phenotype).lower()
    if _ph in ("resistant", "intermediate", "susceptible"):
        _v = int(_ph != "susceptible")
    else:
        _x = float(_r.measurement_value) * (2 if str(_r.measurement_sign) == ">" else 1)
        _v = int(str(_r.measurement_sign) not in ("<=", "<") and _x >= _ng)
    _kh44.setdefault((_r.genome_id, _d), set()).add(_v)
_kh44 = {k: v.pop() for k, v in _kh44.items() if len(v) == 1}


def _lu44(g):
    h = _G44[_G44.bo_gen == g]
    bl = h[h.lop == "BETA-LACTAM"].ho.tolist()
    ampc = [x for x in bl if x.startswith(("blaCMY", "blaFOX", "blaDHA", "blaACC", "blaMOX", "blaACT", "blaMIR"))]
    ctx = [x for x in bl if x.startswith("blaCTX-M")]
    return {"AMP": int(bool(bl)), "AUG": int(bool(ampc)), "FOX": int(bool(ampc)), "AXO": int(bool(ampc or ctx)),
            "CHL": int((h.lop == "PHENICOL").any()), "FIS": int((h.lop == "SULFONAMIDE").any()), "TET": int((h.lop == "TETRACYCLINE").any())}


_o44 = _kb44 = _kc44 = 0
for _i, _d in _T44.groupby("cap"):
    _a = _d[_d.vai == "A"].bo_gen.iloc[0]; _b = _d[_d.vai == "B"].bo_gen.iloc[0]
    _la, _lb = _lu44(_a), _lu44(_b)
    for _t in ("AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"):
        _pa, _pb = _kh44.get((_a, _t)), _kh44.get((_b, _t))
        if _pa is None or _pb is None or _pa == _pb:
            continue
        _o44 += 1
        _kb44 += int(_la[_t] == _pb) + int(_lb[_t] == _pa)
        _kc44 += int(_la[_t] == _pa) + int(_lb[_t] == _pb)
check("GE: so o khac nhau", _o44, 6)
check("GE1: lan so khop ban ghi kia, khop chinh no", [_kb44, _kc44], [2, 10])
