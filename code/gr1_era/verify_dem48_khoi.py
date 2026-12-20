
# Khoi tinh lai doc lap cho dem 48 (dot GI): dem lai so bo gen Z co lang gieng mang gene du cac lop ung voi thuoc khang, bang luat viet lai.
print("=" * 25, "dem thu bon muoi tam: lang gieng cua bay bo gen Z (GI)")
E36 = ROOT / "results/z_lang_gieng_20270105"
_L48 = pd.read_csv(E36 / "gi_lang_gieng.csv", dtype=str)
_G48 = pd.read_csv(E36 / "gi_gene.csv", dtype=str)
_Xe48, _Ye48, _ = K.load_external()
_Ye48.index = [str(k) for k in _Ye48.index]
_lop48 = {"AMP": ("BETA-LACTAM",), "FIS": ("SULFONAMIDE",), "TET": ("TETRACYCLINE",), "CHL": ("PHENICOL",)}
_ampc48 = ("blaCMY", "blaFOX", "blaDHA", "blaACC", "blaMOX", "blaACT", "blaMIR")
_dem48 = 0
for _z in ["590.12350", "590.14838", "590.15276", "590.16068", "590.16138", "590.13676", "590.15818"]:
    _kh = [t for t in ("AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET") if pd.notna(_Ye48.at[_z, t]) and _Ye48.at[_z, t] == 1]
    _ok = False
    for _g in _L48[_L48.bo_gen_z == _z].genome_id.unique():
        _h = _G48[(_G48.bo_gen == _g) & (_G48.ho != "_DA_TIM")]
        _ho, _lp = set(_h.ho), set(_h.lop.dropna())
        _ac = any(x.startswith(_ampc48) for x in _ho)
        _cov = {"AMP": "BETA-LACTAM" in _lp, "AUG": _ac, "FOX": _ac, "AXO": _ac or any(x.startswith("blaCTX-M") for x in _ho),
                "CHL": "PHENICOL" in _lp, "FIS": "SULFONAMIDE" in _lp, "TET": "TETRACYCLINE" in _lp}
        if all(_cov[t] for t in _kh):
            _ok = True
    _dem48 += int(_ok)
check("GI1: bo gen Z co lang gieng mang gene phu hop", _dem48, 7)
check("GI: so ban ghi lang gieng tim thay", len(_L48), 24)
