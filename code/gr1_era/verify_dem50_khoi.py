
# Khoi tinh lai doc lap cho dem 50 (dot GK): dem lai cap bu bang duyet truc tiep bang o sai va so mau NARMS.
print("=" * 25, "dem thu nam muoi: cap bu noi bo theo so mau (GK)")
import common as _C50
_s50, _, _ = _C50.load()
_W50 = pd.read_csv(ROOT / "results/doc_tho_20261224/giai_phau_moi_o_sai.csv", dtype=str)
_W50 = _W50[_W50.cohort == "noi"]
_B50 = pd.read_csv(ROOT / "results/gr1_era_20261223/bang_21_bo_gen.csv", dtype=str)
_M50 = _B50[_B50.nhom_ngan == "A"].genome.tolist()
_F50 = sorted(_W50[_W50.chieu == "bao nham"].bo_gen.unique())
_sp50 = _s50["Specimen ID"].to_dict()


def _vt50(g):
    a, b = _sp50[g].split("-")
    return a, int(b)


_cap50 = 0
for _m in _M50:
    _bs = set(_W50[(_W50.bo_gen == _m) & (_W50.chieu == "bo sot")].thuoc)
    for _f in _F50:
        _bn = set(_W50[(_W50.bo_gen == _f) & (_W50.chieu == "bao nham")].thuoc)
        (_pm, _nm), (_pf, _nf) = _vt50(_m), _vt50(_f)
        _cap50 += int(_pm == _pf and abs(_nm - _nf) <= 2 and bool(_bs & _bn))
check("GK: so bo gen bao nham noi bo", len(_F50), 7)
check("GK: so bo gen trong allele bi bo sot", len(_M50), 16)
check("GK1: so cap bu", _cap50, 0)
