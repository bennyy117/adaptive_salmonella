
# Khoi tinh lai doc lap cho dem 43 (dot GD, quet ca du an). Duong khac: chuan hoa serovar viet lai, ST lay bang tach chuoi, dem bang Counter.
print("=" * 25, "dem thu bon muoi ba: quet PRJNA292661 theo MLST (GD) va cap trao doi (hau nghiem)")
import re as _re43
from collections import Counter as _C43
E31 = ROOT / "results/quet_du_an_20261231"
_R43 = pd.read_csv(E31 / "gd_ena_prjna292661.tsv", sep="\t", dtype=str)


def _cn43(a, b):
    for x in (a, b):
        x = "" if pd.isna(x) else str(x).strip().lower()
        if not x or x in ("missing", "not collected", "not applicable", "na", "n/a", "unknown"):
            continue
        if "iiia" in x or "arizonae" in x or "18:z4,z23" in x:
            return "IIIa"
        if "typhimurium" in x or _re43.search(r"4,\s*\[?5\]?,?\s*12:i", x) or "4,12:i" in x:
            return "Typhimurium"
        for w in ("salmonella", "enterica", "subsp.", "serovar", "ser."):
            x = x.replace(w, " ")
        return " ".join(x.split())
    return ""


_R43["sv"] = [_cn43(a, b) for a, b in zip(_R43.serovar, _R43.serotype)]
_R43["n"] = _R43.run_accession.str[3:].astype(int)
_R43 = _R43.sort_values("n").reset_index(drop=True)
_B43 = pd.read_csv(E31 / "gd_bvbrc_theo_sra.csv", dtype=str)
_st43 = {}
for _s, _m in zip(_B43.sra_accession.fillna(""), _B43.mlst.fillna("")):
    _t = _m.rsplit(".", 1)[-1] if _m and _m.rsplit(".", 1)[-1].isdigit() else None
    for _r in _re43.split(r"[,; ]+", _s):
        if _r and _t and _r not in _st43:
            _st43[_r] = _t
_R43["st"] = _R43.run_accession.map(_st43)
_ev43 = _R43[(_R43.sv != "") & _R43.st.notna()]
check("GD: so luot danh gia duoc", len(_ev43), 1729)
_cnt43 = {t: _C43(g.sv) for t, g in _ev43.groupby("st")}
_ss43 = {}
for _r in _ev43.itertuples():
    _c = _cnt43[_r.st].copy(); _c[_r.sv] -= 1
    _n = sum(_c.values())
    if _n >= 5:
        _top, _k = _c.most_common(1)[0]
        if _k / _n >= 0.8:
            _ss43[_r.run_accession] = _top
_R43["ss"] = _R43.run_accession.map(_ss43)
_tr43 = _R43.ss.notna() & (_R43.ss != _R43.sv)
check("GD: so luot phan giai duoc", int(_R43.ss.notna().sum()), 1635)
check("GD: so luot trai MLST", int(_tr43.sum()), 43)
_bo43 = _R43.run_accession.isin([f"SRR{i}" for i in range(3664702, 3664715)])
check("GD: luot trai MLST trong bo da biet", int((_tr43 & _bo43).sum()), 11)
_ib43 = [i for i in range(len(_R43) - 1) if _bo43.iloc[i] and _bo43.iloc[i + 1]]
check("GD5: cap lien nhau trong bo khop luot sau", sum(1 for i in _ib43 if _R43.ss.iloc[i] == _R43.sv.iloc[i + 1]), 11)
_cap43 = []
for i in range(len(_R43)):
    if not _tr43.iloc[i]:
        continue
    for j in range(i + 1, min(len(_R43), i + 6)):
        if _tr43.iloc[j] and _R43.ss.iloc[i] == _R43.sv.iloc[j] and _R43.ss.iloc[j] == _R43.sv.iloc[i]:
            _cap43.append((_R43.run_accession.iloc[i], _R43.run_accession.iloc[j]))
check("hau nghiem: cap trao doi trong vong nam vi tri", len(_cap43), 7)
check("hau nghiem: cap trao doi ngoai bo da biet", sum(1 for a, b in _cap43 if not (a.startswith("SRR36647") and 3664702 <= int(a[3:]) <= 3664714)), 6)
