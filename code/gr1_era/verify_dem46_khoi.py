
# Khoi tinh lai doc lap cho dem 46 (dot GG). Duong khac: doc lai metadata goc, chuan hoa va xep thu tu viet lai, dem bang Counter.
print("=" * 25, "dem thu bon muoi sau: quet moi bo gen Salmonella co khang sinh do tren BV-BRC (GG)")
import re as _re46
from collections import Counter as _C46
E34 = ROOT / "results/quet_csdl_20270103"
_M46 = pd.read_csv(E34 / "gg_bvbrc_meta.csv", dtype=str)
check("GG: so ban ghi AMR Panel", len(_M46), 24002)


def _cn46(x):
    x = "" if pd.isna(x) else str(x).strip().lower()
    if not x or x in ("missing", "not collected", "not applicable", "na", "n/a", "unknown", "-"):
        return ""
    if "iiia" in x or "arizonae" in x or "18:z4,z23" in x:
        return "IIIa"
    if "typhimurium" in x or _re46.search(r"4,\s*\[?5\]?,?\s*12:i", x) or "4,12:i" in x:
        return "Typhimurium"
    for w in ("salmonella", "enterica", "subsp.", "serovar", "ser."):
        x = x.replace(w, " ")
    return " ".join(x.split())


_rows46 = []
for _g, _s, _sv, _m in zip(_M46.genome_id, _M46.sra_accession.fillna(""), _M46.serovar, _M46.mlst.fillna("")):
    _r = _re46.search(r"([SED]RR)(\d+)", _s)
    _t = _m.rsplit(".", 1)[-1] if _m.rsplit(".", 1)[-1].isdigit() else None
    _v = _cn46(_sv)
    if _r and _t and _v:
        _rows46.append((_r.group(1), int(_r.group(2)), _r.group(0), _g, _v, _t))
_E46 = pd.DataFrame(_rows46, columns=["p", "n", "luot", "g", "sv", "st"]).drop_duplicates("luot").sort_values(["p", "n"]).reset_index(drop=True)
check("GG: ban ghi danh gia duoc", len(_E46), 16976)
_cnt46 = {t: _C46(x.sv) for t, x in _E46.groupby("st")}
_ss46 = []
for _t, _v in zip(_E46.st, _E46.sv):
    _c = _cnt46[_t].copy(); _c[_v] -= 1; _n = sum(_c.values())
    _top = _c.most_common(1)[0] if _n >= 5 else (None, 0)
    _ss46.append(_top[0] if _n >= 5 and _top[1] / _n >= 0.8 else "")
_E46["ss"] = _ss46
check("GG: phan giai duoc", int((_E46.ss != "").sum()), 14933)
check("GG1: trai MLST", int(((_E46.ss != "") & (_E46.ss != _E46.sv)).sum()), 426)
_lk46 = [(_E46.p[i] == _E46.p[i + 1]) and (_E46.n[i + 1] - _E46.n[i] <= 5) and _E46.ss[i] != "" and _E46.ss[i] == _E46.sv[i + 1] and _E46.ss[i] != _E46.sv[i]
         for i in range(len(_E46) - 1)]
_bo46 = set(f"SRR{i}" for i in range(3664702, 3664715))
check("GG0: lien ket cua bo da biet", sum(1 for i in range(len(_E46) - 1) if _lk46[i] and _E46.luot[i] in _bo46 and _E46.luot[i + 1] in _bo46), 11)
_ch46 = []
_i = 0
while _i < len(_lk46):
    if _lk46[_i]:
        _j = _i
        while _j < len(_lk46) and _lk46[_j]:
            _j += 1
        if _j - _i + 1 >= 3:
            _ch46.append((_E46.luot[_i], _E46.luot[_j]))
        _i = _j
    else:
        _i += 1
check("GG2: chuoi chat moi ngoai bo da biet", [c for c in _ch46 if c[0] not in _bo46], [("SRR3330386", "SRR3330388")])
