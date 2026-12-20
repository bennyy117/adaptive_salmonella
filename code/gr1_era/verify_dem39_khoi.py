# Khoi tinh lai doc lap cho dem 39 (dot FT). Duong khac: khoang cach Hamming bang phep XOR tren mang bit dong goi, khong qua phep nhan ma tran.
print("=" * 25, "dem thu ba muoi chin: dong cua nhom Z ngoai theo k-mer nhiem sac the (FT)")
E27 = ROOT / "results/dong_20261227"
_T39 = pd.read_csv(E27 / "bang_ft.csv", dtype=str)
_P39 = {k: np.load(E27 / "ho_so" / f"{k}.npz")["co"] for k in _T39.bo_gen}
_POP39 = np.array([bin(i).count("1") for i in range(256)], dtype=np.int64)
_nnq39 = {}; _ser39 = {}
for _s39, _g39 in _T39.groupby("serovar"):
    _ks = _g39.bo_gen.tolist(); _nh = _g39.nhom.tolist()
    _M = np.stack([_P39[k] for k in _ks])
    _pool = [i for i, x in enumerate(_nh) if x in ("Q", "P")]
    for i, k in enumerate(_ks):
        _cand = [j for j in _pool if j != i]
        _d = np.array([_POP39[np.bitwise_xor(_M[i], _M[j])].sum() for j in _cand]) / 200_000
        _o = [_cand[j] for j in np.argsort(_d, kind="stable")[:10]]
        _nnq39[k] = sum(1 for j in _o if _nh[j] == "Q")
    _mq = float(np.median([_nnq39[k] for k, x in zip(_ks, _nh) if x == "Q"])); _mp = float(np.median([_nnq39[k] for k, x in zip(_ks, _nh) if x == "P"]))
    _ser39[_s39] = (_mq, _mp)
_pb39 = [s for s, (q, p) in _ser39.items() if q - p >= 3]
check("FT1: serovar phan biet duoc", sorted(_pb39), ["Anatum", "Enteritidis", "Newport", "Saintpaul"])
_Z39 = _T39[(_T39.nhom == "Z") & _T39.serovar.isin(_pb39)]
_gn39 = sum(1 for _, r in _Z39.iterrows() if _nnq39[r.bo_gen] <= sum(_ser39[r.serovar]) / 2)
check("FT2: bo gen Z giong chung nhay", _gn39, 8)
check("FT2: bo gen Z trong serovar phan biet duoc", len(_Z39), 11)
check("FT3: trung binh NNQ cua Z", round(float(np.mean([_nnq39[k] for k in _T39[_T39.nhom == "Z"].bo_gen])), 2), 4.08)
_i39 = _P39["590.12900"]; _j39 = _P39["590.15189"]
check("FT hau nghiem: so k-mer khac nhau giua 590.12900 va Enteritidis 590.15189", int(_POP39[np.bitwise_xor(_i39, _j39)].sum()), 121)
