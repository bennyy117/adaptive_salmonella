
# Khoi tinh lai doc lap cho dem 41 (dot FW, FX, FY, FZ va chuoi xoay hau nghiem). Duong khac: khoang cach dem nguyen bang XOR tren bit nen,
# dem ST bang Counter, doc BioSample bang bieu thuc chinh quy, do chua bang searchsorted.
print("=" * 25, "dem thu bon muoi mot: khoi truot mot vi tri (FW), MLST (FX), chuoi metadata (FY), loai cua bo gen 36.600 k-mer (FZ)")
import re as _re41
from collections import Counter as _C41
from scipy.stats import fisher_exact as _fe41
E29 = ROOT / "results/lech_mot_20261229"
_G41 = pd.read_csv(ROOT / "results/lech_ban_ghi_20261228/fu_da_so.csv", dtype={"bo_gen": str})
_P41 = np.stack([np.load(ROOT / "results/dong_20261227/ho_so" / f"{k}.npz")["co"][:25_000] for k in _G41.bo_gen])
_POP41 = np.array([bin(i).count("1") for i in range(256)], dtype=np.int32)


def _da_so41(bg):
    v = np.load(E29 / "ho_so_fw" / f"{bg}.npz")["co"][:25_000]
    d = _POP41[np.bitwise_xor(_P41, v[None, :])].sum(axis=1)
    o = np.argsort(d, kind="stable")[:10]
    return _C41(_G41.serovar.values[o]).most_common(1)[0][0]


check("FW1: serovar da so cua bo gen 590.12894", _da_so41("590.12894"), "Enteritidis")
check("FW2: serovar da so cua bo gen 590.12898", _da_so41("590.12898"), "Enteritidis")
_M41 = pd.read_csv(E29 / "fw_bvbrc_meta.csv", dtype=str).set_index("genome_id")
check("FW3: serovar ghi cua ban ghi 590.12894", _M41.at["590.12894", "serovar"], "Typhimurium var. 5-")
_meta41 = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).rename(columns={"Unnamed: 0": "key"}).drop_duplicates("key").set_index("key")
_st41 = {k: str(_meta41.at[k, "mlst"]).rsplit(".", 1)[-1] for k in _G41.bo_gen if k in _meta41.index and str(_meta41.at[k, "mlst"]) not in ("nan", "")}
_by41 = {}
for k, s in _st41.items():
    _by41.setdefault(s, []).append(k)
_sv41 = dict(zip(_G41.bo_gen, _G41.serovar))
_lm41 = {}
for k, s in _st41.items():
    c = _C41(_sv41[j] for j in _by41[s] if j != k)
    n = sum(c.values())
    if n >= 3 and c.most_common(1)[0][1] / n >= 0.7:
        _lm41[k] = c.most_common(1)[0][0] != _sv41[k]
_G41["pg"] = _G41.bo_gen.isin(_lm41); _G41["lm"] = _G41.bo_gen.map(_lm41).fillna(False).astype(bool)
for _ma41, _nh41, _a41, _b41 in (("FX1", _G41.lech, 10, 10), ("FX2", ~_G41.lech, 2377, 4), ("FX3", _G41.lech_da_so, 14, 14)):
    check(f"{_ma41}: so phan giai duoc", int((_nh41 & _G41.pg).sum()), _a41)
    check(f"{_ma41}: so lech MLST", int((_nh41 & _G41.pg & _G41.lm).sum()), _b41)
_q41 = _G41[_G41.pg]
_t41 = [[int((_q41.o_sai & _q41.lm).sum()), int((_q41.o_sai & ~_q41.lm).sum())], [int((~_q41.o_sai & _q41.lm).sum()), int((~_q41.o_sai & ~_q41.lm).sum())]]
check("FX4: bang bon o", _t41, [[1, 67], [13, 2306]])
check("FX4: p mot phia", round(_fe41(_t41, alternative="greater")[1], 3), 0.334)
_R41 = pd.read_csv(E29 / "fy_ena_run.csv", dtype=str)
_BV41 = pd.read_csv(ROOT / "results/gr1_era_20261223/fm_bvbrc_meta.csv", dtype=str).drop_duplicates("genome_id").set_index("genome_id")
_khoi41 = ["590.12893", "590.12895", "590.12896", "590.12899", "590.12900", "590.12901", "590.12902", "590.12903"]
check("FY1: luot chay thuoc dung BioSample", sum(int(_BV41.at[g, "biosample_accession"] in set(_R41[_R41.bo_gen == g].sample_accession)) for g in _khoi41), 8)
_ok41 = 0
for g in _khoi41:
    x = (E29 / "fy_biosample" / f"{_BV41.at[g, 'biosample_accession']}.xml").read_text(encoding="utf-8")
    m = _re41.search(r'attribute_name="serovar"[^>]*>([^<]+)<', x)
    _ok41 += int(m is not None and _sv41[g].lower() in m.group(1).lower())
check("FY2: serovar BioSample trung BV-BRC", _ok41, 8)
check("FY3: hai ban ghi khac luot chay", _BV41.at["590.12643", "sra_accession"] != _BV41.at["590.12896", "sra_accession"], True)


def _chua41(ref, asm):
    p = np.searchsorted(asm, ref); p[p >= len(asm)] = 0
    return float((asm[p] == ref).mean())


_ec41 = np.load(E29 / "fz_kmer_CP009072.1.npy"); _k1241 = np.load(E29 / "fz_kmer_NC_000913.3.npy"); _az41 = np.load(E29 / "fz_kmer_NC_010067.1.npy")
for g in ("590.12643", "590.12896"):
    a = np.load(E29 / f"fz_kmer_{g}.npy")
    check(f"FZ1: {g} chua k-mer E. coli K-12", round(_chua41(_k1241, a), 4), 0.0146 if g == "590.12896" else 0.0145)
    check(f"FZ2: {g} chua k-mer ATCC 25922", round(_chua41(_ec41, a), 3), 0.013)
    check(f"hau nghiem: {g} chua k-mer arizonae RSK2980", round(_chua41(_az41, a), 2), 0.80)
# chuoi xoay hau nghiem: 13 luot chay SRR3664702 toi SRR3664714, bo gen cua luot k khop serovar ghi cua luot k cong 1, luot cuoi vong ve luot dau
_E41 = pd.read_csv(E29 / "fw_ena_prjna292661.tsv", sep="\t", dtype=str)
_E41 = _E41[_E41.run_accession.isin([f"SRR{i}" for i in range(3664702, 3664715)])].sort_values("run_accession")
_W41 = pd.read_csv(E29 / "fw_cua_so.csv", dtype=str).set_index("bo_gen")
_bv41 = {"SRR3664702": "28901.8768"}
for g, s in zip(pd.read_csv(E29 / "fw_bvbrc_meta.csv", dtype=str).genome_id, pd.read_csv(E29 / "fw_bvbrc_meta.csv", dtype=str).sra_accession):
    _bv41[str(s)] = g
_kieu41 = {"11": "Enteritidis", "15": "Heidelberg", "19": "Typhimurium", "27": "Saintpaul", "32": "Infantis", "152": "Kentucky", "869": "IIIa", "1973": "Enteritidis"}
_ghi41, _gen41 = [], []
for r in _E41.run_accession:
    g = _bv41[r]
    ghi_ = _sv41.get(g) if g in _sv41 else _M41.at[g, "serovar"]
    st_ = _st41.get(g) if g in _st41 else str(_M41.at[g, "mlst"]).rsplit(".", 1)[-1]
    _ghi41.append("IIIa" if "IIIa" in str(ghi_) else ("Typhimurium" if "Typhimurium" in str(ghi_) else str(ghi_)))
    _gen41.append(_kieu41[st_])
check("chuoi xoay: so luot chay", len(_ghi41), 13)
check("chuoi xoay: bo gen khop ban ghi ke tiep (vong)", sum(_gen41[i] == _ghi41[(i + 1) % 13] for i in range(13)), 13)
check("chuoi xoay: bo gen khop ban ghi cua chinh no", sum(_gen41[i] == _ghi41[i] for i in range(13)), 1)
