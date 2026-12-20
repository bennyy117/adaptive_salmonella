"""Kiem toan doc lap dot AL, phan 1: tinh lai C1 toi C7 bang duong rieng.

  /c/Python313/python.exe code/gr1_audit/audit_al_1_core.py > results/gr1_audit_20261208/al_1_core_console.txt

Duong doc lap:
  - doc thang cac tep tho bang module csv (khoa giu la chuoi), KHONG goi cat.load_external,
    cat.load_internal, cat.audit, cat.revise, cat.score, cat.rule_pred, common.load;
  - phep do, phep sua, phep cham viet lai bang tap hop (set) tren tung bo gen, khong dung ma tran;
  - nhan noi bo dung lai tu source_samples.csv bang mot bo tach token rieng (khop dai nhat theo tu
    vung NARMS, bat buoc an het chuoi);
  - danh muc goc chep tay o day roi doi chieu voi canon.FAM_DRUG.
Khong ghi de tep nao cua du an. Chi ghi vao results/gr1_audit_20261208/al_*.
"""
import csv
import importlib.util
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_audit_20261208"
OUT.mkdir(parents=True, exist_ok=True)

THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET", "CIP", "NAL", "GEN"]
N_MIN, P_SAI, P_THIEU, P_NEN = 10, 0.25, 0.75, 0.25

# danh muc goc, chep tay tu canon.py dong 65 toi 76
GOC = {
    "AMP": ["blaTEM", "blaCARB", "blaOXA", "blaSHV", "blaCMY", "blaCTX-M", "blaHERA", "blaDHA",
            "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AUG": ["blaCMY", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AXO": ["blaCTX-M", "blaSHV", "blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM",
            "blaKPC", "blaHERA"],
    "FOX": ["blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "CHL": ["floR", "cat", "cmlA"],
    "FIS": ["sul"],
    "TET": ["tet"],
    "CIP": ["qnr", "gyrA", "parC", "aac6Ib-cr", "oqx"],
    "NAL": ["qnr", "gyrA", "parC", "oqx"],
    "GEN": ["aac", "aph"],
}


def tieu_de(s):
    print("\n" + "=" * 100)
    print(s)
    print("=" * 100)


def so(a, b, ten):
    """In mot dong doi chieu: gia tri neu trong tai lieu (a) va gia tri tu tinh (b)."""
    ok = (a == b)
    print(f"  [{'KHOP' if ok else 'LECH'}] {ten}: tai lieu {a} | tu tinh {b}")
    return ok


# ------------------------------------------------------------------ 0. nap du lieu tho
tieu_de("0. NAP DU LIEU THO VA KIEM HINH DANG")
spec = importlib.util.spec_from_file_location("canon_goc", ROOT / "code/seqgraph_pipeline/canon.py")
canon = importlib.util.module_from_spec(spec)
spec.loader.exec_module(canon)
assert {d: list(v) for d, v in canon.FAM_DRUG.items()} == GOC, "danh muc chep tay lech canon.FAM_DRUG"
print("danh muc goc chep tay == canon.FAM_DRUG:", True,
      "| so cap:", sum(len(v) for v in GOC.values()))

mang = {"external": {}, "internal": {}}
with open(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", newline="", encoding="utf-8") as fh:
    rd = csv.reader(fh)
    dau = next(rd)
    assert dau[:2] == ["cohort", "key"]
    HO = dau[2:]
    gia_tri = Counter()
    for dong in rd:
        assert len(dong) == len(dau)
        coh, key = dong[0], dong[1]
        assert key not in mang[coh], f"khoa trung {key}"
        for v in dong[2:]:
            gia_tri[v] += 1
        mang[coh][key] = frozenset(f for f, v in zip(HO, dong[2:]) if float(v) > 0)
print(f"ma tran ho: {len(HO)} ho | ngoai {len(mang['external'])} | noi bo {len(mang['internal'])} | "
      f"gia tri trong ma tran: {dict(gia_tri)}")
khong_co_cot = sorted({f for v in GOC.values() for f in v} - set(HO))
print("ho co trong danh muc ma khong co cot trong ma tran (luat bo qua):", khong_co_cot)


def doc_bang(path):
    with open(path, newline="", encoding="utf-8") as fh:
        rd = csv.reader(fh)
        dau = next(rd)
        out = {}
        for dong in rd:
            assert dong[0] not in out, f"khoa trung {dong[0]}"
            out[dong[0]] = dict(zip(dau[1:], dong[1:]))
    return dau[1:], out


cot_nhan, bang_nhan = doc_bang(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv")
cot_nguon, bang_nguon = doc_bang(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv")
cot_meta, bang_meta = doc_bang(ROOT / "results/seqgraph_data/external_meta.csv")
assert cot_nhan == THUOC and cot_nguon == THUOC, (cot_nhan, cot_nguon)
print(f"bang nhan ngoai: {len(bang_nhan)} dong | bang nguon: {len(bang_nguon)} | meta: {len(bang_meta)}")
gt_nhan = Counter(v for r in bang_nhan.values() for v in r.values())
gt_nguon = Counter(v for r in bang_nguon.values() for v in r.values())
print("gia tri trong bang nhan:", dict(gt_nhan))
print("gia tri trong bang nguon:", dict(gt_nguon))
assert set(gt_nhan) <= {"", "0.0", "1.0"}

NG = sorted(set(mang["external"]) & set(bang_nhan) & set(bang_meta))
print(f"cohort ngoai = giao ba bang: {len(NG)} bo gen (tai lieu: 2518)")
nhan = {d: {} for d in THUOC}
nguon = {d: {} for d in THUOC}
lech_nguon = 0
for k in NG:
    for d in THUOC:
        v = bang_nhan[k][d]
        s_ = bang_nguon[k][d]
        if v != "":
            nhan[d][k] = int(float(v))
            nguon[d][k] = s_
            if s_ not in ("MIC", "kieu_hinh"):
                lech_nguon += 1
        elif s_ != "":
            lech_nguon += 1
print("o co nhan ma khong co nguon, hoac co nguon ma khong co nhan:", lech_nguon)
sv = {k: bang_meta[k]["serovar"] for k in NG}
SV = sorted(set(sv.values()))
assert "" not in SV
print("serovar:", {s_: sum(1 for k in NG if sv[k] == s_) for s_ in SV})
print("nhan theo thuoc:", {d: len(nhan[d]) for d in THUOC})
print("khang theo thuoc:", {d: sum(nhan[d].values()) for d in THUOC})
print("o nguon MIC theo thuoc:", {d: sum(1 for v in nguon[d].values() if v == "MIC") for d in THUOC})
tong_o = sum(len(nhan[d]) for d in THUOC)
tong_R = sum(sum(nhan[d].values()) for d in THUOC)
print(f"tong o {tong_o}, tong o khang {tong_R}")


# ------------------------------------------------------------------ cac ham cot loi (tap hop)
def do_dm(keys, nhan_, mang_, dm, n_min=N_MIN, p_sai=P_SAI, p_thieu=P_THIEU, p_nen_max=P_NEN):
    """Phep do. Tra (bang, cac dong 'bo', cac dong 'them')."""
    bang, bo, them = [], [], []
    for d in THUOC:
        co = [(k, nhan_[d][k]) for k in keys if k in nhan_[d]]
        if not co:
            continue
        liet = set(dm[d])
        nen = [y for k, y in co if not (mang_[k] & liet)]
        p_nen = (sum(nen) / len(nen)) if nen else float("nan")
        for f in HO:
            khac = liet - {f}
            don = [y for k, y in co if (f in mang_[k]) and not (mang_[k] & khac)]
            n = len(don)
            if n == 0:
                continue
            r = sum(don)
            trong = f in liet
            bang.append(dict(thuoc=d, ho=f, trong=trong, n_don=n, R_don=r, p_don=r / n,
                             n_nen=len(nen), p_nen=p_nen))
            if trong and n >= n_min and r / n <= p_sai:
                bo.append((d, f))
            if (not trong) and n >= n_min and r / n >= p_thieu and p_nen < p_nen_max:
                them.append((d, f))
    return bang, bo, them


def sua_dm(dm, bo, them):
    moi = {d: list(v) for d, v in dm.items()}
    for d, f in bo:
        moi[d].remove(f)
    for d, f in them:
        assert f not in moi[d]
        moi[d].append(f)
    return moi


def dong_khac(dm_a, dm_b):
    out = set()
    for d in THUOC:
        for f in set(dm_a[d]) - set(dm_b[d]):
            out.add((d, f, "bo"))
        for f in set(dm_b[d]) - set(dm_a[d]):
            out.add((d, f, "them"))
    return out


def cham(keys, nhan_, mang_, dm, loc=None):
    """Dem o. loc(d, k) -> bool de chon o (vi du chi o MIC)."""
    tong = dict(FN=0, FP=0, TP=0, TN=0, R=0, n=0)
    theo = {}
    for d in THUOC:
        liet = set(dm[d])
        c = dict(FN=0, FP=0, TP=0, TN=0, R=0, n=0)
        for k in keys:
            if k not in nhan_[d]:
                continue
            if loc is not None and not loc(d, k):
                continue
            y = nhan_[d][k]
            g = bool(mang_[k] & liet)
            c["n"] += 1
            c["R"] += y
            if y and g:
                c["TP"] += 1
            elif y and not g:
                c["FN"] += 1
            elif (not y) and g:
                c["FP"] += 1
            else:
                c["TN"] += 1
        theo[d] = c
        for kk in tong:
            tong[kk] += c[kk]
    tong["sai"] = tong["FN"] + tong["FP"]
    return tong, theo


MX = mang["external"]

# ------------------------------------------------------------------ C1
tieu_de("C1. BON DONG CUA DANH MUC SUA VA DO ON DINH QUA 8 LAN BO SEROVAR")
bang_full, bo_full, them_full = do_dm(NG, nhan, MX, GOC)
SUA = sua_dm(GOC, bo_full, them_full)
bon = dong_khac(GOC, SUA)
print("phep do tren toan bo cohort ngoai de nghi:", sorted(bon))
so(4, len(bon), "so dong cua danh muc sua trong mau")
so({("AXO", "blaHERA", "bo"), ("CIP", "gyrA", "bo"), ("GEN", "aph", "bo"), ("GEN", "ant", "them")}, bon,
   "bon dong")
SUA_NEU = {d: list(v) for d, v in GOC.items()}
SUA_NEU["AXO"].remove("blaHERA"); SUA_NEU["CIP"].remove("gyrA"); SUA_NEU["GEN"].remove("aph"); SUA_NEU["GEN"].append("ant")
assert {d: sorted(v) for d, v in SUA.items()} == {d: sorted(v) for d, v in SUA_NEU.items()}
print("so cap co tap don khong rong:", len(bang_full), "| tap don tu 10:", sum(1 for r in bang_full if r["n_don"] >= 10),
      "(tai lieu J: 217 va 114)")
print("bon dong, so lieu tren toan bo:")
for d, f, k in sorted(bon):
    r = [x for x in bang_full if x["thuoc"] == d and x["ho"] == f][0]
    print(f"   {k:4s} {f:8s} {d}: n_don {r['n_don']}, R_don {r['R_don']}, p_don {r['p_don']:.4f}, p_nen {r['p_nen']:.4f}")

dm_lo, dong_lo, bang_lo = {}, {}, {}
for s_ in SV:
    tr = [k for k in NG if sv[k] != s_]
    te = [k for k in NG if sv[k] == s_]
    assert not (set(tr) & set(te)) and len(tr) + len(te) == len(NG)
    b, bo, them = do_dm(tr, nhan, MX, GOC)
    dm_lo[s_] = sua_dm(GOC, bo, them)
    dong_lo[s_] = dong_khac(GOC, dm_lo[s_])
    bang_lo[s_] = b
dem = {t: sum(1 for s_ in SV if t in dong_lo[s_]) for t in sorted(bon)}
print("\nso lan (tren 8) moi dong duoc de nghi lai:")
neu = {("AXO", "blaHERA", "bo"): 8, ("CIP", "gyrA", "bo"): 8, ("GEN", "aph", "bo"): 8, ("GEN", "ant", "them"): 7}
for t in sorted(bon):
    so(neu[t], dem[t], f"{t[2]} {t[1]} {t[0]}")
la = set().union(*dong_lo.values()) - bon
so(0, len(la), "so dong moi ma phep do toan bo khong de nghi (AL4)")
print("\nbien an toan cua tung dong o tung lan bo serovar (n_don can >= 10; bo: p_don <= 0,25; them: p_don >= 0,75):")
print(f"   {'bo serovar':12s} " + " | ".join(f"{t[1]+'/'+t[0]:>22s}" for t in sorted(bon)))
ghi = []
for s_ in SV:
    o = []
    for d, f, k in sorted(bon):
        r = [x for x in bang_lo[s_] if x["thuoc"] == d and x["ho"] == f]
        if r:
            r = r[0]
            o.append(f"n {r['n_don']:3d} R {r['R_don']:3d} p {r['p_don']:.3f}")
            ghi.append(dict(bo_serovar=s_, thuoc=d, ho=f, kieu=k, n_don=r["n_don"], R_don=r["R_don"],
                            p_don=round(r["p_don"], 4), p_nen=round(r["p_nen"], 4),
                            de_nghi=(d, f, k) in dong_lo[s_]))
        else:
            o.append("n   0")
            ghi.append(dict(bo_serovar=s_, thuoc=d, ho=f, kieu=k, n_don=0, R_don=0, p_don="", p_nen="",
                            de_nghi=False))
    print(f"   {s_:12s} " + " | ".join(f"{x:>22s}" for x in o))
with open(OUT / "al_c1_dong_theo_lan.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(ghi[0].keys())); w.writeheader(); w.writerows(ghi)
print("\nphan bo tap don cua bon dong theo serovar (toan bo cohort):")
for d, f, k in sorted(bon):
    liet = set(GOC[d]); khac = liet - {f}
    c = Counter(); cr = Counter()
    for kk in NG:
        if kk in nhan[d] and f in MX[kk] and not (MX[kk] & khac):
            c[sv[kk]] += 1; cr[sv[kk]] += nhan[d][kk]
    print(f"   {f}/{d}: " + ", ".join(f"{s_} {c[s_]} ({cr[s_]} khang)" for s_ in SV if c[s_]))

# ------------------------------------------------------------------ C2 C3 C4
tieu_de("C2 C3 C4. CHAM TUNG SEROVAR BANG BA DANH MUC")
la_mic = lambda d, k: nguon[d][k] == "MIC"
hang = []
for s_ in SV:
    te = [k for k in NG if sv[k] == s_]
    r = dict(serovar=s_, n_bo_gen=len(te))
    for ten, dm in (("goc", GOC), ("boS", dm_lo[s_]), ("trong_mau", SUA)):
        t, _ = cham(te, nhan, MX, dm)
        tm, _ = cham(te, nhan, MX, dm, loc=la_mic)
        r.update({f"sai_{ten}": t["sai"], f"FN_{ten}": t["FN"], f"FP_{ten}": t["FP"],
                  f"sai_{ten}_mic": tm["sai"], f"FN_{ten}_mic": tm["FN"], f"FP_{ten}_mic": tm["FP"]})
        r["n_o"], r["R"], r["n_o_mic"], r["R_mic"] = t["n"], t["R"], tm["n"], tm["R"]
    hang.append(r)
cot = ["serovar", "n_bo_gen", "n_o", "R", "sai_goc", "sai_boS", "sai_trong_mau", "FN_goc", "FN_boS",
       "FN_trong_mau", "FP_goc", "FP_boS", "FP_trong_mau", "n_o_mic", "R_mic", "sai_goc_mic",
       "sai_boS_mic", "sai_trong_mau_mic", "FN_goc_mic", "FN_boS_mic", "FN_trong_mau_mic",
       "FP_goc_mic", "FP_boS_mic", "FP_trong_mau_mic"]
print(" ".join(f"{c[:13]:>13s}" for c in cot[:13]))
for r in hang:
    print(" ".join(f"{str(r[c]):>13s}" for c in cot[:13]))
with open(OUT / "al_c2_loso_tinh_lai.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=cot); w.writeheader(); w.writerows([{c: r[c] for c in cot} for r in hang])
G = {c: sum(r[c] for r in hang) for c in cot if c != "serovar"}
print("\ngop tam serovar:")
so(16660, G["n_o"], "tong o")
so(2464, G["R"], "o khang")
so(598, G["sai_goc"], "o sai, danh muc goc")
so(184, G["sai_boS"], "o sai, danh muc do khong co serovar bi cham")
so(164, G["sai_trong_mau"], "o sai, danh muc do trong mau")
so(348, G["sai_goc_mic"], "chi o MIC: goc")
so(110, G["sai_boS_mic"], "chi o MIC: bo serovar")
so(90, G["sai_trong_mau_mic"], "chi o MIC: trong mau")
print(f"  (o MIC: {G['n_o_mic']} o, {G['R_mic']} khang)")
# doi chieu tung o voi al_loso.csv cua du an
with open(ROOT / "results/gr1_catalog_20261208/al_loso.csv", newline="", encoding="utf-8") as fh:
    goc_csv = {r["serovar"]: r for r in csv.DictReader(fh)}
lech = 0
for r in hang:
    g = goc_csv[r["serovar"]]
    for c in g:
        if c in ("serovar", "n_dong"):
            continue
        if int(g[c]) != r[c]:
            lech += 1
            print("   LECH", r["serovar"], c, g[c], r[c])
    if int(g["n_dong"]) != len(dong_lo[r["serovar"]]):
        lech += 1
        print("   LECH n_dong", r["serovar"])
print(f"  doi chieu tung o voi al_loso.csv ({len(hang)} serovar x {len(next(iter(goc_csv.values()))) - 1} cot): {lech} o lech")

print("\nC3. phan cai thien lay lai duoc:")
cai_tm = G["sai_goc"] - G["sai_trong_mau"]; cai_lo = G["sai_goc"] - G["sai_boS"]
so(434, cai_tm, "cai thien trong mau (o)")
so(414, cai_lo, "cai thien bo serovar (o)")
print(f"  ti le lay lai: {cai_lo}/{cai_tm} = {cai_lo / cai_tm:.6f} -> {100 * cai_lo / cai_tm:.1f} phan tram (tai lieu 95,4)")
cm_tm = G["sai_goc_mic"] - G["sai_trong_mau_mic"]; cm_lo = G["sai_goc_mic"] - G["sai_boS_mic"]
print(f"  chi o MIC: {cm_lo}/{cm_tm} = {100 * cm_lo / cm_tm:.1f} phan tram (tai lieu khong neu con so nay)")
xau = [r["serovar"] for r in hang if r["sai_boS"] > r["sai_goc"]]
so(0, len(xau), "so serovar co tong o sai te hon danh muc goc (AL5)")
xau_fn = [(r["serovar"], r["FN_goc"], r["FN_boS"]) for r in hang if r["FN_boS"] > r["FN_goc"]]
xau_fp = [(r["serovar"], r["FP_goc"], r["FP_boS"]) for r in hang if r["FP_boS"] > r["FP_goc"]]
xau_mic = [r["serovar"] for r in hang if r["sai_boS_mic"] > r["sai_goc_mic"]]
print(f"  serovar co O BO SOT te hon danh muc goc: {xau_fn}")
print(f"  serovar co o bao nham te hon danh muc goc: {xau_fp}")
print(f"  serovar co tong o sai te hon, chi o MIC: {xau_mic}")

print("\nC4. bao nham va bo sot:")
so(511, G["FP_goc"], "bao nham, goc")
so(97, G["FP_trong_mau"], "bao nham, trong mau")
so(87, G["FN_goc"], "bo sot, goc")
so(67, G["FN_trong_mau"], "bo sot, trong mau")
print(f"  NGOAI MAU (danh muc bo serovar): bao nham {G['FP_boS']}, bo sot {G['FN_boS']}"
      f"  -> bo sot ngoai mau {'TANG' if G['FN_boS'] > G['FN_goc'] else 'giam'} {abs(G['FN_boS'] - G['FN_goc'])} o so voi goc")
print(f"  chi o MIC: bo sot goc {G['FN_goc_mic']} | bo serovar {G['FN_boS_mic']} | trong mau {G['FN_trong_mau_mic']}"
      f" ; bao nham goc {G['FP_goc_mic']} | bo serovar {G['FP_boS_mic']} | trong mau {G['FP_trong_mau_mic']}")

print("\nphan dong gop cua tung dong (sua MOT dong tren danh muc goc, cham tren toan bo 2518 bo gen):")
t0, th0 = cham(NG, nhan, MX, GOC)
for d, f, k in sorted(bon):
    dm1 = {x: list(v) for x, v in GOC.items()}
    if k == "bo":
        dm1[d].remove(f)
    else:
        dm1[d].append(f)
    t1, th1 = cham(NG, nhan, MX, dm1)
    print(f"   {k:4s} {f:8s} {d}: FN {t0['FN']} -> {t1['FN']} ({t1['FN'] - t0['FN']:+d}), "
          f"FP {t0['FP']} -> {t1['FP']} ({t1['FP'] - t0['FP']:+d}), o sai {t1['sai'] - t0['sai']:+d}")
tS, thS = cham(NG, nhan, MX, SUA)
print("   theo thuoc, goc -> sua trong mau (FN, FP):")
for d in THUOC:
    if (th0[d]["FN"], th0[d]["FP"]) != (thS[d]["FN"], thS[d]["FP"]):
        print(f"     {d}: n {th0[d]['n']}, R {th0[d]['R']}: ({th0[d]['FN']}, {th0[d]['FP']}) -> ({thS[d]['FN']}, {thS[d]['FP']})")

# ------------------------------------------------------------------ C5
tieu_de("C5. DONG ant VAO GEN")
thieu = {s_: sorted(bon - dong_lo[s_]) for s_ in SV if bon - dong_lo[s_]}
print("lan bo serovar co danh muc khac danh muc trong mau:", thieu)
so({"Saintpaul": [("GEN", "ant", "them")]}, thieu, "dong ant chi mat khi bo Saintpaul")
liet = set(GOC["GEN"])
don = [k for k in NG if k in nhan["GEN"] and "ant" in MX[k] and not (MX[k] & liet)]
c = Counter(sv[k] for k in don); cr = Counter()
for k in don:
    cr[sv[k]] += nhan["GEN"][k]
so(24, len(don), "bo gen mang mot minh ant va co nhan GEN")
so(21, sum(nhan["GEN"][k] for k in don), "trong so ay khang")
so({"Saintpaul": (19, 17), "Heidelberg": (5, 4)}, {s_: (c[s_], cr[s_]) for s_ in c}, "theo serovar (n, khang)")
r = [x for x in hang if x["serovar"] == "Saintpaul"][0]
so(15, r["FN_trong_mau"], "Saintpaul, bo sot voi danh muc trong mau")
so(37, r["FN_boS"], "Saintpaul, bo sot voi danh muc bo Saintpaul (khong co dong ant)")
so(31, r["FN_goc"], "Saintpaul, bo sot voi danh muc GOC (de so)")
te = [k for k in NG if sv[k] == "Saintpaul"]
for ten, dm in (("goc", GOC), ("bo Saintpaul", dm_lo["Saintpaul"]), ("trong mau", SUA)):
    _, th = cham(te, nhan, MX, dm)
    print(f"   Saintpaul GEN, {ten:13s}: n {th['GEN']['n']}, R {th['GEN']['R']}, FN {th['GEN']['FN']}, FP {th['GEN']['FP']}")
print("   nguon nhan GEN cua 24 bo gen ay:", dict(Counter(nguon["GEN"][k] for k in don)))
print("   mlst / nam cua 24 bo gen ay:")
cm = Counter((sv[k], bang_meta[k]["mlst"].split(".")[-1], bang_meta[k]["year"], nhan["GEN"][k]) for k in don)
for kk, v in sorted(cm.items()):
    print(f"      {kk[0]:10s} ST{kk[1]:5s} nam {kk[2]:5s} nhan GEN {kk[3]} : {v} bo gen")
# moi bo gen mang ant (khong chi tap don)
tat = [k for k in NG if k in nhan["GEN"] and "ant" in MX[k]]
print(f"   moi bo gen mang ant co nhan GEN: {len(tat)}, khang {sum(nhan['GEN'][k] for k in tat)}")
cc = Counter((("aac" in MX[k]), ("aph" in MX[k]), nhan["GEN"][k]) for k in tat)
for kk, v in sorted(cc.items()):
    print(f"      aac {int(kk[0])} aph {int(kk[1])} nhan {kk[2]}: {v}")

# ------------------------------------------------------------------ nhan noi bo, dung lai tu bang tho
tieu_de("C6. PHEP DO DOC LAP TREN COHORT NOI BO (nhan dung lai tu source_samples.csv)")
TU_VUNG = ["Azm", "Au", "A", "Cip", "Col", "Cot", "Cx", "C", "Fox", "Gen", "Kan", "Mer", "Nal", "Su", "S",
           "Tio", "T"]
TU_VUNG.sort(key=len, reverse=True)


def tach(x):
    if x.startswith("No "):
        return []
    out, i = [], 0
    while i < len(x):
        for v in TU_VUNG:
            if x.startswith(v, i):
                out.append(v); i += len(v)
                break
        else:
            raise ValueError(f"khong tach duoc {x!r} tai vi tri {i}")
    return out


samn2gca = {}
with open(ROOT / "data/gr1_gcn/SAMN2GCA.txt", newline="", encoding="utf-8") as fh:
    rd = csv.reader(fh, delimiter="\t"); next(rd)
    for a, b in rd:
        assert a not in samn2gca
        samn2gca[a] = b
NB_ROWS = {}
with open(ROOT / "data/gr1_gcn/source_samples.csv", newline="", encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        gid = samn2gca[r["NCBI Accession Number"]]
        assert gid not in NB_ROWS
        NB_ROWS[gid] = r
MI = mang["internal"]
NB = sorted(set(NB_ROWS) & set(MI))
print(f"bang noi bo {len(NB_ROWS)} dong | khop khoa voi ma tran ho: {len(NB)} (can 1167)")
assert len(NB) == 1167 == len(MI)
nhan_nb = {d: {} for d in THUOC}
dem_I = Counter()
for k in NB:
    r = NB_ROWS[k]
    tk = tach(r["Resistance Pattern"])
    for d in ("AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"):
        c_ = r[f"{d} Concl"]
        assert c_ in ("S", "I", "R"), c_
        if c_ == "R":
            nhan_nb[d][k] = 1
        elif c_ == "S":
            nhan_nb[d][k] = 0
        else:
            dem_I[d] += 1
    for d, t in (("CIP", "Cip"), ("NAL", "Nal"), ("GEN", "Gen")):
        nhan_nb[d][k] = int(t in tk)
print("o I bi bo o 7 thuoc co MIC:", dict(dem_I))
print("nhan noi bo theo thuoc:", {d: len(nhan_nb[d]) for d in THUOC})
print("khang noi bo theo thuoc:", {d: sum(nhan_nb[d].values()) for d in THUOC})
bang_nb, bo_nb, them_nb = do_dm(NB, nhan_nb, MI, GOC)
print("phep do noi bo de nghi bo:", bo_nb, "| them:", them_nb)
so(2, len(bo_nb) + len(them_nb), "so dong phep do noi bo de nghi")


def lay(bang, d, f):
    r = [x for x in bang if x["thuoc"] == d and x["ho"] == f]
    return r[0] if r else None


r = lay(bang_nb, "CIP", "qnr")
so((29, 1, "0.034"), (r["n_don"], r["R_don"], f"{r['p_don']:.3f}"), "qnr/CIP noi bo (n_don, R_don, p_don)")
r = lay(bang_nb, "GEN", "aph")
so((92, 0, "0.000"), (r["n_don"], r["R_don"], f"{r['p_don']:.3f}"), "aph/GEN noi bo (n_don, R_don, p_don)")
for (d, f), n_neu in ((("AXO", "blaHERA"), 1), (("CIP", "gyrA"), 6), (("GEN", "ant"), 3)):
    r = lay(bang_nb, d, f)
    so(n_neu, r["n_don"] if r else 0, f"{f}/{d} noi bo n_don")
    if r:
        print(f"        R_don {r['R_don']}, p_don {r['p_don']:.3f}, p_nen {r['p_nen']:.4f}")
trung = {(d, f, "bo") for d, f in bo_nb} | {(d, f, "them") for d, f in them_nb}
so(1, len(trung & bon), "so dong trung voi bon dong cua cohort ngoai (AL3 can >= 2)")

# ------------------------------------------------------------------ C7
tieu_de("C7. GIA CUA VIEC BO qnr KHOI CIP, VA DOI CHIEU 97 VOI 4")
SUA_Q = {d: list(v) for d, v in SUA.items()}
SUA_Q["CIP"].remove("qnr")
print("danh muc CIP: goc", GOC["CIP"], "| sua", SUA["CIP"], "| sua bo qnr", SUA_Q["CIP"])
for ten, keys, nh, mg, neu_ in (("cohort ngoai", NG, nhan, MX, (694, 1, 0, 4, 0, 0)),
                                ("cohort noi bo", NB, nhan_nb, MI, (1167, 6, 0, 29, 2, 1))):
    _, a = cham(keys, nh, mg, SUA)
    _, b = cham(keys, nh, mg, SUA_Q)
    _, g = cham(keys, nh, mg, GOC)
    so(neu_, (a["CIP"]["n"], a["CIP"]["R"], a["CIP"]["FN"], a["CIP"]["FP"], b["CIP"]["FN"], b["CIP"]["FP"]),
       f"{ten}: (o, khang, giu qnr FN, FP, bo qnr FN, FP)")
    print(f"        danh muc GOC tren cung o: FN {g['CIP']['FN']}, FP {g['CIP']['FP']}")
_, g = cham(NG, nhan, MX, GOC)
so(97, g["CIP"]["FP"], "bao nham CIP cohort ngoai duoi danh muc GOC (dot J)")
fp_goc = [k for k in NG if k in nhan["CIP"] and nhan["CIP"][k] == 0 and (MX[k] & set(GOC["CIP"]))]
to_hop = Counter("+".join(sorted(MX[k] & set(GOC["CIP"]))) for k in fp_goc)
print("  97 o bao nham cua danh muc goc, theo to hop ho duoc liet cho CIP:", dict(to_hop))
print("  -> 97 = 93 (chi mang gyrA; dong gyrA bi bo trong danh muc sua) + 4 (chi mang qnr). Bang 'giu qnr' cua AL"
      "\n     dung danh muc SUA lam moc, nen 4 chu khong phai 97.")
print("  bo qnr: bao nham bot di (4-0) + (29-1) = 32 o o hai cohort (tai lieu viet 33), doi lay 2 o bo sot")
print("  o khang CIP noi bo:")
for k in NB:
    if nhan_nb["CIP"][k]:
        r = NB_ROWS[k]
        print(f"     {r['Specimen ID']:12s} {r['Resistance Pattern']:28s} ho CIP trong ma tran: {sorted(MI[k] & set(GOC['CIP']))}"
              f" | giu qnr: {'bat' if MI[k] & set(SUA['CIP']) else 'SOT'} | bo qnr: {'bat' if MI[k] & set(SUA_Q['CIP']) else 'SOT'}")
fa_nb = [k for k in NB if not nhan_nb["CIP"][k] and (MI[k] & set(SUA["CIP"]))]
print("  29 o bao nham noi bo (giu qnr), theo to hop ho:", dict(Counter("+".join(sorted(MI[k] & set(GOC["CIP"]))) for k in fa_nb)))
print("  o bao nham con lai sau khi bo qnr:",
      [(NB_ROWS[k]["Specimen ID"], sorted(MI[k] & set(GOC["CIP"]))) for k in NB
       if not nhan_nb["CIP"][k] and (MI[k] & set(SUA_Q["CIP"]))])
print("\nXONG PHAN 1")
