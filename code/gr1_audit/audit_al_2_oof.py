"""Kiem toan dot AL, phan 2: 'ngoai mau' co that la ngoai mau khong.

  /c/Python313/python.exe code/gr1_audit/audit_al_2_oof.py > results/gr1_audit_20261208/al_2_oof_console.txt

(a) thu ro ri cua CHINH ham goc cat.audit(rows_keep=...): dao nhan / xoa nhan cua serovar bi cham
    roi xem danh muc cua lan ay co doi khong (day la cho DUY NHAT goi ham cua du an);
(b) bo gen trung: cung mot BioSample xuat hien duoi hai khoa; co cap nao nam o hai serovar khong;
(c) tinh lai C1 toi C5 sau khi gop cac ban trung thanh mot chung (isolate);
(d) do danh muc CHI bang o MIC do that, va chi bang o kieu_hinh: dong nao dua vao nguon nhan nao;
(e) luoi nguong va bootstrap theo chung: 95,4 phan tram va '7 hoac 8 tren 8' chac toi dau.
"""
import csv
import sys
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

import audit_al_lib as L
from audit_al_lib import (BON, GOC, MX, NG, SUA, SV, THO, THUOC, cham, do_dm, dong_khac, lay, loso,
                          nguon, nhan, sua_dm, sv, tieu_de)

L.utf8()
ROOT, OUT = L.ROOT, L.OUT

# ------------------------------------------------------------------ (a) thu ro ri cua ham goc
tieu_de("(a) THU RO RI CUA CHINH HAM GOC cat.audit(rows_keep=...)")
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K   # noqa: E402   (chi dung o muc nay)

Xk, Yk, svk = K.load_external()
print("cat.load_external:", Xk.shape, Yk.shape, "| khoa trung:", int(Xk.index.duplicated().sum()),
      "| serovar rong:", int(svk.isna().sum()))
# doi chieu du lieu cua ham goc voi du lieu toi tu doc
assert list(Xk.index) != [] and set(Xk.index) == set(NG)
lech_x = sum(1 for k in NG if frozenset(c for c in Xk.columns if Xk.at[k, c] > 0) != MX[k])
lech_y = 0
for d in THUOC:
    col = Yk[d]
    for k in NG:
        v = col.at[k]
        if (k in nhan[d]) != (not pd.isna(v)) or (k in nhan[d] and nhan[d][k] != int(v)):
            lech_y += 1
print(f"du lieu cua ham goc so voi du lieu tu doc: {lech_x} dong ma tran lech, {lech_y} o nhan lech")
rng = np.random.default_rng(20261208)
ok_all = True
for s_ in SV:
    tr = svk.index[svk != s_]
    te = svk.index[svk == s_]
    a0 = K.audit(Xk, Yk, K.CN.FAM_DRUG, rows_keep=tr)
    d0 = dong_khac(GOC, K.revise(a0, K.CN.FAM_DRUG))
    # bien the 1: xoa het nhan cua serovar bi cham; bien the 2: dao nhan; bien the 3: xao ma tran ho
    Y1 = Yk.copy(); Y1.loc[te] = np.nan
    Y2 = Yk.copy(); Y2.loc[te] = 1 - Y2.loc[te]
    X3 = Xk.copy(); X3.loc[te] = rng.integers(0, 2, size=(len(te), Xk.shape[1])).astype(np.uint8)
    out = []
    for ten, (Xv, Yv) in (("xoa nhan", (Xk, Y1)), ("dao nhan", (Xk, Y2)), ("xao ma tran", (X3, Yk))):
        a1 = K.audit(Xv, Yv, K.CN.FAM_DRUG, rows_keep=tr)
        same = a0.reset_index(drop=True).equals(a1.reset_index(drop=True))
        out.append(same)
    mine = L.LOSO_GOC[1][s_]
    ok = all(out) and d0 == mine
    ok_all &= ok
    print(f"  bo {s_:12s}: bang do khong doi khi xoa nhan / dao nhan / xao ma tran cua serovar bi cham: {out}"
          f" | dong cua ham goc == dong toi tu tinh: {d0 == mine}")
print("KET LUAN (a):", "ham goc KHONG dung mot dong nao cua serovar bi cham" if ok_all else "CO RO RI")
print("  cac thu KHONG doi theo lan bo serovar (chung cho ca 8 lan): danh muc goc, bon nguong N_MIN / P_SAI /")
print("  P_THIEU / P_NEN (chot truoc o PREREGISTRATION.md, truoc dot J), tu vung 30 ho, bang nhan. Khong co buoc")
print("  nao chon tham so tren serovar bi cham.")

# ------------------------------------------------------------------ (b) bo gen trung
tieu_de("(b) BO GEN TRUNG: MOT BioSample DUOI HAI KHOA")
bs = {k: THO["external"][k]["biosample"] for k in NG}
nhom = defaultdict(list)
for k in NG:
    nhom[bs[k]].append(k)
trung = {b: ks for b, ks in nhom.items() if len(ks) > 1}
print(f"cohort ngoai: {len(NG)} khoa, {len(nhom)} BioSample khac nhau; {len(trung)} BioSample xuat hien 2 lan "
      f"({sum(len(v) for v in trung.values())} khoa), co nhom tren 2: {sum(1 for v in trung.values() if len(v) > 2)}")
print("  cung ma lap rap (asm) trong moi cap:", sum(1 for ks in trung.values()
                                                    if len({THO['external'][k]['asm'] for k in ks}) == 1))
print("  cung dong ma tran ho trong moi cap:", sum(1 for ks in trung.values() if len({MX[k] for k in ks}) == 1))
khac_sv = {b: ks for b, ks in trung.items() if len({sv[k] for k in ks}) > 1}
print(f"  cap nam o HAI serovar khac nhau: {len(khac_sv)}")
for b, ks in khac_sv.items():
    for k in ks:
        print(f"     {b} {k:12s} serovar {sv[k]:10s} mlst {L.bang_meta[k]['mlst']} nam {L.bang_meta[k]['year']}"
              f" allele {THO['external'][k]['allele']}")
print("  cap trung theo serovar:", dict(Counter(sv[ks[0]] for ks in trung.values())))
o_doi = Counter(); o_khop = Counter(); nguon_cap = Counter()
for b, ks in trung.items():
    a, c = ks
    nguon_cap[" | ".join(sorted("/".join(sorted({nguon[d][k] for d in THUOC if k in nguon[d]})) for k in ks))] += 1
    for d in THUOC:
        if a in nhan[d] and c in nhan[d]:
            o_doi[d] += 1
            o_khop[d] += int(nhan[d][a] == nhan[d][c])
print(f"  o (bo gen x thuoc) bi dem hai lan: {sum(o_doi.values())} tren 16660; trong do hai ban cung nhan: {sum(o_khop.values())}")
print("  theo thuoc:", dict(o_doi))
print("  nguon nhan cua hai ban trong mot cap:", dict(nguon_cap))
# tap don cua bon dong: bao nhieu chung khac nhau
print("  tap don cua bon dong tinh theo CHUNG (BioSample) thay vi theo khoa:")
for d, f, k_ in sorted(BON):
    liet = set(GOC[d]); khac = liet - {f}
    ks = [k for k in NG if k in nhan[d] and f in MX[k] and not (MX[k] & khac)]
    print(f"     {f}/{d}: {len(ks)} khoa = {len({bs[k] for k in ks})} chung; khang {sum(nhan[d][k] for k in ks)} khoa"
          f" = {len({bs[k] for k in ks if nhan[d][k]})} chung")

# ------------------------------------------------------------------ (c) gop ban trung roi tinh lai
tieu_de("(c) TINH LAI C1 TOI C5 SAU KHI GOP BAN TRUNG THANH MOT CHUNG")
# serovar cua chung: neu hai ban lech serovar thi lay theo da so cua cung MLST trong meta
mlst_sv = defaultdict(Counter)
for k in NG:
    mlst_sv[L.bang_meta[k]["mlst"]][sv[k]] += 1
ISO = sorted(nhom)
sv_iso, mang_iso = {}, {}
nhan_iso = {d: {} for d in THUOC}
nguon_iso = {d: {} for d in THUOC}
xung_dot = []
for b in ISO:
    ks = nhom[b]
    svs = {sv[k] for k in ks}
    if len(svs) == 1:
        sv_iso[b] = svs.pop()
    else:
        m = L.bang_meta[ks[0]]["mlst"]
        sv_iso[b] = mlst_sv[m].most_common(1)[0][0]
        print(f"  chung {b}: hai ban ghi {sorted(svs)}; MLST {m} co {dict(mlst_sv[m])} -> xep vao {sv_iso[b]}")
    assert len({MX[k] for k in ks}) == 1
    mang_iso[b] = MX[ks[0]]
    for d in THUOC:
        vs = [(nhan[d][k], nguon[d][k]) for k in ks if k in nhan[d]]
        if not vs:
            continue
        ys = {v for v, _ in vs}
        if len(ys) > 1:
            xung_dot.append((b, d, vs))
            continue     # hai ban cai nhau: bo o nay
        nhan_iso[d][b] = ys.pop()
        nguon_iso[d][b] = "MIC" if any(s_ == "MIC" for _, s_ in vs) else "kieu_hinh"
print(f"  {len(ISO)} chung; o hai ban cai nhau (bo): {xung_dot}")
dm_i, dong_i, g_i, h_i = loso(ISO, nhan_iso, mang_iso, sv_iso)
_, _, g_im, h_im = loso(ISO, nhan_iso, mang_iso, sv_iso, loc_cham=lambda d, k: nguon_iso[d][k] == "MIC")
print("  dong trong mau:", sorted(dong_khac(GOC, dm_i)), "| == bon dong:", dong_khac(GOC, dm_i) == BON)
print("  so lan moi dong xuat hien:", {t: sum(1 for s_ in dong_i if t in dong_i[s_]) for t in sorted(BON)})
print("  dong moi:", sorted(set().union(*dong_i.values()) - dong_khac(GOC, dm_i)))
print(f"  theo CHUNG: {g_i['n_o']} o, {g_i['R']} khang | goc {g_i['sai_goc']} | bo serovar {g_i['sai_boS']} | trong mau {g_i['sai_tm']}"
      f" | lay lai {(g_i['sai_goc'] - g_i['sai_boS'])}/{(g_i['sai_goc'] - g_i['sai_tm'])}"
      f" = {100 * (g_i['sai_goc'] - g_i['sai_boS']) / (g_i['sai_goc'] - g_i['sai_tm']):.1f} phan tram")
print(f"     (theo KHOA nhu tai lieu: 16660 o, 2464 khang | 598 | 184 | 164 | 95,4)")
print(f"  theo CHUNG, FN/FP: goc {g_i['FN_goc']}/{g_i['FP_goc']} | bo serovar {g_i['FN_boS']}/{g_i['FP_boS']} | trong mau {g_i['FN_tm']}/{g_i['FP_tm']}")
print(f"  theo CHUNG, chi o MIC: {g_im['n_o']} o | goc {g_im['sai_goc']} | bo serovar {g_im['sai_boS']} | trong mau {g_im['sai_tm']}"
      f"   (theo khoa: 11092 o | 348 | 110 | 90)")
print("  serovar te hon goc (tong o sai):", [r["serovar"] for r in h_i if r["sai_boS"] > r["sai_goc"]],
      "| te hon ve bo sot:", [(r["serovar"], r["FN_goc"], r["FN_boS"]) for r in h_i if r["FN_boS"] > r["FN_goc"]])
liet = set(GOC["GEN"])
don = [b for b in ISO if b in nhan_iso["GEN"] and "ant" in mang_iso[b] and not (mang_iso[b] & liet)]
print("  ant mot minh, theo chung:", {s_: (sum(1 for b in don if sv_iso[b] == s_), sum(nhan_iso['GEN'][b] for b in don if sv_iso[b] == s_))
                                      for s_ in sorted({sv_iso[b] for b in don})})

# ------------------------------------------------------------------ (d) do theo nguon nhan
tieu_de("(d) DO DANH MUC BANG MOT NGUON NHAN: CHI MIC DO THAT, HOAC CHI kieu_hinh")
for ten, giu in (("chi o MIC", "MIC"), ("chi o kieu_hinh", "kieu_hinh")):
    nh = {d: {k: v for k, v in nhan[d].items() if nguon[d][k] == giu} for d in THUOC}
    b, bo, them = do_dm(NG, nh, MX, GOC)
    print(f"-- phep do {ten}: {sum(len(v) for v in nh.values())} o; de nghi bo {bo} | them {them}")
    for d, f, k_ in sorted(BON):
        r = lay(b, d, f)
        if r:
            print(f"     {k_:4s} {f:8s} {d}: n_don {r['n_don']:3d}, R_don {r['R_don']:3d}, p_don {r['p_don']:.3f}")
        else:
            print(f"     {k_:4s} {f:8s} {d}: khong co bo gen nao trong tap don co nhan nguon nay")
    dm_s, dong_s, g_s, h_s = loso(NG, nhan, MX, sv, nhan_do=nh, loc_cham=lambda d, k: nguon[d][k] == "MIC")
    print(f"     bo serovar, DO bang {ten}, CHAM tren o MIC: goc {g_s['sai_goc']} | bo serovar {g_s['sai_boS']} | trong mau {g_s['sai_tm']}"
          f" | so lan: {dict((t, sum(1 for s_ in dong_s if t in dong_s[s_])) for t in sorted(dong_khac(GOC, dm_s)))}"
          f" | dong moi: {sorted(set().union(*dong_s.values()) - dong_khac(GOC, dm_s))}")
print("  (CIP va AUG khong co o MIC nao, nen dong gyrA/CIP chi dua tren nhan kieu_hinh)")
print("  o CIP theo nguon:", dict(Counter(nguon["CIP"].values())), "| o AUG:", dict(Counter(nguon["AUG"].values())))

# ------------------------------------------------------------------ (e) luoi nguong
tieu_de("(e1) LUOI NGUONG: KET LUAN AL1 / AL4 / AL2 CO PHU THUOC NGUONG KHONG (nguong chot truoc: 10; 0,25; 0,75)")
print(f"  {'N_MIN':>5s} {'P_SAI':>5s} {'P_THIEU':>7s} | so dong trong mau | so lan cua bon dong goc (blaHERA,gyrA,ant,aph) | dong moi o lan nao do | goc/boS/tm | lay lai")
for n_min in (5, 10, 15, 20):
    for p_sai in (0.10, 0.25, 0.40):
        for p_thieu in (0.60, 0.75, 0.90):
            dm_t, dong_t, g_t, _ = loso(NG, nhan, MX, sv, n_min=n_min, p_sai=p_sai, p_thieu=p_thieu)
            dt = dong_khac(GOC, dm_t)
            dem = [sum(1 for s_ in dong_t if t in dong_t[s_]) for t in
                   (("AXO", "blaHERA", "bo"), ("CIP", "gyrA", "bo"), ("GEN", "ant", "them"), ("GEN", "aph", "bo"))]
            la = sorted(set().union(*dong_t.values()) - dt)
            den = g_t["sai_goc"] - g_t["sai_tm"]
            ty = (g_t["sai_goc"] - g_t["sai_boS"]) / den if den else float("nan")
            danh_dau = "  <- chot truoc" if (n_min, p_sai, p_thieu) == (10, 0.25, 0.75) else ""
            them_dong = sorted(dt - BON)
            print(f"  {n_min:5d} {p_sai:5.2f} {p_thieu:7.2f} | {len(dt)} {('+' + str(them_dong)) if them_dong else '':40s} | {dem} | {la} | "
                  f"{g_t['sai_goc']}/{g_t['sai_boS']}/{g_t['sai_tm']} | {100 * ty:.1f}{danh_dau}")

# ------------------------------------------------------------------ (e2) bootstrap theo chung
tieu_de("(e2) BOOTSTRAP THEO CHUNG (BioSample), TRONG TUNG SEROVAR, 2000 LAN, HAT 20261208")
# ban numpy cua phep do / cham (cai dat thu hai, doi chieu voi ban tap hop truoc khi dung)
F = len(L.HO); D = len(THUOC)
Xa = np.array([[f in MX[k] for f in L.HO] for k in NG], dtype=np.int16)
Ya = np.full((len(NG), D), np.nan)
for j, d in enumerate(THUOC):
    for i, k in enumerate(NG):
        if k in nhan[d]:
            Ya[i, j] = nhan[d][k]
C0 = np.array([[f in GOC[d] for f in L.HO] for d in THUOC], dtype=bool)
sv_code = np.array([SV.index(sv[k]) for k in NG])


def do_np(X, Y, C):
    bo = np.zeros_like(C); them = np.zeros_like(C)
    for j in range(D):
        lab = ~np.isnan(Y[:, j])
        if not lab.any():
            continue
        Xd = X[lab]; y = Y[lab, j] == 1
        Lm = C[j]
        cnt = Xd[:, Lm].sum(1)
        other = cnt[:, None] - Xd * Lm[None, :]
        solo = (Xd > 0) & (other == 0)
        n = solo.sum(0); r = (solo & y[:, None]).sum(0)
        nen = cnt == 0
        p_nen = y[nen].mean() if nen.any() else np.nan
        p = r / np.maximum(n, 1)
        bo[j] = Lm & (n >= L.N_MIN) & (p <= L.P_SAI)
        them[j] = (~Lm) & (n >= L.N_MIN) & (p >= L.P_THIEU) & (p_nen < L.P_NEN)
    return bo, them


def cham_np(X, Y, C):
    fn = fp = 0
    for j in range(D):
        lab = ~np.isnan(Y[:, j])
        g = (X[lab][:, C[j]].sum(1) > 0)
        y = Y[lab, j] == 1
        fn += int((y & ~g).sum()); fp += int((~y & g).sum())
    return fn, fp


def loso_np(X, Y, code):
    bo, them = do_np(X, Y, C0)
    Ctm = (C0 & ~bo) | them
    dong_tm = set(map(tuple, np.argwhere(bo))) | {(a, b, 1) for a, b in np.argwhere(them)}
    res = dict(goc=[0, 0], boS=[0, 0], tm=[0, 0])
    lan = Counter(); la = set(); xau = 0
    for s_ in range(len(SV)):
        te = code == s_
        bo_s, them_s = do_np(X[~te], Y[~te], C0)
        Cs = (C0 & ~bo_s) | them_s
        ds = set(map(tuple, np.argwhere(bo_s))) | {(a, b, 1) for a, b in np.argwhere(them_s)}
        for t in ds:
            lan[t] += 1
        la |= ds - dong_tm
        sc = {}
        for ten, Cc in (("goc", C0), ("boS", Cs), ("tm", Ctm)):
            fn, fp = cham_np(X[te], Y[te], Cc)
            res[ten][0] += fn; res[ten][1] += fp
            sc[ten] = fn + fp
        xau += int(sc["boS"] > sc["goc"])
    return dong_tm, lan, la, res, xau


def ma(t):
    """(thuoc, ho, kieu) -> ma chi so cua ban numpy."""
    d, f, k = t
    return (THUOC.index(d), L.HO.index(f)) if k == "bo" else (THUOC.index(d), L.HO.index(f), 1)


dong_tm, lan, la, res, xau = loso_np(Xa, Ya, sv_code)
assert dong_tm == {ma(t) for t in BON}, dong_tm
assert (sum(res["goc"]), sum(res["boS"]), sum(res["tm"])) == (598, 184, 164), res
assert [lan[ma(t)] for t in sorted(BON)] == [8, 8, 7, 8] and not la and xau == 0
print("ban numpy khop ban tap hop tren du lieu that: 598 / 184 / 164, so lan [8, 8, 7, 8], khong dong moi")

# chi so cum: moi BioSample la mot cum; cap nam o hai serovar thi tach thanh hai cum
cum = defaultdict(list)
for i, k in enumerate(NG):
    cum[(bs[k], sv[k])].append(i)
cum_theo_sv = defaultdict(list)
for (b, s_), idx in cum.items():
    cum_theo_sv[s_].append(np.array(idx))
rng = np.random.default_rng(20261208)
B = 2000
ghi = []
for it in range(B):
    idx = []
    for s_ in SV:
        cs = cum_theo_sv[s_]
        pick = rng.integers(0, len(cs), size=len(cs))
        idx.extend(cs[p] for p in pick)
    idx = np.concatenate(idx)
    dong_tm, lan, la, res, xau = loso_np(Xa[idx], Ya[idx], sv_code[idx])
    goc, bos, tm = sum(res["goc"]), sum(res["boS"]), sum(res["tm"])
    r = dict(it=it, n_dong_tm=len(dong_tm), dung_bon_dong=int(dong_tm == {ma(t) for t in BON}),
             sai_goc=goc, sai_boS=bos, sai_tm=tm, FN_goc=res["goc"][0], FN_boS=res["boS"][0], FN_tm=res["tm"][0],
             lay_lai=(goc - bos) / (goc - tm) if goc != tm else np.nan, n_dong_la=len(la), n_sv_xau=xau,
             dong_ngoai_bon="; ".join(sorted(f"{THUOC[t[0]]}/{L.HO[t[1]]}/{'them' if len(t) == 3 else 'bo'}"
                                             for t in (dong_tm | la) - {ma(x) for x in BON})))
    for t in sorted(BON):
        r[f"lan_{t[1]}_{t[0]}"] = lan[ma(t)]
    ghi.append(r)
bt = pd.DataFrame(ghi)
bt.to_csv(OUT / "al_2_bootstrap.csv", index=False)
q = bt.lay_lai.quantile([0.025, 0.5, 0.975])
print(f"phan lay lai (diem: 95,4): trung vi {100 * q[0.5]:.1f}, khoang 95 phan tram [{100 * q[0.025]:.1f}; {100 * q[0.975]:.1f}]"
      f" | ti le lan lay lai >= 70 phan tram (AL2): {100 * (bt.lay_lai >= 0.70).mean():.1f}")
print(f"o sai, khoang 95 phan tram: goc [{bt.sai_goc.quantile(.025):.0f}; {bt.sai_goc.quantile(.975):.0f}] | "
      f"bo serovar [{bt.sai_boS.quantile(.025):.0f}; {bt.sai_boS.quantile(.975):.0f}] | "
      f"trong mau [{bt.sai_tm.quantile(.025):.0f}; {bt.sai_tm.quantile(.975):.0f}]")
print(f"bo sot ngoai mau tru bo sot goc: trung vi {(bt.FN_boS - bt.FN_goc).median():+.0f}, khoang 95 phan tram "
      f"[{(bt.FN_boS - bt.FN_goc).quantile(.025):+.0f}; {(bt.FN_boS - bt.FN_goc).quantile(.975):+.0f}]"
      f" | ti le lan bo sot ngoai mau > goc: {100 * (bt.FN_boS > bt.FN_goc).mean():.1f}")
print(f"ti le lan phep do trong mau ra DUNG bon dong: {100 * bt.dung_bon_dong.mean():.1f}")
for t in sorted(BON):
    c = bt[f"lan_{t[1]}_{t[0]}"]
    print(f"   {t[2]:4s} {t[1]:8s} {t[0]}: so lan trung binh {c.mean():.2f} tren 8 | ti le lan >= 6: {100 * (c >= 6).mean():.1f}"
          f" | phan bo {dict(sorted(Counter(c).items()))}")
al1 = np.all([bt[f"lan_{t[1]}_{t[0]}"] >= 6 for t in BON], axis=0)
print(f"AL1 (moi dong >= 6 tren 8) dat o {100 * al1.mean():.1f} phan tram so lan bootstrap")
print(f"AL4 (khong dong moi so voi phep do trong mau cua chinh lan ay) dat o {100 * (bt.n_dong_la == 0).mean():.1f} phan tram")
print(f"AL5 (khong serovar nao te hon goc) dat o {100 * (bt.n_sv_xau == 0).mean():.1f} phan tram")
print("cac dong ngoai bon dong tung xuat hien (trong mau hoac o mot lan bo serovar):")
cc = Counter()
for s_ in bt.dong_ngoai_bon:
    for x in filter(None, s_.split("; ")):
        cc[x] += 1
for x, v in cc.most_common(12):
    print(f"   {x}: {v} lan tren {B} ({100 * v / B:.1f} phan tram)")
print("\nXONG PHAN 2")
