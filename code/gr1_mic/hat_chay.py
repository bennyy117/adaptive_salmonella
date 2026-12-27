"""Dot HAT: mo rong dac trung (A: 30 ho P1a; B: P1a + 37 allele NDARO; B_w30: B nhung trong so mat do
tinh tren P1a; C: P1a + 7 cot danh muc allele theo thuoc) cho mo hinh MIC thu tu co kiem duyet.

Chot truoc o results/mic_dac_trung_mo_rong_20270223/PREREGISTRATION_HAT.md. KHONG doi sau khi chay.
"""
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import bo_du_doan_mic as BD                              # noqa: E402
import chay_hc as H                                      # noqa: E402
import chay_hi as I                                      # noqa: E402
import chay_ho as O                                      # noqa: E402
import conformal_trong_so as W                           # noqa: E402
import hag_chay as HC                                    # noqa: E402
import hah_kha_thi as HH                                 # noqa: E402
import hal_allele as HA                                  # noqa: E402
import hal_dem as HD                                     # noqa: E402

OUT = ROOT / "results/mic_dac_trung_mo_rong_20270223"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
HAL = ROOT / "results/mic_ghep_ngoai_20270222"


def dung_ma_tran(tr_ids):
    """Dung ba ma tran dac trung (A: 30 ho, B: 30 ho + 37 allele loc tren train, C: 30 ho + 7 danh muc)."""
    P1a = pd.read_csv(HAG / "hag_dac_trung_P1a.csv", dtype={"genome_id": str}).set_index("genome_id")
    alB = pd.read_csv(HAL / "hal_allele_bo_gen_B.csv", dtype={"genome_id": str}).set_index("genome_id")
    sp = pd.read_csv(HAG / "hag_sp_gene_ndaro.csv", dtype=str)
    sp["tok"] = HA.ky_hieu(sp)
    toks = sp[sp.tok.notna()][["genome_id", "tok"]].drop_duplicates()
    tr_set = set(tr_ids)
    tr_cnt = toks[toks.genome_id.isin(tr_set)].groupby("tok").genome_id.nunique()
    kept = sorted(tr_cnt[(tr_cnt >= 3) & (tr_cnt <= len(tr_set) - 3)].index.tolist())
    # build allele matrix aligned to P1a.index
    AL = pd.DataFrame(0, index=P1a.index, columns=[f"al_{k}" for k in kept], dtype=np.uint8)
    sub = toks[toks.tok.isin(kept) & toks.genome_id.isin(set(P1a.index))]
    for gid, tk in zip(sub.genome_id.values, sub.tok.values):
        AL.at[gid, f"al_{tk}"] = 1
    CAT7 = alB.reindex(P1a.index)[["AUG", "FOX", "CHL", "CIP", "NAL", "GEN", "FIS"]].fillna(0).astype(np.uint8)
    CAT7.columns = [f"cat_{c}" for c in CAT7.columns]

    FA = P1a.astype(float)
    FB = pd.concat([P1a, AL], axis=1).astype(float)
    FC = pd.concat([P1a, CAT7], axis=1).astype(float)
    return FA, FB, FC, kept, alB


def du_doan_bo(m, Xte, Xte_w=None, Xhc_w=None):
    """Tra (can_tren_idx, tap_2phia_bool_list, kish_ratio) dung dung BoDuDoanMIC."""
    P = m._xac_suat(Xte)
    if Xte_w is None:
        wc, wt = W.ti_so_mat_do(m.X_hc_, np.asarray(Xte, dtype=float))
    else:
        wc, wt = W.ti_so_mat_do(np.asarray(Xhc_w, dtype=float), np.asarray(Xte_w, dtype=float))
    kish = W.co_hieu_dung(wc) / len(wc) if len(wc) else np.nan
    q1 = np.array([W.nguong_co_trong_so(m.diem1_, wc, wt[i], m.alpha) for i in range(len(Xte))])
    q2 = np.array([W.nguong_co_trong_so(m.diem2_, wc, wt[i], m.alpha) for i in range(len(Xte))])
    U = np.array([O.can_tren(P[i:i + 1], q1[i])[0] for i in range(len(P))], dtype=int)
    tap = P >= (1.0 - q2[:, None])
    return U, tap, float(kish)


def fit_bo_w30(X_model, X_30, g, ab):
    """Khop BoDuDoanMIC tren X_model va luu X_hc_30 tuong ung dung cac chi so hieu chuan."""
    kind = HC.kieu(g.sign.values)
    khang = HH.nhan_khang(g.t.values, kind, H.CLSI[ab][1], "kiem_duyet").astype(int)
    m = BD.BoDuDoanMIC(alpha=HC.ALPHA, can_bang=True, cheo_dong=True, trong_so=True)
    m.fit(X_model, g.t.values, g.sign.values, g.serovar.values, khang=khang)
    # rebuild exact ihc indices used inside BoDuDoanMIC.fit to get matching X_hc_30
    cx = kind == 0
    dong = np.asarray(g.serovar.values, dtype=object)
    j = np.searchsorted(m.muc_, g.t.values)
    idx = []
    for d in sorted(set(dong)):
        ihc = np.flatnonzero((dong == d) & cx)
        ipt = np.flatnonzero(dong != d)
        if len(ihc) < m.toi_thieu_dong or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
            continue
        idx.append(ihc)
    assert len(idx) > 0, "expected cross-lineage calibration"
    ihc_all = np.concatenate(idx)
    assert len(ihc_all) == len(m.X_hc_)
    return m, X_30[ihc_all]


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    OUT.mkdir(parents=True, exist_ok=True)
    t_all = time.time()
    lab, _ = HC.huan_luyen(None)
    tr_ids = sorted(lab[lab.antibiotic.isin(HD.BAY)].genome_id.unique())
    FA, FB, FC, kept, alB = dung_ma_tran(tr_ids)
    pd.DataFrame({"allele": kept}).to_csv(OUT / "hat_37_allele.csv", index=False)
    print(f"Ma tran: A={FA.shape}, B={FB.shape}, C={FC.shape}", flush=True)

    # === 1. NGOAI COHORT (10 serovar moi + 3 doi chung) ===
    print("\n=== 1. CHAY NGOAI COHORT (HAL framework, 4 nhanh A, B, B_w30, C) ===", flush=True)
    M = HD.gan_nhan(HD.du_lieu_test())
    ext_rows, kish_rows = [], []
    for ab in HD.BAY:
        t0 = time.time()
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xtr_A = FA.loc[g.genome_id].values
        Xtr_B = FB.loc[g.genome_id].values
        Xtr_C = FC.loc[g.genome_id].values
        mA, _ = fit_bo_w30(Xtr_A, Xtr_A, g, ab)
        mB, Xhc_B30 = fit_bo_w30(Xtr_B, Xtr_A, g, ab)
        mC, _ = fit_bo_w30(Xtr_C, Xtr_A, g, ab)

        for (tap, s), d in M[M.antibiotic == ab].groupby(["tap", "nhom"], sort=False):
            Xte_A = FA.loc[d.genome_id].values
            Xte_B = FB.loc[d.genome_id].values
            Xte_C = FC.loc[d.genome_id].values
            kind = d.kind.values
            cx = kind == 0
            K = len(mA.muc_)
            jt = np.clip(np.searchsorted(mA.muc_, d.t.values, side="left"), 0, K - 1)

            out_d = dict(tap=tap, nhom=s, thuoc=ab, genome_id=d.genome_id.values,
                         t=d.t.values, sign=d.sign.values, kind=kind, khang=d.khang.values,
                         mang_allele=d.mang_allele.values, log2_S=d.log2_S.values)
            for name, mod, xte, xte_w, xhc_w in [
                ("A", mA, Xte_A, None, None),
                ("B", mB, Xte_B, None, None),
                ("B_w30", mB, Xte_B, Xte_A, Xhc_B30),
                ("C", mC, Xte_C, None, None),
            ]:
                # Note: for exact match with HAL on coverage (which passes Xte[cx] to tap_du_doan!),
                # compute U on all rows (matching m.can_tren(Xte)) and tap on cx rows (matching m.tap_du_doan(Xte[cx]))!
                U, _, kish_all = du_doan_bo(mod, xte, xte_w, xhc_w)
                p2 = np.full(len(d), np.nan)
                w2 = np.full(len(d), np.nan)
                if cx.sum():
                    _, t_cx, _ = du_doan_bo(mod, xte[cx],
                                            None if xte_w is None else xte_w[cx], xhc_w)
                    ii = np.arange(int(cx.sum()))
                    p2[cx] = t_cx[ii, jt[cx]]
                    w2[cx] = t_cx.sum(axis=1)
                mt = mod.muc_[U]
                ch = (mt <= d.log2_S.values).astype(int)
                gh = (ch & (d.mang_allele.values == 0)).astype(int)
                out_d[f"muc_tren_{name}"] = mt
                out_d[f"chac_{name}"] = ch
                out_d[f"ghep_{name}"] = gh
                out_d[f"phu_{name}"] = p2
                out_d[f"rong_{name}"] = w2
                kish_rows.append(dict(tap=tap, nhom=s, thuoc=ab, nhanh=name,
                                      n_te=len(d), kish_ratio=kish_all))
            ext_rows.append(pd.DataFrame(out_d))
        print(f"  [EXT] {ab[:28]:28s} ({time.time() - t0:.1f}s)", flush=True)
    EXT = pd.concat(ext_rows, ignore_index=True)
    EXT.to_csv(OUT / "hat_ngoai_theo_bo_gen.csv", index=False)
    pd.DataFrame(kish_rows).to_csv(OUT / "hat_kish.csv", index=False)
    print(f"da ghi hat_ngoai_theo_bo_gen.csv ({len(EXT)} dong)", flush=True)

    # === 2. COHORT LOSO (8 serovar, 7 thuoc, cung nguon NDARO cho A, B, B_w30, C) ===
    print("\n=== 2. CHAY COHORT LOSO (8 serovar, 7 thuoc, 4 nhanh A, B, B_w30, C) ===", flush=True)
    loso_rows = []
    for ab in HD.BAY:
        t0 = time.time()
        ma_ab = HA.MA[ab]
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        smax, rmin = H.CLSI[ab]
        log2_S = float(np.log2(smax))
        kind_all = HC.kieu(g.sign.values)
        khang_all = HH.nhan_khang(g.t.values, kind_all, rmin, "kiem_duyet").astype(int)
        mang_all = alB.loc[g.genome_id, ma_ab].values.astype(int)
        for cham in sorted(g.serovar.unique()):
            te_m = (g.serovar == cham).values
            tr_g = g[~te_m].reset_index(drop=True)
            te_g = g[te_m].reset_index(drop=True)
            if len(te_g) < 20 or len(tr_g) < 120:
                continue
            Xtr_A, Xte_A = FA.loc[tr_g.genome_id].values, FA.loc[te_g.genome_id].values
            Xtr_B, Xte_B = FB.loc[tr_g.genome_id].values, FB.loc[te_g.genome_id].values
            Xtr_C, Xte_C = FC.loc[tr_g.genome_id].values, FC.loc[te_g.genome_id].values
            mA, _ = fit_bo_w30(Xtr_A, Xtr_A, tr_g, ab)
            mB, Xhc_B30 = fit_bo_w30(Xtr_B, Xtr_A, tr_g, ab)
            mC, _ = fit_bo_w30(Xtr_C, Xtr_A, tr_g, ab)

            kind = kind_all[te_m]
            cx = kind == 0
            khang = khang_all[te_m]
            mang = mang_all[te_m]
            K = len(mA.muc_)
            jt = np.clip(np.searchsorted(mA.muc_, te_g.t.values, side="left"), 0, K - 1)
            out_d = dict(cham=cham, thuoc=ab, genome_id=te_g.genome_id.values,
                         t=te_g.t.values, sign=te_g.sign.values, kind=kind,
                         khang=khang, mang_allele=mang, log2_S=log2_S)
            for name, mod, xte, xte_w, xhc_w in [
                ("A", mA, Xte_A, None, None),
                ("B", mB, Xte_B, None, None),
                ("B_w30", mB, Xte_B, Xte_A, Xhc_B30),
                ("C", mC, Xte_C, None, None),
            ]:
                U, _, _ = du_doan_bo(mod, xte, xte_w, xhc_w)
                p2 = np.full(len(te_g), np.nan)
                w2 = np.full(len(te_g), np.nan)
                if cx.sum():
                    _, t_cx, _ = du_doan_bo(mod, xte[cx],
                                            None if xte_w is None else xte_w[cx], xhc_w)
                    ii = np.arange(int(cx.sum()))
                    p2[cx] = t_cx[ii, jt[cx]]
                    w2[cx] = t_cx.sum(axis=1)
                mt = mod.muc_[U]
                ch = (mt <= log2_S).astype(int)
                gh = (ch & (mang == 0)).astype(int)
                out_d[f"muc_tren_{name}"] = mt
                out_d[f"chac_{name}"] = ch
                out_d[f"ghep_{name}"] = gh
                out_d[f"phu_{name}"] = p2
                out_d[f"rong_{name}"] = w2
            loso_rows.append(pd.DataFrame(out_d))
        print(f"  [LOSO] {ab[:28]:28s} ({time.time() - t0:.1f}s)", flush=True)
    LOSO = pd.concat(loso_rows, ignore_index=True)
    LOSO.to_csv(OUT / "hat_loso_theo_bo_gen.csv", index=False)
    print(f"da ghi hat_loso_theo_bo_gen.csv ({len(LOSO)} dong)")
    print(f"\nXONG TOAN BO HAT trong {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
