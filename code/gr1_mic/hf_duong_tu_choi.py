"""Dot HF: duong rui ro theo do phu, va cham sau du doan HF1 toi HF7.

Doc do tin da luu o hf_do_tin.csv, khong khop lai mo hinh nao.

  /c/Python313/python.exe code/gr1_mic/hf_duong_tu_choi.py --out results/mic_tu_choi_20270125
"""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
MUC = [1.0, 0.9, 0.8, 0.7, 0.6, 0.5]
N_SAI_MIN = 30        # quy tac rong, chot truoc


def thu_tu(df, cach, rng):
    """Tra chi so sap theo do tin GIAM DAN: phan tu dau la cho mo hinh tin nhat."""
    n = len(df)
    if cach == "C1":
        k = -df.p_max.to_numpy()
    elif cach == "C2":
        k = df.entropy.to_numpy()
    elif cach == "C3":
        k = df.be_rong_80.to_numpy()
    elif cach == "G":
        k = df.so_ho_gene.to_numpy()
    elif cach == "N":
        k = df.ho_so_chua_thay.to_numpy().astype(float)
    elif cach == "R":
        return rng.permutation(n)
    else:
        raise ValueError(cach)
    # pha the bang mot it nhieu, de khong bi thien vi theo thu tu dong
    return np.lexsort((rng.random(n), k))


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    D = pd.read_csv(out / "hf_do_tin.csv", dtype={"key": str})
    D["sai"] = (np.abs(np.round(D.M2_ky_vong) - D.t) > 1)
    tong = D.groupby("thuoc").sai.agg(["sum", "size"])
    du = sorted(tong.index[tong["sum"] >= N_SAI_MIN])
    print(f"thuoc dat quy tac rong (tu {N_SAI_MIN} o sai): {len(du)} / {len(tong)}")
    print(f"  dat: {du}")
    print(f"  loai: {sorted(set(tong.index) - set(du))}")

    rng = np.random.default_rng(42)
    rows = []
    for ab, g in D.groupby("thuoc"):
        sai = g.sai.to_numpy()
        for cach in ["C1", "C2", "C3", "R", "G", "N"]:
            # trung binh 20 lan voi cach co pha the ngau nhien
            lan = 20 if cach in ("R", "N", "G") else 5
            acc = {m: [] for m in MUC}
            for _ in range(lan):
                o = thu_tu(g, cach, rng)
                s = sai[o]
                for m in MUC:
                    k = max(1, int(round(m * len(s))))
                    acc[m].append(float(s[:k].mean()))
            for m in MUC:
                rows.append(dict(thuoc=ab, cach=cach, do_phu=m, ty_le_sai=float(np.mean(acc[m])),
                                 n=len(g), n_sai=int(sai.sum()), du_don_vi=ab in du))
    R = pd.DataFrame(rows)
    R.to_csv(out / "hf_duong.csv", index=False)

    P = R[R.du_don_vi].pivot_table(index=["thuoc", "do_phu"], columns="cach", values="ty_le_sai")
    print("\n=== TY LE SAI THEO DO PHU, 9 thuoc du don vi ===")
    print(P.round(4).to_string())

    print("\n=== CHAM DU DOAN ===")
    g80 = R[(R.do_phu == 0.8) & R.du_don_vi].pivot(index="thuoc", columns="cach", values="ty_le_sai")
    g100 = R[(R.do_phu == 1.0) & R.du_don_vi].pivot(index="thuoc", columns="cach", values="ty_le_sai")
    h1 = int((g80.C1 < g80.R).sum())
    print(f"HF1 C1 tot hon R o do phu 80: {h1} / {len(g80)} -> {'DAT' if h1 >= 7 else 'TRUOT'} (can 7)")
    sp = float(max(abs(g80.C1 - g80.C2).mean(), abs(g80.C1 - g80.C3).mean(), abs(g80.C2 - g80.C3).mean()))
    print(f"HF2 ba cach doc chenh nhau trung binh lon nhat {sp:.4f} -> {'DAT' if sp < 0.01 else 'TRUOT'} (can duoi 0,01)")
    h3 = int((g80.N < g80.R).sum())
    print(f"HF3 N tot hon R o do phu 80: {h3} / {len(g80)} -> {'DAT' if h3 >= 5 else 'TRUOT'} (can 5)")
    cat = 1 - (g80.C1 / g100.C1)
    print(f"HF4 muc cat tuong doi cua C1 o do phu 80, trung binh {cat.mean():.4f} -> "
          f"{'DAT' if cat.mean() >= 0.30 else 'TRUOT'} (can 0,30)")
    print(f"     tung thuoc: {cat.round(3).to_dict()}")
    r5 = float(np.corrcoef(g100.C1, cat)[0, 1])
    print(f"HF5 tuong quan giua ty le sai ban dau va muc cat: r = {r5:.3f} -> "
          f"{'DAT' if r5 >= 0.5 else 'TRUOT'} (can 0,5)")
    # HF6: o bi tu choi co giau ho so chua thay khong
    ors = []
    for ab, g in D[D.thuoc.isin(du)].groupby("thuoc"):
        o = thu_tu(g, "C1", np.random.default_rng(7))
        k = int(round(0.8 * len(g)))
        giu = g.iloc[o[:k]]; bo = g.iloc[o[k:]]
        a = int(bo.ho_so_chua_thay.sum()); b = int((~bo.ho_so_chua_thay).sum())
        c = int(giu.ho_so_chua_thay.sum()); e = int((~giu.ho_so_chua_thay).sum())
        orr = (a * e) / max(b * c, 1e-9) if c else np.nan
        ors.append(orr)
    med = float(np.nanmedian(ors))
    print(f"HF6 ty so chenh ho so chua thay, trung vi qua 9 thuoc: {med:.2f} -> "
          f"{'DAT' if med >= 2 else 'TRUOT'} (can 2)")
    g50 = R[(R.do_phu == 0.5) & R.du_don_vi].pivot(index="thuoc", columns="cach", values="ty_le_sai")
    h7 = int((g50.C1 < 0.005).sum())
    print(f"HF7 so thuoc dat ty le sai duoi 0,005 o do phu 50: {h7} -> "
          f"{'DAT' if h7 == 0 else 'TRUOT'} (can 0)")
    print(f"     ty le sai o do phu 50: {g50.C1.round(4).to_dict()}")
    print("\nda ghi", out / "hf_duong.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_tu_choi_20270125")
    main(ap.parse_args())
