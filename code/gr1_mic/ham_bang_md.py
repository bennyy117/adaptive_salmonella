"""Dot HAM: in bang cu doi moi (ham_cu_moi.csv) thanh bang markdown cho SUMMARY_VI.md.

Bang trong ban tom tat DUOC SINH TU tep CSV, khong go tay, de verify_ham.py doi chieu tung dong.
Chi in cac dong ban thao co trich (cot ban_thao_in khac rong) cong vai dong dem va dong moi.

  /c/Python313/python.exe code/gr1_mic/ham_bang_md.py > results/mic_nhan_dung_20270222/bang_cu_moi.md
"""
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_nhan_dung_20270222"

THEM = {"HO.2 pho bien sulfisoxazole", "HO.2 bo sot sulfisoxazole", "HO.3 ca khang tren tap o",
        "HO.3 so thuoc co bo sot", "HS.0 so thuoc trong tap du", "HY.0 so thuoc tap B",
        "HS.3 Hinh 2 bo sot A", "HS.3 Hinh 2 dam quyet A", "HS.3 Hinh 2 bo sot E",
        "HS.3 Hinh 2 dam quyet E", "H5.1 Hinh 5A Pearson r (tron nhan)",
        "H5.1 Hinh 5A Spearman rho (tron nhan)", "HY.5 LOP len bo sot", "HY.5 DONG cheo len bo sot"}


def vi(x):
    return str(x).replace(".", ",") if isinstance(x, str) and x else ""


def ly_do(k, r):
    """Vi sao con so dich chuyen (hoac khong). Viet sau khi doc ket qua, theo quy tac D5."""
    if r.dich_chuyen == "moi":
        return "sulfisoxazole nay có ca kháng"
    if k.startswith("HO.1") or k in ("HY.1 do phu 00", "HY.1 do phu 10", "HY.4 so muc 00",
                                     "HY.4 so muc 10", "HY.7 ti so be rong 10"):
        return "không dùng nhãn"
    if r.dich_chuyen == "khong doi":
        if any(a in k for a in ("nalidixic", "chloramphenicol", "amoxicillin", "gentamicin")):
            return "nhãn thuốc này không đổi"
        return "đổi nhỏ hơn độ chính xác in"
    if k == "HO.2 pho bien cefoxitin":
        return "10 ca '> 16' thành kháng"
    if k == "HO.2 bo sot cefoxitin":
        return "thêm 9 ca kháng ở ô đủ 5 ca, không ca nào bị gọi chắc nhạy"
    if "ca khang" in k or "so thuoc" in k:
        return "sulfisoxazole thêm 227 ca kháng, cefoxitin thêm 10"
    if k.startswith("HY.1") or k.startswith("HY.4") or k in ("HY.7 ti so be rong 01",
                                                             "HY.5 DONG len do phu",
                                                             "HY.5 LOP cheo len do phu"):
        return "trọng số lớp thật ở sulfisoxazole (trước là 0,5 đều)"
    if k in ("HY.7 gia 10", "HY.7 ti so gia 10 / 01"):
        return "gộp chéo dòng lấy 0,0358 lời gọi sulfisoxazole, chỉ tránh 0,0045 bỏ sót"
    if k.startswith("H5.1"):
        return "điểm gộp chéo dòng đổi giá (0,237 lên 0,275); hai điểm của đợt khác giữ nhãn cũ"
    if k in ("HS.2 ti le chac A", "HS.2 ti le chac B", "HS.2 ti le chac C", "HS.3 Hinh 2 dam quyet A",
             "HS.3 Hinh 2 dam quyet B"):
        return "pha loãng: sulfisoxazole vào với tỉ lệ chắc 0,8523"
    if k.startswith("HS.2") or k.startswith("HS.3 Hinh 2 dam"):
        return "chốt chặn nay bật ở sulfisoxazole (0,8523 xuống 0,7960) và lấy thêm lời gọi cefoxitin (0,8872 xuống 0,8162)"
    return "pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    CM = pd.read_csv(OUT / "ham_cu_moi.csv", dtype={"in_cu": str, "in_moi": str, "ban_thao_in": str})
    CM = CM.fillna({"in_cu": "", "in_moi": "", "ban_thao_in": ""})
    print("| mã | con số | cũ | đúng | dịch chuyển | vì sao |")
    print("|---|---|---|---|---|---|")
    for r in CM.itertuples():
        k = f"{r.ma} {r.con_so}"
        if not r.ban_thao_in and k not in THEM:
            continue
        print(f"| {r.ma} | {r.con_so} | {vi(r.in_cu)} | {vi(r.in_moi)} | {r.dich_chuyen} | {ly_do(k, r)} |")


if __name__ == "__main__":
    main()
