"""Dot FU: tinh ho so k-mer nhiem sac the LT2 cho MOI bo gen ngoai (2.518), bo qua bo gen da co ho so tu dot FT. Chi luu ho so.

  /c/Python313/python.exe -P code/gr1_era/fu_ho_so_tat_ca.py
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K  # noqa: E402
import ft_ho_so as F  # noqa: E402  (nap mau k-mer va ham mot(); chay phan chinh cua ft_ho_so chi khi goi truc tiep)

K.utf8()
Xe, Ye, _ = K.load_external()
keys = [str(k) for k in Ye.index]
OUT = ROOT / "results/lech_ban_ghi_20261228"
log = open(OUT / "fu_ho_so_log.txt", "a", encoding="utf-8")
with ThreadPoolExecutor(max_workers=4) as ex:
    for bg, kq in ex.map(F.mot, keys):
        log.write(f"{bg}\t{kq}\n"); log.flush()
log.write("XONG\n"); log.close()
print("ho so hien co:", len(list(F.HS.glob("*.npz"))), "tren", len(keys))
