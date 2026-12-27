"""Ghep cac tep roi thanh MOT ban nop, dung thu tu tap chi quen dung.

  /c/Python313/python.exe code/gr1_mic/ghep_ban_nop.py

KHONG viet lai noi dung. Chi cat phan than cua tung tep roi noi lai, nen moi sua o tep goc deu
tu dong chay vao day khi chay lai.
"""
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "results/ban_thao_2_mic"
OUT = D / "BAN_NOP_GHEP_EN.md"


def doc(ten):
    return (D / ten).read_text(encoding="utf-8")


def than(s, tu, den=None):
    """Lay phan giua hai tieu de muc, bo dong tieu de."""
    i = s.index(tu)
    i = s.index("\n", i) + 1
    k = s.index(den, i) if den else len(s)
    return s[i:k].strip("\n")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    tt = doc("TOM_TAT_BAI_EN.md")
    bl = doc("BAN_LUAN_EN.md")
    kq = doc("KET_QUA_GON_EN.md")
    pp = doc("PHUONG_PHAP_EN.md")
    hb = doc("HINH_BANG_EN.md")

    tieu_de = than(tt, "## Title", "## Abstract").strip()
    tom_tat = than(tt, "## Abstract", "## Importance").strip()
    quan_trong = than(tt, "## Importance paragraph", "## Data statement").strip()
    du_lieu = than(tt, "## Data statement").strip()
    mo_dau = than(bl, "## Introduction", "## Discussion").strip()
    ban_luan = than(bl, "## Discussion", "## Limitations").strip()
    gioi_han = than(bl, "## Limitations").strip()
    # Ket qua: bo hai dong ghi chu dau tep
    def ha(x):
        """Ha tieu de con tu ## xuong ### de thu bac dung khi ghep vao mot muc ##."""
        return "\n".join(("#" + ln) if ln.startswith("## ") else ln for ln in x.split("\n"))
    kq_than = ha(kq[kq.index("## 1. "):].strip())
    pp_than = ha(pp[pp.index("## Cohort"):].strip())
    hb_than = ha(hb[hb.index("## Table 1"):].strip())

    phan = [
        f"# {tieu_de}\n",
        "<!-- Ban ghep tu dong tu cac tep roi trong results/ban_thao_2_mic/. KHONG sua truc tiep"
        " o day; sua o tep goc roi chay lai code/gr1_mic/ghep_ban_nop.py. Xoa dong nay truoc khi"
        " nop. -->\n",
        "## Abstract\n\n" + tom_tat,
        "## Importance\n\n" + quan_trong,
        "## Introduction\n\n" + mo_dau,
        "## Results\n\n" + kq_than,
        "## Discussion\n\n" + ban_luan,
        "## Limitations\n\n" + gioi_han,
        "## Materials and Methods\n\n" + pp_than,
        "## Data availability\n\n" + du_lieu,
        "## Figure and table legends\n\n" + hb_than,
    ]
    s = "\n\n".join(phan) + "\n"
    OUT.write_text(s, encoding="utf-8", newline="\n")
    # dem chu cua phan thuong bi tap chi dem
    dem = len((tom_tat + " " + mo_dau + " " + kq_than + " " + ban_luan + " "
               + gioi_han).split())
    print(f"da ghi {OUT}")
    print(f"  tong {len(s.split())} chu; phan thuong bi dem (tom tat, mo dau, ket qua, ban luan, "
          f"gioi han) {dem} chu")
    for ten, n in [("tom tat", len(tom_tat.split())), ("tam quan trong", len(quan_trong.split())),
                   ("mo dau", len(mo_dau.split())), ("ket qua", len(kq_than.split())),
                   ("ban luan", len(ban_luan.split())), ("gioi han", len(gioi_han.split())),
                   ("phuong phap", len(pp_than.split())), ("chu thich", len(hb_than.split()))]:
        print(f"    {ten:16s} {n:5d}")
    thieu = [x for x in ["Figure 1", "Figure 2", "Figure 3", "Figure 4", "Figure 5", "Figure 6",
                         "Figure 7", "Figure 8", "Table 1", "Table 2", "Table 3"] if x not in s]
    print(f"  hinh va bang khong duoc nhac den trong ban ghep: {thieu or 'khong thieu cai nao'}")


if __name__ == "__main__":
    main()
