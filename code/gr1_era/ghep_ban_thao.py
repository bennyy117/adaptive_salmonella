"""Ghep cac phan ban nhap thanh mot ban thao day du: results/ban_thao_q1/BAN_THAO_DAY_DU_EN.md (chay lai moi khi sua mot phan).

  /c/Python313/python.exe -P code/gr1_era/ghep_ban_thao.py
"""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
B = ROOT / "results/ban_thao_q1"


def than(f):
    """Bo dong tieu de cua tep va cac dong trich dan ghi chu o dau."""
    lines = (B / f).read_text(encoding="utf-8").split("\n")[1:]
    while lines and (lines[0].startswith(">") or not lines[0].strip()):
        lines.pop(0)
    return "\n".join(lines)


def muc(text, ten):
    i = text.index(f"## {ten}")
    m = re.search(r"\n## ", text[i + 3:])
    return text[i:(i + 3 + m.start()) if m else len(text)].rstrip() + "\n"


def ha_cap(text):
    return re.sub(r"(?m)^## ", "### ", text).strip() + "\n"


khung = (B / "KHUNG_BAN_THAO_EN.md").read_text(encoding="utf-8")
tieu_de = " ".join(khung.split("## Working title", 1)[1].split("\n## ", 1)[0].split())
tt, bl, pp, kq, hb = (than(f) for f in ("TOM_TAT_BAI_EN.md", "BAN_LUAN_EN.md", "PHUONG_PHAP_EN.md", "KET_QUA_EN.md", "HINH_BANG_EN.md"))
phan = [f"# {tieu_de}\n", "*Draft assembled from the section files in this folder; edit those, then rerun `code/gr1_era/ghep_ban_thao.py`.*\n",
        muc(tt, "Abstract"), muc(tt, "Importance"), muc(bl, "Introduction"),
        "## Methods\n\n" + ha_cap(pp), "## Results\n\n" + ha_cap(kq),
        muc(bl, "Discussion"), muc(bl, "Limitations"), muc(tt, "Data and code availability"), muc(bl, "References"),
        "## Figures and tables\n\n" + hb.strip() + "\n"]
out = "\n".join(phan)
(B / "BAN_THAO_DAY_DU_EN.md").write_text(out, encoding="utf-8", newline="\n")
print("viet BAN_THAO_DAY_DU_EN.md:", len(out.split()), "tu")
