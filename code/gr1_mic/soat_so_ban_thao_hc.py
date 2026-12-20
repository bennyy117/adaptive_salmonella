"""Soat xuat xu moi con so trong ban thao tieng Anh cua dot HC, HD, HE.

Dung lai dung cach cua code/gr1_audit/soat_so_ban_thao.py, chi doi tep dich va tap nguon. Moi so trong
chinh van phai tim duoc trong mot tep ket qua hoac console may viet; tep nay liet ke nhung so KHONG
truy duoc, tuc nhung cho bai dang dua vao chu chu khong dua vao tep.

  /c/Python313/python.exe code/gr1_mic/soat_so_ban_thao_hc.py
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "results/mic_kiem_duyet_20270124"
BAI = D / "BAN_THAO_EN.md"
sys.stdout.reconfigure(encoding="utf-8")

D2 = ROOT / "results/mic_tu_choi_20270125"      # dot HF, co so lieu bien do theo fold ma ban thao trich
NGUON = sorted(D.glob("*.csv")) + sorted(D.glob("*console*.txt")) + sorted(D.glob("*.md")) \
    + sorted(D2.glob("*.csv")) + sorted(D2.glob("*console*.txt")) + sorted(D2.glob("*.md")) \
    + sorted(ROOT.glob("code/gr1_mic/*.py")) + [ROOT / "results/du_doan_tat_ca.csv"]
NGUON = [p for p in NGUON if p.exists() and p != BAI]

NUM = re.compile(r"(?<![\w.,/-])\d{1,3}(?:,\d{3})+(?:\.\d+)?|(?<![\w.,/-])\d+(?:\.\d+)?")
NUM_NGUON = re.compile(r"(?<![\w.,-])\d{1,3}(?:,\d{3})+(?:\.\d+)?|(?<![\w.,-])\d+(?:\.\d+)?")
BO_QUA = re.compile(r"(PRJNA|SRR|ERR|SAMN|GCA_|doi:|PMID:|10\.\d{4}|ISO |CLSI)")
NAM = {str(y) for y in range(1940, 2031)}


def kho_so():
    kho = set()
    for p in NGUON:
        try:
            t = p.read_text(encoding="utf-8", errors="replace").replace("_", "")
        except OSError:
            continue
        # NUM_NGUON tu choi so dung ngay sau dau phay (de khong cat doi so co dau phay hang nghin),
        # ma trong mot tep CSV thi MOI gia tri deu dung sau dau phay. Nen quet hai lan: ban goc, va
        # ban da doi dau phay thanh dau cach. Lan dau em quen, va chinh bo kiem nay bao sai.
        t = t + "\n" + t.replace(",", " ")
        for m in NUM_NGUON.finditer(t):
            s = m.group(0).replace(",", "")
            kho.add(s)
            try:
                f = float(s)
            except ValueError:
                continue
            for nd in range(0, 7):
                kho.add(f"{round(f, nd):.{nd}f}" if nd else f"{round(f):d}")
            for v in (f * 100, f / 100):
                for nd in (0, 1, 2, 3, 4):
                    kho.add(f"{v:.{nd}f}" if nd else f"{round(v):d}")
    return kho


def chinh_van():
    t = BAI.read_text(encoding="utf-8")
    giu = []
    for dong in t.split("\n"):
        if "`results/" in dong or "`code/" in dong:
            continue
        giu.append(dong)
    return "\n".join(giu)


def main():
    kho = kho_so()
    t = chinh_van()
    tong, mat = 0, []
    for dong in t.split("\n"):
        if BO_QUA.search(dong):
            continue
        for m in NUM.finditer(dong):
            s = m.group(0).replace(",", "")
            if s in NAM or len(s) <= 1:
                continue
            tong += 1
            if s not in kho:
                mat.append((s, dong.strip()[:110]))
    print(f"tep nguon: {len(NGUON)} | con so trong chinh van: {tong} | khong truy duoc: {len(mat)} "
          f"({len(mat)/max(tong,1)*100:.1f} phan tram)")
    if mat:
        print("\nnhung so KHONG truy duoc ve tep nguon:")
        for s, d in mat:
            print(f"  {s:>10s}  |  {d}")
    else:
        print("\nmoi con so trong chinh van deu truy duoc ve mot tep ket qua hoac console.")


if __name__ == "__main__":
    main()
