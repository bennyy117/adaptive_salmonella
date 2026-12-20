"""Soat moi con so trong ban thao nop: con so nao truy duoc ve mot console may viet, con so nao khong.

Bai tu noi "an independent script recomputed most reported numbers". Tep nay do chu "most" ay thanh con so, va quan
trong hon, liet ke nhung con so KHONG truy duoc, de em biet chinh xac chо nao bai dang dua vao chu khong dua vao tep.

Cach lam giong soat_so_deck.py: moi so trong chinh van duoc tim trong tap nguon (moi part_*_console.txt, verify_console
moi nhat, cac tep .csv cua vong, va mot vai tep ghi). So khop neu xuat hien y nguyen, hoac khop sau khi bo dau phay
hang nghin, hoac khop mot gia tri trong nguon lam tron toi cung so chu so thap phan.

  C:\\Python313\\python.exe -P code/gr1_audit/soat_so_ban_thao.py > results/ban_thao_q1/soat_so_ban_thao_console.txt
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
B = ROOT / "results/ban_thao_q1"
sys.stdout.reconfigure(encoding="utf-8")

NGUON = sorted(ROOT.glob("results/*/part_*console*.txt")) + sorted(ROOT.glob("results/*/*verify_console.txt")) \
    + sorted(ROOT.glob("results/*/kiem_console.txt")) + sorted(ROOT.glob("results/*/recheck_*.txt")) \
    + sorted(ROOT.glob("results/*/*.csv")) + sorted(B.glob("*_data.csv")) \
    + [ROOT / "results/du_doan_tat_ca.csv", ROOT / "results/gr1_audit_20261208/hieu_chinh_console.txt"]
NGUON = [p for p in NGUON if p.exists()]
# tham so cua phep do nam trong ma chu khong trong console, nen ke ca ma vao nguon
NGUON += sorted(ROOT.glob("code/gr1_era/doc_tho_*.py")) + sorted(ROOT.glob("code/gr1_era/gene_nhanh.py"))
NGUON += [ROOT / "code/gr1_era/part_gw.py", ROOT / "code/gr1_era/gw_so_doc_ena.py", ROOT / "code/gr1_era/gw_chay.py",
          ROOT / "results/nhiem_sac_the_20270119/gw_so_doc_ena_console.txt"]
NGUON += sorted(ROOT.glob("code/seqgraph_pipeline/lineage_cluster.py"))

NUM = re.compile(r"(?<![\w.,/-])\d{1,3}(?:,\d{3})+(?:\.\d+)?|(?<![\w.,/-])\d+(?:\.\d+)?")
# nhu NUM nhung cho phep so dung ngay sau dau gach cheo (407/13.080); van chan chu so nam trong ma nhu SRR3664702
NUM_NGUON = re.compile(r"(?<![\w.,-])\d{1,3}(?:,\d{3})+(?:\.\d+)?|(?<![\w.,-])\d+(?:\.\d+)?")
# bo qua: so cua tai lieu tham khao, nam, va cac ma nhu C44 / GX1 / PRJNA... / SRR... / GCA_...
BO_QUA_NGU_CANH = re.compile(r"(PRJNA|SRR|ERR|SAMN|GCA_|PDT|doi:|PMID:|10\.\d{4})")
NAM = {str(y) for y in range(1940, 2031)}


def doc_nguon():
    kho = set()
    for p in NGUON:
        try:
            t = p.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        # trong NGUON thi khong can lookbehind chat nhu o chinh van: so hay dung sau dau '/' (407/13.080)
        # va ma Python viet 800_000, nen bo '_' truoc khi quet
        t = t.replace("_", "")
        for m in NUM_NGUON.finditer(t):
            s = m.group(0).replace(",", "")
            kho.add(s)
            # console cua du an viet so kieu Viet: dau cham la hang nghin, dau phay la thap phan
            if "." in m.group(0) and len(m.group(0).split(".")[-1]) == 3:
                kho.add(m.group(0).replace(".", ""))
            try:
                f = float(s)
            except ValueError:
                continue
            for nd in range(0, 7):
                kho.add(f"{round(f, nd):.{nd}f}".rstrip(".") if nd else f"{round(f):d}")
            # dang phan tram cua mot ti le, va nguoc lai
            kho.add(f"{f * 100:.1f}"); kho.add(f"{f * 100:.2f}"); kho.add(f"{f * 100:.0f}")
            kho.add(f"{f / 100:.4f}"); kho.add(f"{f / 100:.5f}")
    return kho


def than_bai(f):
    t = (B / f).read_text(encoding="utf-8")
    # chi chinh van: bo danh muc tai lieu va moi dong trich nguon tep
    i = t.find("## References")
    if i > 0:
        t = t[:i]
    giu = []
    for dong in t.split("\n"):
        if dong.strip().startswith(">") or "`results/" in dong or "`code/" in dong:
            continue
        giu.append(dong)
    return "\n".join(giu)


kho = doc_nguon()
print(f"tep nguon: {len(NGUON)} | gia tri so trong nguon (ke ca dang lam tron): {len(kho)}")
for ten in ("BAN_THAO_GON_EN.md",):
    t = than_bai(ten)
    tong = khong = 0
    thieu = []
    for dong in t.split("\n"):
        if BO_QUA_NGU_CANH.search(dong):
            continue
        for m in NUM.finditer(dong):
            s = m.group(0)
            sr = s.replace(",", "")
            if sr in NAM and "." not in sr:
                continue
            tong += 1
            if sr not in kho:
                khong += 1
                thieu.append((s, dong.strip()[:150]))
    print(f"\n{ten}: {tong} con so trong chinh van | khong truy duoc: {khong} "
          f"({100.0 * khong / max(tong, 1):.1f} phan tram) | truy duoc {100.0 * (tong - khong) / max(tong, 1):.1f} phan tram")
    for s, d in thieu:
        print(f"  {s:>12s} | {d}")
