"""Kiem toan dot AL, phan 5: cac du doan AL1, AL2, AL4, AL5 co that la du doan khong.

  /c/Python313/python.exe code/gr1_audit/audit_al_5_prov.py > results/gr1_audit_20261208/al_5_prov_console.txt

PREREGISTRATION_AL.md viet: 'Khong ai trong du an hoi xem thu tuc do ay co khai quat hoa khong.'
Dot K (PREREGISTRATION.md, part_k.py) da lam dung phep bo mot serovar ay. Script nay chi DOC cac tep
ket qua cua dot J va dot K (da co tu truoc) va dung lai tu chung moi con so ma AL1, AL2, AL4, AL5 'du
doan', roi in moc thoi gian cua cac tep. Khong tinh lai gi tu du lieu.
"""
import csv
import datetime
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results/gr1_catalog_20261208"

print("=" * 100)
print("1. moc thoi gian (mtime) cua cac tep, chi doc")
print("=" * 100)
for p in (R / "PREREGISTRATION.md", ROOT / "code/gr1_catalog/part_j.py", R / "part_j_console.txt",
          ROOT / "code/gr1_catalog/part_k.py", R / "k1_loso_cells.csv", R / "k2_flags_per_fold.csv",
          R / "part_k_console.txt", R / "PREREGISTRATION_AL.md", ROOT / "code/gr1_catalog/part_al.py",
          R / "al_loso.csv", R / "part_al_console.txt", ROOT / "code/gr1_catalog/part_al2.py",
          R / "part_al2_console.txt"):
    t = datetime.datetime.fromtimestamp(os.stat(p).st_mtime)
    print(f"  {t:%Y-%m-%d %H:%M:%S}  {p.relative_to(ROOT)}")
print("  (mtime co the doi neu tep bi sua sau; nhung thu tu K truoc AL con duoc chinh tai lieu xac nhan: dot K thuoc")
print("   'dem dau' va PREREGISTRATION_AL.md nhac toi ket qua dot AH va AK cua cac dem sau.)")

print("\n" + "=" * 100)
print("2. AL1 va AL4 tu k2_flags_per_fold.csv va part_k_console.txt (dot K)")
print("=" * 100)
lan = defaultdict(set)
with open(R / "k2_flags_per_fold.csv", newline="", encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        lan[(r["thuoc"], r["ho"], r["loai"])].add(r["giu_lai"])
for k, v in sorted(lan.items()):
    print(f"  {k}: bi gan co o {len(v)} tren 8 lan giu lai")
kc = (R / "part_k_console.txt").read_text(encoding="utf-8")
for dong in kc.splitlines():
    if "bi gan co o" in dong or "khong co tren toan bo du lieu" in dong or dong.startswith("K2 "):
        print("  [console K] " + dong.strip())
print("  -> AL1 (moi dong >= 6 tren 8: 8, 8, 8, 7) va AL4 (khong dong moi) da nam san trong console cua dot K.")

print("\n" + "=" * 100)
print("3. AL2 va AL5 tu k1_loso_cells.csv (dot K) va part_j_console.txt (dot J)")
print("=" * 100)
sv = defaultdict(lambda: defaultdict(lambda: [0, 0]))
with open(R / "k1_loso_cells.csv", newline="", encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        sv[r["giu_lai"]][r["danh_muc"]][0] += int(r["FN"])
        sv[r["giu_lai"]][r["danh_muc"]][1] += int(r["FP"])
with open(R / "al_loso.csv", newline="", encoding="utf-8") as fh:
    al = {r["serovar"]: r for r in csv.DictReader(fh)}
lech = 0
tong = dict(goc=0, sua=0)
for s_ in sorted(sv):
    g, s2 = sv[s_]["goc"], sv[s_]["sua"]
    a = al[s_]
    ok = (g[0], g[1], s2[0], s2[1]) == (int(a["FN_goc"]), int(a["FP_goc"]), int(a["FN_boS"]), int(a["FP_boS"]))
    lech += int(not ok)
    tong["goc"] += sum(g); tong["sua"] += sum(s2)
    print(f"  {s_:12s} dot K: goc FN {g[0]:3d} FP {g[1]:3d} (sai {sum(g):3d}) | sua ngoai mau FN {s2[0]:3d} FP {s2[1]:3d} (sai {sum(s2):3d})"
          f" | al_loso.csv: goc {a['sai_goc']:>3s}, bo serovar {a['sai_boS']:>3s} | {'trung' if ok else 'LECH'}"
          f" | te hon goc: {sum(s2) > sum(g)}")
print(f"  so serovar lech giua k1_loso_cells.csv (dot K) va al_loso.csv (dot AL): {lech}")
jc = (R / "part_j_console.txt").read_text(encoding="utf-8")
m = re.search(r"gop luat sua \(trong mau.*?'FN': (\d+), 'FP': (\d+)", jc)
tm = int(m.group(1)) + int(m.group(2))
print(f"  dot K gop: goc {tong['goc']} o sai, sua ngoai mau {tong['sua']} o sai | dot J, sua trong mau: FN {m.group(1)} + FP {m.group(2)} = {tm}")
print(f"  -> phan lay lai tinh tu hai console cu: ({tong['goc']} - {tong['sua']}) / ({tong['goc']} - {tm}) = "
      f"{100 * (tong['goc'] - tong['sua']) / (tong['goc'] - tm):.1f} phan tram  (AL2 'du doan' tu 70, 'ket qua' 95,4)")
print("  -> AL5 (khong serovar nao te hon goc) cung doc duoc tu k1_loso_cells.csv: 0 serovar te hon.")
print("\nKET LUAN: bon trong nam du doan cua dot AL (AL1, AL2, AL4, AL5) co ket qua da nam san trong tep cua dot J va K")
print("truoc khi PREREGISTRATION_AL.md duoc viet. Chi AL3 (phep do tren cohort noi bo) la phep do moi, va no truot.")
print("Phan moi that su cua dot AL: nhanh 'chi o MIC', bang phan bo ant theo serovar, phep do noi bo, gia cua dong qnr.")
