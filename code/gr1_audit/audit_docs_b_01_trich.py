"""docs_b, buoc 1: trich nguyen van deck 61, 62, 63 (EN va VI) tu tep build bang ast, so tung slide
giua hai ngon ngu, va doi chieu voi chinh tep .pptx da dung.

  /c/Python313/python.exe code/gr1_audit/audit_docs_b_01_trich.py > results/gr1_audit_20261208/docs_b_01_trich_console.txt

Khong chay tep build nao, khong ghi vao slides/.
"""
import collections
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_docs_b_lib as L  # noqa: E402

L.utf8()
OUT = L.OUT
OUT.mkdir(parents=True, exist_ok=True)
PPTX = {(61, "en"): "61_closing.pptx", (61, "vi"): "61_closing_vi.pptx",
        (62, "en"): "62_phenotype.pptx", (62, "vi"): "62_phenotype_vi.pptx",
        (63, "en"): "63_replication.pptx", (63, "vi"): "63_replication_vi.pptx"}

rows, numrows = [], []
decks = {}
for deck in (61, 62, 63):
    for lang in ("en", "vi"):
        sl = L.read_deck(deck, lang)
        decks[(deck, lang)] = sl
        for s in sl:
            for ln, v in s["chuoi"]:
                rows.append(dict(deck=deck, ngon_ngu=lang, slide=s["so"], ham=s["ham"], dong=ln, chuoi=v))

pd.DataFrame(rows).to_csv(OUT / "docs_b_slides.csv", index=False, encoding="utf-8")
print(f"da trich {len(rows)} chuoi tu 6 tep build | luu docs_b_slides.csv")

# ---------------------------------------------------------------- 1. cau truc hai ngon ngu
print("\n" + "=" * 30, "1. cau truc: so slide, ten ham, so chuoi moi slide")
for deck in (61, 62, 63):
    e, v = decks[(deck, "en")], decks[(deck, "vi")]
    same_order = [s["ham"] for s in e] == [s["ham"] for s in v]
    print(f"deck {deck}: EN {len(e)} slide | VI {len(v)} slide | cung thu tu ham: {same_order}")
    for se, sv in zip(e, v):
        ne, nv = len(se["chuoi"]), len(sv["chuoi"])
        flag = "" if ne == nv else "   <-- KHAC SO CHUOI"
        print(f"  slide {se['so']:2d} {se['ham']:14s} EN {ne:2d} chuoi | VI {nv:2d} chuoi{flag}")

# ---------------------------------------------------------------- 2. so sanh tap con so tung slide
print("\n" + "=" * 30, "2. con so viet bang chu so: EN so voi VI, tung slide (da tap)")
print("(so viet bang chu nhu 'sixteen' / 'muoi sau' khong nam trong phep so tu dong nay; xem buoc 2b)")
n_lech = 0
for deck in (61, 62, 63):
    e, v = decks[(deck, "en")], decks[(deck, "vi")]
    for se, sv in zip(e, v):
        ne = collections.Counter(L.canon_num(t) for _, x in se["chuoi"] for t in L.nums(x, "en"))
        nv = collections.Counter(L.canon_num(t) for _, x in sv["chuoi"] for t in L.nums(x, "vi"))
        only_e = sorted((ne - nv).elements(), key=float)
        only_v = sorted((nv - ne).elements(), key=float)
        for t, c in ne.items():
            numrows.append(dict(deck=deck, slide=se["so"], ham=se["ham"], so=t, lan_EN=c, lan_VI=nv.get(t, 0)))
        for t, c in nv.items():
            if t not in ne:
                numrows.append(dict(deck=deck, slide=se["so"], ham=se["ham"], so=t, lan_EN=0, lan_VI=c))
        tag = "khop" if not only_e and not only_v else "LECH"
        if tag == "LECH":
            n_lech += 1
        print(f"deck {deck} slide {se['so']:2d} {se['ham']:14s} EN {sum(ne.values()):3d} so | VI {sum(nv.values()):3d} so | {tag}"
              + (f" | chi EN: {only_e} | chi VI: {only_v}" if tag == "LECH" else ""))
pd.DataFrame(numrows).to_csv(OUT / "docs_b_en_vi_so.csv", index=False, encoding="utf-8")
print(f"so slide co tap chu so lech giua hai ngon ngu: {n_lech}")

# ---------------------------------------------------------------- 3. doi chieu voi tep pptx da dung
print("\n" + "=" * 30, "3. tep .pptx trong slides/ co dung la san pham cua tep build khong")
try:
    from pptx import Presentation
    for (deck, lang), fn in PPTX.items():
        p = L.ROOT / "slides" / fn
        prs = Presentation(str(p))
        sl = decks[(deck, lang)]
        ok_all = len(prs.slides) == len(sl)
        thieu = thua = 0
        for i, (slide, s) in enumerate(zip(prs.slides, sl), start=1):
            got = []
            for sh in slide.shapes:
                if sh.has_text_frame:
                    for par in sh.text_frame.paragraphs:
                        t = "".join(r.text for r in par.runs)
                        if t:
                            got.append(t)
                if getattr(sh, "has_table", False) and sh.has_table:
                    for r in sh.table.rows:
                        for c in r.cells:
                            got.append(c.text)
            want = [v for _, v in s["chuoi"]]
            got_set = collections.Counter(got)
            want_set = collections.Counter(want)
            got_set.pop(f"{i:02d}", None)                      # so trang do ham blank() them vao
            a = want_set - got_set; b = got_set - want_set
            # o bang rong ("") trong tep build khong tao run co chu
            a.pop("", None); b.pop("", None)
            thieu += sum(a.values()); thua += sum(b.values())
            if a or b:
                ok_all = False
                print(f"  deck {deck} {lang} slide {i}: trong build ma khong co trong pptx: {list(a)[:3]} | nguoc lai: {list(b)[:3]}")
        mt_build = (L.CODE_ERA / f"build_deck{deck}_{lang}.py").stat().st_mtime
        mt_pptx = p.stat().st_mtime
        print(f"deck {deck} {lang}: {len(prs.slides)} slide trong pptx | khop tung chuoi voi tep build: {ok_all} "
              f"(thieu {thieu}, thua {thua}) | pptx moi hon tep build {mt_pptx - mt_build:+.0f} giay")
except Exception as ex:  # noqa: BLE001
    print("khong doc duoc pptx:", repr(ex))

# ---------------------------------------------------------------- 4. in nguyen van de doc song song
print("\n" + "=" * 30, "4. nguyen van song song (de nguoi kiem doc lai)")
for deck in (61, 62, 63):
    e, v = decks[(deck, "en")], decks[(deck, "vi")]
    for se, sv in zip(e, v):
        print(f"\n--- deck {deck} slide {se['so']} ham {se['ham']} (EN dong {se['dong']}, VI dong {sv['dong']})")
        for (le, xe), (lv, xv) in zip(se["chuoi"], sv["chuoi"]):
            print(f"  EN {le:3d}: {xe}")
            print(f"  VI {lv:3d}: {xv}")
        if len(se["chuoi"]) != len(sv["chuoi"]):
            print("  (so chuoi khac nhau; phan du:)")
            for le, xe in se["chuoi"][len(sv["chuoi"]):]:
                print(f"  EN {le:3d}: {xe}")
            for lv, xv in sv["chuoi"][len(se["chuoi"]):]:
                print(f"  VI {lv:3d}: {xv}")
