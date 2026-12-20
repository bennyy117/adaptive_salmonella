# -*- coding: utf-8 -*-
"""audit docs_a, buoc 10: lay moi chu tren slide cua deck 57, 58, 60 (EN va VI).

Hai duong doc lap:
  (1) nap tung build_deck*.py nhu mot module, thay blank/text/table/body bang ham ghi lai, goi tung
      ham slide theo ORDER. Khong goi build(), nen KHONG ghi tep pptx nao.
  (2) doc thang cac tep slides/*.pptx bang python-pptx.
So (1) voi (2) de biet tep pptx co con khop voi script dung no khong.
Roi so EN voi VI: moi slide, tap con so (da chuan dau thap phan) phai trung nhau.
Ghi: results/gr1_audit_20261208/docs_a_slides_dump.txt, docs_a_slides.json, docs_a_en_vi_numbers.csv
"""
import sys, re, json, importlib.util
from pathlib import Path
from collections import Counter
sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_audit_20261208"; OUT.mkdir(exist_ok=True)

DECKS = {
    "57_en": ("code/gr1_catalog/build_deck57_en.py", "slides/57_catalog.pptx"),
    "57_vi": ("code/gr1_catalog/build_deck57_vi.py", "slides/57_catalog_vi.pptx"),
    "58_en": ("code/gr1_era/build_deck58_en.py", "slides/58_era.pptx"),
    "58_vi": ("code/gr1_era/build_deck58_vi.py", "slides/58_era_vi.pptx"),
    "60_en": ("code/gr1_era/build_deck60_en.py", "slides/60_threshold.pptx"),
    "60_vi": ("code/gr1_era/build_deck60_vi.py", "slides/60_threshold_vi.pptx"),
}


def from_builder(path):
    spec = importlib.util.spec_from_file_location("deck_" + Path(path).stem, ROOT / path)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)   # chi dinh nghia ham, khong build
    slides = []
    cur = {}

    def blank(prs, title=None):
        cur.clear(); cur.update(dict(title=title, items=[]))
        return cur

    def text(s, left, top, width, height, lines, **kw):
        s["items"].append(("text", list(lines)))

    def body(s, lines, **kw):
        s["items"].append(("body", list(lines)))

    def table(s, rows, **kw):
        s["items"].append(("table", [list(map(str, r)) for r in rows]))

    mod.blank, mod.text, mod.body, mod.table = blank, text, body, table
    for n, fn in enumerate(mod.ORDER, 1):
        fn(None)
        slides.append(dict(no=n, fn=fn.__name__, title=cur.get("title"), items=list(cur["items"])))
    return slides


def strings_of(slide):
    out = []
    if slide["title"]:
        out.append(slide["title"])
    for kind, v in slide["items"]:
        if kind == "table":
            for r in v:
                out.extend(r)
        else:
            out.extend(v)
    return [x for x in out if x != ""]


def from_pptx(path):
    from pptx import Presentation
    prs = Presentation(str(ROOT / path))
    slides = []
    for n, sl in enumerate(prs.slides, 1):
        strs = []
        for sh in sl.shapes:
            if sh.has_text_frame:
                for p in sh.text_frame.paragraphs:
                    t = "".join(r.text for r in p.runs)
                    if t != "":
                        strs.append(t)
            if getattr(sh, "has_table", False) and sh.has_table:
                for row in sh.table.rows:
                    for c in row.cells:
                        t = "".join(r.text for p in c.text_frame.paragraphs for r in p.runs)
                        if t != "":
                            strs.append(t)
        slides.append(strs)
    return slides


NUM_EN = re.compile(r"(?<![\w.])\d{1,3}(?:,\d{3})+(?:\.\d+)?|(?<![\w.])\d+(?:\.\d+)?")
NUM_VI = re.compile(r"(?<![\w,])\d{1,3}(?:\.\d{3})+(?:,\d+)?|(?<![\w,])\d+(?:,\d+)?")


def nums(strs, lang):
    out = []
    for t in strs:
        # ngay thang va ten rieng co so: bo
        t2 = re.sub(r"\b8 December 2026\b|\b08/12/2026\b|\b7 December\b|\b07/12\b|\b20 November\b|\b20/11\b", " ", t)
        t2 = re.sub(r"aph\(3''\)Ib|aph\(6\)Id|aph\(3'\)IIa|aph\(6\)Ic|ant\(2''\)Ia|ant\(2''\)|aac\(3\)VIa|aac\(3\)|aac\(6'\)II|aadA1|aadA2|canon\.py|G3", " ", t2)
        for m in (NUM_EN if lang == "en" else NUM_VI).finditer(t2):
            s = m.group(0)
            s = s.replace(",", "") if lang == "en" else s.replace(".", "").replace(",", ".")
            out.append(float(s))
    return out


all_slides = {}
dump = []
problems = []
for key, (bpath, ppath) in DECKS.items():
    sb = from_builder(bpath)
    sp = from_pptx(ppath)
    all_slides[key] = sb
    print(f"{key}: builder {len(sb)} slide | pptx {len(sp)} slide")
    if len(sb) != len(sp):
        problems.append(f"{key}: so slide lech, builder {len(sb)} pptx {len(sp)}")
    for s, pstr in zip(sb, sp):
        bstr = strings_of(s)
        # pptx co them DUNG MOT o so trang "NN" (bang so thu tu slide); chi bo mot lan, khong bo o bang 2 chu so
        pp = list(pstr)
        page = f"{s['no']:02d}"
        if page in pp:
            pp.remove(page)
        else:
            problems.append(f"{key} slide {s['no']}: khong thay so trang {page} trong pptx")
        if Counter(bstr) != Counter(pp):
            only_b = list((Counter(bstr) - Counter(pp)).elements()); only_p = list((Counter(pp) - Counter(bstr)).elements())
            problems.append(f"{key} slide {s['no']} ({s['fn']}): pptx KHAC builder | chi builder: {only_b} | chi pptx: {only_p}")
print("\nSO builder VOI pptx:", "KHOP HET, moi chuoi tren moi slide" if not problems else "CO LECH")
for p in problems:
    print("  ", p)

rows = []
for deck in ("57", "58", "60"):
    en, vi = all_slides[deck + "_en"], all_slides[deck + "_vi"]
    if [s["fn"] for s in en] != [s["fn"] for s in vi]:
        print(f"deck {deck}: thu tu ham slide EN va VI KHAC nhau", [s["fn"] for s in en], [s["fn"] for s in vi])
    for a, b in zip(en, vi):
        na, nb = sorted(nums(strings_of(a), "en")), sorted(nums(strings_of(b), "vi"))
        ca, cb = Counter(na), Counter(nb)
        only_en = sorted((ca - cb).elements()); only_vi = sorted((cb - ca).elements())
        shape_a = [(k, len(v), len(v[0]) if k == "table" else 0) for k, v in a["items"]]
        shape_b = [(k, len(v), len(v[0]) if k == "table" else 0) for k, v in b["items"]]
        rows.append(dict(deck=deck, slide=a["no"], fn=a["fn"], n_num_en=len(na), n_num_vi=len(nb),
                         chi_en=only_en, chi_vi=only_vi, cau_truc_khop=shape_a == shape_b))
        dump.append("=" * 110)
        dump.append(f"DECK {deck} | SLIDE {a['no']:02d} | ham {a['fn']}")
        dump.append(f"  EN tieu de: {a['title']}")
        dump.append(f"  VI tieu de: {b['title']}")
        for (ka, va), (kb, vb) in zip(a["items"], b["items"]):
            if ka == "table":
                for ra, rb in zip(va, vb):
                    dump.append("  EN | " + " | ".join(ra)); dump.append("  VI | " + " | ".join(rb))
                if len(va) != len(vb):
                    dump.append(f"  !!! so dong bang lech: EN {len(va)} VI {len(vb)}")
            else:
                for i in range(max(len(va), len(vb))):
                    dump.append("  EN: " + (va[i] if i < len(va) else "(thieu)"))
                    dump.append("  VI: " + (vb[i] if i < len(vb) else "(thieu)"))
        if len(a["items"]) != len(b["items"]):
            dump.append(f"  !!! so khoi lech: EN {len(a['items'])} VI {len(b['items'])}")

import pandas as pd
R = pd.DataFrame(rows)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120)
print("\nEN so voi VI, con so tren tung slide (chi_en / chi_vi = con so chi co o mot ban):")
print(R.to_string(index=False))
R.to_csv(OUT / "docs_a_en_vi_numbers.csv", index=False)
(OUT / "docs_a_slides_dump.txt").write_text("\n".join(dump), encoding="utf-8")
(OUT / "docs_a_slides.json").write_text(json.dumps(all_slides, ensure_ascii=False, indent=1), encoding="utf-8")
print("\nda ghi docs_a_slides_dump.txt, docs_a_slides.json, docs_a_en_vi_numbers.csv")
