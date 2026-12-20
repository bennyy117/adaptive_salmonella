"""Kiem tra deck 50: den tren trang, khong ky hieu dau dong, van xuoi khong co
gach ngang, khoi code thi duoc giu nguyen van, moi trang co so trang.

Khac voi check_report_deck.py o mot cho: deck nay co code tren slide, nen gach
ngang duoc phep BEN TRONG run chu don cach, va chi o do.

  .venv-string/bin/python code/gr1_geneset/check_detail_deck.py
"""
from pathlib import Path
import sys
from pptx import Presentation

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_detail_deck import ALLOWED, MONO, OUT, DASHES   # noqa: E402

BULLETS = ["•", "·", "●", "▪", "‣", "⁃", "∙", "*"]
INK = {"111111", "666666"}
N_SLIDES = 37
MAIN = "{http://schemas.openxmlformats.org/drawingml/2006/main}"


def runs(shape):
    if shape.has_text_frame:
        for p in shape.text_frame.paragraphs:
            for r in p.runs:
                yield p, r
    if getattr(shape, "has_table", False) and shape.has_table:
        for row in shape.table.rows:
            for cell in row.cells:
                for p in cell.text_frame.paragraphs:
                    for r in p.runs:
                        yield p, r


def main():
    prs = Presentation(OUT)
    problems, n_runs, n_code, n_prose = [], 0, 0, 0

    if len(prs.slides._sldIdLst) != N_SLIDES:
        problems.append(f"expected {N_SLIDES} slides, found {len(prs.slides._sldIdLst)}")

    for i, slide in enumerate(prs.slides, start=1):
        rgb = slide.background.fill.fore_color.rgb
        if str(rgb) != "FFFFFF":
            problems.append(f"slide {i}: background {rgb} is not white")
        for shape in slide.shapes:
            for paragraph, run in runs(shape):
                n_runs += 1
                try:
                    colour = str(run.font.color.rgb)
                except Exception:
                    colour = "inherited"
                if colour not in INK:
                    problems.append(f"slide {i}: colour {colour} in {run.text[:30]!r}")
                is_code = run.font.name == MONO
                n_code += is_code
                n_prose += not is_code
                if not is_code:
                    probe = run.text
                    for token in ALLOWED:
                        probe = probe.replace(token, "")
                    for bad in DASHES:
                        if bad in probe:
                            problems.append(f"slide {i}: dash in prose {run.text[:40]!r}")
                    # dau sao la phep nhan trong code, nen chi soat o van xuoi
                    for bad in BULLETS:
                        if bad in run.text:
                            problems.append(f"slide {i}: {bad!r} in {run.text[:40]!r}")
                pPr = paragraph._pPr
                if pPr is not None:
                    for tag in ("buChar", "buAutoNum", "buBlip"):
                        if pPr.findall(MAIN + tag):
                            problems.append(f"slide {i}: bullet property {tag}")

        found = [r.text for shape in slide.shapes
                 if abs(shape.top / 914400 - 7.04) < 0.02
                 and abs(shape.left / 914400 - 12.08) < 0.02
                 for _, r in runs(shape)]
        if found != [f"{i:02d}"]:
            problems.append(f"slide {i}: page number {found} should be ['{i:02d}']")

    print(f"{len(prs.slides._sldIdLst)} slides, {n_runs} runs checked "
          f"({n_prose} prose, {n_code} code)")
    if problems:
        for line in sorted(set(problems)):
            print("FAIL", line)
        raise SystemExit(1)
    print(f"PASS black on white, no bullet marks, no dash in prose, "
          f"dashes only inside code runs, page numbers 01 to {N_SLIDES}")


if __name__ == "__main__":
    main()
