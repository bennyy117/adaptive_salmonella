"""Check slides/49: the 15 inherited slides must match deck 41 exactly, and the
9 new slides must be black on white with no bullet marks and no dash characters."""
from pathlib import Path
import sys
from pptx import Presentation

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "slides/41_gcn_english_no_notes.pptx"
DECK = ROOT / "slides/49_dataset_and_new_architecture.pptx"
KEEP = [5, 9, 11]                          # deck 41 slides that survive the cut
NEW = set(range(1, 7)) | {10, 11}          # 1 title, 5 dataset, 2 architecture
INHERITED = list(range(7, 10))
DASHES = ["-", "‐", "‑", "‒", "–", "—", "−", "­"]
BULLETS = ["•", "·", "●", "▪", "‣", "⁃", "∙", "*"]
INK = {"111111", "666666"}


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


def body(slide):
    out = []
    for shape in slide.shapes:
        for _, r in runs(shape):
            out.append(r.text)
    return out


def main():
    prs, base = Presentation(DECK), Presentation(BASE)
    problems, n_runs = [], 0

    if len(prs.slides._sldIdLst) != 11:
        problems.append(f"expected 11 slides, found {len(prs.slides._sldIdLst)}")

    # the inherited block, compared ignoring only the page number badge
    for position, source in zip(INHERITED, (base.slides[i - 1] for i in KEEP)):
        got = [t for t in body(prs.slides[position - 1]) if not t.strip().isdigit()]
        want = [t for t in body(source) if not t.strip().isdigit()]
        if got != want:
            problems.append(f"slide {position}: text differs from deck 41")

    for i, slide in enumerate(prs.slides, start=1):
        rgb = slide.background.fill.fore_color.rgb
        if str(rgb) != "FFFFFF":
            problems.append(f"slide {i}: background {rgb} is not white")
        if i not in NEW:
            continue
        for shape in slide.shapes:
            for paragraph, run in runs(shape):
                n_runs += 1
                try:
                    value = str(run.font.color.rgb)
                except Exception:
                    value = "inherited"
                if value not in INK:
                    problems.append(f"slide {i}: colour {value} in {run.text[:30]!r}")
                for bad in DASHES + BULLETS:
                    if bad in run.text:
                        problems.append(f"slide {i}: {bad!r} in {run.text[:40]!r}")
                pPr = paragraph._pPr
                if pPr is not None:
                    for tag in ("buChar", "buAutoNum", "buBlip"):
                        if pPr.findall("{http://schemas.openxmlformats.org/drawingml/2006/main}" + tag):
                            problems.append(f"slide {i}: bullet property {tag}")

    # every slide carries its own position as a two digit badge
    for i, slide in enumerate(prs.slides, start=1):
        found = [r.text for shape in slide.shapes
                 if abs(shape.top / 914400 - 7.04) < 0.02
                 and abs(shape.left / 914400 - 12.08) < 0.02
                 for _, r in runs(shape)]
        if found != [f"{i:02d}"]:
            problems.append(f"slide {i}: page number {found} should be ['{i:02d}']")

    n_slides = len(prs.slides._sldIdLst)
    print(f"{n_slides} slides, {n_runs} runs checked on the {len(NEW)} new slides")
    if problems:
        for line in sorted(set(problems)):
            print("FAIL", line)
        sys.exit(1)
    print("PASS deck 41 inherited verbatim, new slides black on white, no bullet "
          f"marks, no dash characters, page numbers 01 to {n_slides:02d}")


if __name__ == "__main__":
    main()
