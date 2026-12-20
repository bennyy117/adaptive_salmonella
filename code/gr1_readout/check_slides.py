"""Check the deck against the three requirements: black text, white background,
no bullet marks and no dash characters anywhere."""
from pathlib import Path
import sys
from pptx import Presentation
from pptx.util import Emu

import sys as _sys
DECK = Path(__file__).resolve().parents[2] / (
    _sys.argv[1] if len(_sys.argv) > 1 else "slides/47_sua_readout_gcn.pptx")
DASHES = ["-", "‐", "‑", "‒", "–", "—", "−", "­"]
BULLETS = ["•", "·", "●", "▪", "‣", "⁃", "∙", "*"]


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
    prs = Presentation(DECK)
    problems, n_runs, n_chars = [], 0, 0
    for i, slide in enumerate(prs.slides, start=1):
        fill = slide.background.fill
        rgb = None
        try:
            rgb = fill.fore_color.rgb
        except Exception:
            problems.append(f"slide {i}: background is not a solid colour")
        if rgb is not None and str(rgb) != "FFFFFF":
            problems.append(f"slide {i}: background {rgb} is not white")
        for shape in slide.shapes:
            for paragraph, run in runs(shape):
                n_runs += 1
                n_chars += len(run.text)
                colour = run.font.color
                try:
                    value = str(colour.rgb)
                except Exception:
                    value = "inherited"
                if value != "000000":
                    problems.append(f"slide {i}: text colour {value} in {run.text[:30]!r}")
                for bad in DASHES:
                    if bad in run.text:
                        problems.append(f"slide {i}: dash {bad!r} in {run.text[:40]!r}")
                for bad in BULLETS:
                    if bad in run.text:
                        problems.append(f"slide {i}: bullet mark {bad!r} in {run.text[:40]!r}")
                xml = paragraph._pPr
                if xml is not None:
                    for tag in ("buChar", "buAutoNum", "buBlip"):
                        if xml.findall(f"{{http://schemas.openxmlformats.org/drawingml/2006/main}}{tag}"):
                            problems.append(f"slide {i}: paragraph carries a {tag} bullet")
    print(f"{len(prs.slides._sldIdLst)} slides, {n_runs} text runs, {n_chars} characters checked")
    if problems:
        for line in problems[:40]:
            print("FAIL", line)
        sys.exit(1)
    print("PASS black text, white background, no bullet marks, no dash characters")


if __name__ == "__main__":
    main()
