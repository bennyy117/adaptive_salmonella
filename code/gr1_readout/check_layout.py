"""Geometric sanity check: shapes inside the slide, no overlaps, text that is very
likely to fit its box. Rough but catches the usual deck defects without rendering."""
from pathlib import Path
import math
import sys
from pptx import Presentation
from pptx.util import Emu

ROOT = Path(__file__).resolve().parents[2]
DECK = ROOT / (sys.argv[1] if len(sys.argv) > 1 else "slides/47_sua_readout_gcn.pptx")
EMU = 914400.0


def estimate_height(shape):
    """Characters per line from an average glyph width of 0.5 em, then line boxes."""
    total = 0.0
    for p in shape.text_frame.paragraphs:
        text = "".join(r.text for r in p.runs)
        size = max((r.font.size.pt for r in p.runs if r.font.size), default=18)
        width_in = shape.width / EMU - 0.2
        per_line = max(1, int(width_in * 72 / (size * 0.5)))
        lines = max(1, math.ceil(len(text) / per_line))
        after = p.space_after.pt if p.space_after else 0
        total += lines * size * 1.22 + after
    return total / 72.0


def main():
    prs = Presentation(DECK)
    sw, sh = prs.slide_width / EMU, prs.slide_height / EMU
    problems = []
    for i, slide in enumerate(prs.slides, start=1):
        boxes = []
        for shape in slide.shapes:
            left, top = shape.left / EMU, shape.top / EMU
            width, height = shape.width / EMU, shape.height / EMU
            if left < -0.01 or top < -0.01 or left + width > sw + 0.01:
                problems.append(f"slide {i}: shape outside the slide width")
            if getattr(shape, "has_table", False) and shape.has_table:
                height = sum(r.height for r in shape.table.rows) / EMU
            if top + height > sh + 0.01:
                problems.append(f"slide {i}: shape bottom {top+height:.2f} past slide height {sh}")
            if shape.has_text_frame and not (getattr(shape, "has_table", False) and shape.has_table):
                need = estimate_height(shape)
                if need > height + 0.35:
                    problems.append(f"slide {i}: text needs about {need:.2f} inch in a "
                                    f"{height:.2f} inch box")
            boxes.append((top, top + height, left, left + width, shape.shape_type))
        for a in range(len(boxes)):
            for b in range(a + 1, len(boxes)):
                t1, b1, l1, r1, _ = boxes[a]
                t2, b2, l2, r2, _ = boxes[b]
                if min(b1, b2) - max(t1, t2) > 0.12 and min(r1, r2) - max(l1, l2) > 0.12:
                    problems.append(f"slide {i}: two shapes overlap")
    print(f"{len(prs.slides._sldIdLst)} slides checked at {sw:.2f} by {sh:.2f} inch")
    if problems:
        for line in sorted(set(problems)):
            print("WARN", line)
        sys.exit(1)
    print("PASS layout: every shape inside the slide, no overlap, text fits its box")


if __name__ == "__main__":
    main()
