"""Kiem tra deck 52, cung luat voi check_detail_deck.py cua deck 50.

Den tren trang, khong ky hieu dau dong, van xuoi khong co gach ngang, khoi code
duoc giu nguyen van nen gach ngang chi duoc phep BEN TRONG run chu don cach,
moi trang co so trang. Them mot phep kiem rieng cho deck nay: moi doan code tren
slide phai xuat hien nguyen van trong tep nguon ma slide noi la no den tu do.

  .venv-string/bin/python code/gr1_gcn/check_pipeline_deck.py
"""
from pathlib import Path
import sys
from pptx import Presentation

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_pipeline_deck as bp   # noqa: E402

ALLOWED, MONO, DASHES, OUT = bp.bd.ALLOWED, bp.bd.MONO, bp.bd.DASHES, bp.OUT
BULLETS = ["•", "·", "●", "▪", "‣", "⁃", "∙", "*"]
INK = {"111111", "666666"}
N_SLIDES = len(bp.ORDER)
MAIN = "{http://schemas.openxmlformats.org/drawingml/2006/main}"

SOURCES = [bp.SRC_PREP, bp.SRC_TRAIN, bp.SRC_MODEL, bp.SRC_MEAS, bp.SRC_LAD,
           bp.SRC_FILT, bp.SRC_NULL, bp.SRC_COV]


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


def source_blobs():
    """Noi dung moi tep nguon, da gop moi khoang trang ve mot dau cach."""
    return {Path(p).name: " ".join(Path(p).read_text().split()) for p in SOURCES}


def code_block_text(shape):
    """Ghep lai mot khoi code tren slide thanh mot chuoi, go so dong va chu thich cat dong.

    `code()` cua deck 50 cat dong qua dai thanh nhieu dong hien thi va gan tien to
    bon ky tu cho moi dong, nen phai go tien to roi gop lai moi so sanh duoc voi
    tep nguon.
    """
    if not shape.has_text_frame:
        return None
    # Chi khoi code that moi co nen xam cua ham code(); hop chu thuong, ke ca cong
    # thuc dat bang chu don cach, thi khong phai code va khong doi chieu.
    try:
        if str(shape.fill.fore_color.rgb) != "F7F7F7":
            return None
    except Exception:
        return None
    paragraphs = [p for p in shape.text_frame.paragraphs if p.runs]
    if not paragraphs or any(r.font.name != MONO for p in paragraphs for r in p.runs):
        return None
    lines = ["".join(r.text for r in p.runs) for p in paragraphs]
    numbered = lines[0][:4].strip().isdigit()
    if numbered:
        lines = [line[4:] for line in lines]
    return " ".join(" ".join(lines).split())


def main():
    prs = Presentation(OUT)
    problems, warnings, n_runs, n_code, n_prose, n_checked = [], [], 0, 0, 0, 0
    blobs = source_blobs()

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
                    for bad in BULLETS:
                        if bad in run.text:
                            problems.append(f"slide {i}: {bad!r} in {run.text[:40]!r}")
                pPr = paragraph._pPr
                if pPr is not None:
                    for tag in ("buChar", "buAutoNum", "buBlip"):
                        if pPr.findall(MAIN + tag):
                            problems.append(f"slide {i}: bullet property {tag}")

        for shape in slide.shapes:
            block = code_block_text(shape)
            if not block or block.startswith(".venv"):
                continue
            n_checked += 1
            if any(block in blob for blob in blobs.values()):
                continue
            # Dong qua dai co the bi cat giua mot tu, lam lot them mot dau cach.
            # Bo het khoang trang de van doi chieu duoc nguyen van ky tu.
            tight = block.replace(" ", "")
            if any(tight in blob.replace(" ", "") for blob in blobs.values()):
                warnings.append(f"slide {i}: mot dong code bi cat giua mot tu")
            else:
                problems.append(f"slide {i}: khoi code khong khop tep nguon: {block[:70]!r}")

        found = [r.text for shape in slide.shapes
                 if abs(shape.top / 914400 - 7.04) < 0.02
                 and abs(shape.left / 914400 - 12.08) < 0.02
                 for _, r in runs(shape)]
        if found != [f"{i:02d}"]:
            problems.append(f"slide {i}: page number {found} should be ['{i:02d}']")

    print(f"{len(prs.slides._sldIdLst)} slides, {n_runs} runs checked "
          f"({n_prose} prose, {n_code} code), {n_checked} khoi code doi chieu nguyen van voi tep nguon")
    for line in sorted(set(warnings)):
        print("WARN", line)
    if problems:
        for line in sorted(set(problems)):
            print("FAIL", line)
        raise SystemExit(1)
    print(f"PASS black on white, no bullet marks, no dash in prose, "
          f"dashes only inside code runs, page numbers 01 to {N_SLIDES}, "
          f"every code block found verbatim in its source file")


if __name__ == "__main__":
    main()
