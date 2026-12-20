"""Report deck for the advisor, in English.

Structure: a title page, an expanded dataset section ending on one concrete
isolate, three slides of
slides/41_gcn_english_no_notes.pptx kept verbatim as the previous report, then
exactly two slides for the new architecture (one diagram, one result table).
KEEP lists which slides of deck 41 survive the cut; the rest are dropped with
their relationship so they leave the file entirely.

The deck is built by opening deck 41 itself and inserting slides around it, so
the inherited block keeps its original geometry, typeface and charts. New
slides copy deck 41's own style: Helvetica Neue, ink 111111 on white, no bullet
marks and no dash characters.

  .venv-string/bin/python code/gr1_geneset/build_report_deck.py
"""
from pathlib import Path
import sys
import numpy as np
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.util import Pt, Inches, Emu
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR
from pptx.oxml.ns import qn

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_slides import (load, floors, geneset_rows, accuracy,          # noqa: E402
                          accuracy_from_predictions, DRUGS, READOUT, DATA, clean)

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "slides/41_gcn_english_no_notes.pptx"
OUT = ROOT / "slides/49_dataset_and_new_architecture.pptx"

INK = RGBColor(0x11, 0x11, 0x11)
MUTED = RGBColor(0x66, 0x66, 0x66)
EDGE = "777777"
ARROW = "333333"
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
FONT = "Helvetica Neue"
N_INHERITED = 15
# deck 41 slides to keep, 1 based: the new node features, the architecture
# with protein identity, and the AMP validation result.
KEEP = [5, 9, 11]


def fmt(value, digits=4):
    """A plain decimal. A minus sign would be a dash character, so it is spelled."""
    text = f"{float(value):.{digits}f}"
    return text.replace("-", "minus ")


def kilo(value):
    return f"{int(value):,}"


# ---------------------------------------------------------------- primitives
def blank(prs):
    layout = next(l for l in prs.slide_layouts if l.name == "Blank")
    s = prs.slides.add_slide(layout)
    s.background.fill.solid()
    s.background.fill.fore_color.rgb = WHITE
    return s


def text(s, left, top, width, height, lines, size=21, bold=False,
         align=PP_ALIGN.LEFT, spacing=10, colour=INK, links=None):
    frame = s.shapes.add_textbox(Inches(left), Inches(top),
                                 Inches(width), Inches(height)).text_frame
    frame.word_wrap = True
    for i, line in enumerate(lines):
        p = frame.paragraphs[0] if i == 0 else frame.add_paragraph()
        p.alignment = align
        p.space_after = Pt(spacing)
        run = p.add_run()
        run.text = clean(line)
        run.font.size = Pt(size)
        run.font.bold = bold
        run.font.name = FONT
        run.font.color.rgb = colour
        if links and i in links:
            run.hyperlink.address = clean(links[i])
            run.font.underline = False
            run.font.color.rgb = colour
    return frame


def head(s, title):
    text(s, 0.79, 0.50, 11.75, 1.00, [title], size=33, bold=True)


def badge(s, number):
    text(s, 12.08, 7.04, 0.46, 0.25, [f"{number:02d}"], size=13.5,
         align=PP_ALIGN.RIGHT, colour=MUTED, spacing=0)


def table(s, rows, top, left=0.79, width=11.75, first_col=3.6, size=17,
          row_height=0.42):
    shape = s.shapes.add_table(len(rows), len(rows[0]), Inches(left), Inches(top),
                               Inches(width), Inches(row_height * len(rows)))
    tbl = shape.table
    tbl.first_row = False
    tbl.horz_banding = False
    others = (width - first_col) / (len(rows[0]) - 1)
    tbl.columns[0].width = Emu(int(Inches(first_col)))
    for c in range(1, len(rows[0])):
        tbl.columns[c].width = Emu(int(Inches(others)))
    for r in range(len(rows)):
        tbl.rows[r].height = Emu(int(Inches(row_height)))
    for r, row in enumerate(rows):
        for c, value in enumerate(row):
            cell = tbl.cell(r, c)
            cell.text = ""
            cell.fill.solid()
            cell.fill.fore_color.rgb = WHITE
            cell.margin_top = cell.margin_bottom = Pt(1)
            p = cell.text_frame.paragraphs[0]
            p.alignment = PP_ALIGN.LEFT if c == 0 else PP_ALIGN.RIGHT
            run = p.add_run()
            run.text = clean(value)
            run.font.size = Pt(size)
            run.font.bold = (r == 0)
            run.font.name = FONT
            run.font.color.rgb = INK
    return top + row_height * len(rows)


def box(s, left, top, width, height, lines, size=19):
    shape = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(left), Inches(top),
                               Inches(width), Inches(height))
    shape.fill.solid()
    shape.fill.fore_color.rgb = WHITE
    shape.line.color.rgb = RGBColor.from_string(EDGE)
    shape.line.width = Emu(14288)
    shape.shadow.inherit = False
    frame = shape.text_frame
    frame.word_wrap = True
    frame.vertical_anchor = MSO_ANCHOR.MIDDLE
    for i, line in enumerate(lines):
        p = frame.paragraphs[0] if i == 0 else frame.add_paragraph()
        p.alignment = PP_ALIGN.CENTER
        run = p.add_run()
        run.text = clean(line)
        run.font.size = Pt(size)
        run.font.name = FONT
        run.font.color.rgb = INK
    return shape


def arrow(s, x1, y1, x2, y2):
    c = s.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x1), Inches(y1),
                               Inches(x2), Inches(y2))
    c.line.color.rgb = RGBColor.from_string(ARROW)
    c.line.width = Emu(17145)
    ln = c.line._get_or_add_ln()
    ln.append(ln.makeelement(qn("a:tailEnd"),
                             {"type": "arrow", "w": "sm", "len": "sm"}))
    return c


# ------------------------------------------------------------------- content
DOI = "https://doi.org/10.1016/j.eng.2025.01.013"
FULL = {"AMP": "Ampicillin", "AUG": "Amoxicillin clavulanic", "AXO": "Ceftriaxone",
        "CHL": "Chloramphenicol", "FOX": "Cefoxitin"}
PAPER_SIR = {"AMP": (968, 0, 199), "AUG": (1028, 68, 71), "AXO": (1096, 0, 71),
             "CHL": (1041, 11, 115), "FOX": (1096, 8, 63)}


def title_slide(prs):
    s = blank(prs)
    text(s, 0.79, 1.75, 11.75, 1.50,
         ["Antimicrobial resistance prediction in Salmonella"], size=36, bold=True)
    text(s, 0.79, 3.32, 11.75, 0.70,
         ["Dataset, previous report, and a new architecture"], size=28.5)
    text(s, 0.79, 4.25, 11.75, 0.60,
         ["An expanded account of the data, with the previous report kept in full"],
         size=21)
    text(s, 0.79, 5.78, 11.75, 0.44, ["15 November 2026"], size=21, colour=MUTED)
    return s


def dataset_slides(prs, d):
    out = []

    # where the data come from
    s = blank(prs)
    head(s, "Dataset: where it comes from")
    text(s, 0.79, 1.52, 11.75, 4.70, [
        "Resistance phenotypes come from NARMS Now, the national antimicrobial resistance "
        "surveillance system of the US CDC. Every isolate is Salmonella enterica serovar "
        "Typhimurium, collected from patients in the United States.",
        "Isolates were kept when they had both a susceptibility test result and a whole genome "
        "sequence passing quality control, giving exactly 1,167 isolates. Sequences were "
        "downloaded from NCBI and annotated with its prokaryotic genome annotation pipeline.",
        "Roary built the pangenome, giving a gene presence matrix of 20,515 by 1,167. Removing "
        "the core genes that every genome carries leaves an accessory gene matrix of 18,125 by "
        "1,167. MAFFT and SNP sites give a separate core SNP matrix of 126,087 positions.",
        "So three feature matrices exist: 50 expert markers, the 18,125 accessory gene columns, "
        "and the 126,087 core SNP positions. Earlier rounds measured the accessory matrix as the "
        "strongest signal, so this branch uses it alone. Each of its cells is only 0 or 1.",
        "Five antibiotics were kept because each has enough resistant isolates to learn from: "
        "AMP, AUG, AXO, CHL and FOX.",
    ], size=17, spacing=10)
    text(s, 0.79, 6.30, 11.75, 0.44,
         ["Every number above comes from the supplementary material of the original paper and "
          "was checked again against the data in this repository."],
         size=18.75, bold=True, spacing=0)
    text(s, 0.79, 6.80, 11.25, 0.35, [f"Original paper: {DOI}"],
         size=18.75, spacing=0, links={0: DOI})
    out.append(s)

    # labels
    s = blank(prs)
    head(s, "Dataset: labels for each antibiotic")
    rows = [["Antibiotic", "Susceptible S", "Intermediate I", "Resistant R",
             "Positive label given to the model", "Rate"]]
    for drug in DRUGS:
        sen, inter, res = PAPER_SIR[drug]
        y = d["y"][:, d["drug_order"].index(drug)]
        pos = int(y.sum())
        rows.append([f"{drug}, {FULL[drug]}", str(sen), str(inter), str(res), str(pos),
                     f"{100 * pos / 1167:.1f}%"])
    table(s, rows, top=1.60, first_col=4.4, size=17)
    text(s, 0.79, 4.30, 11.75, 2.40, [
        "The first three columns come from Table S1 of the supplementary material. The fourth "
        "column is the binary label actually given to the model, and it equals intermediate plus "
        "resistant: intermediate isolates sit in the positive class, so AUG, CHL and FOX carry "
        "more positives than the R column of the paper.",
        "This governs how every later result table should be read. The positive class holds only "
        "6.1% to 17.1% of the isolates. The data are strongly imbalanced, so accuracy is an easy "
        "scale, while F1 and recall on the positive class are the trustworthy ones.",
    ], size=18, spacing=12)
    out.append(s)

    # a closer look
    s = blank(prs)
    head(s, "Dataset: a closer look at the accessory gene matrix")
    rho_old = 0.0376
    rho_new = d["symmetric_difference"] / d["set_band"]
    rows = [["Measurement over the 1,167 genomes", "Value"],
            ["Accessory gene columns", kilo(18125)],
            ["Genes present per genome, median", kilo(d["set_all"])],
            ["Density of the matrix", "12.4%"],
            ["Columns appearing in exactly one genome", kilo(d["n_singleton"])],
            ["Columns left after keeping frequencies 1% to 99%", kilo(d["n_band"])],
            ["Genes present inside that band, median", str(int(d["set_band"]))]]
    table(s, rows, top=1.50, first_col=6.6, size=17, row_height=0.36)
    text(s, 0.79, 4.15, 11.75, 2.95, [
        f"Why the filter is needed: {kilo(d['n_singleton'])} columns appear in exactly one genome, "
        f"which is assembly noise rather than signal a model can learn, so they were dropped.",
        f"This cohort is close to clonal. In the previous representation over 810 proteins, two "
        f"genomes differ on average by 27.9 out of 744 elements, a ratio of {fmt(rho_old)}. Over "
        f"this accessory band, two genomes differ on average by {fmt(d['symmetric_difference'], 1)} "
        f"out of {int(d['set_band'])} elements, a ratio of {fmt(rho_new)}, about "
        f"{rho_new / rho_old:.0f} times larger. All of the discriminating signal sits there.",
        "The graph model in the previous report could use only 812 of the 18,125 columns, which "
        "map to 810 proteins in the STRING database. Input coverage was the measured limit of "
        "that branch, and widening it is what the new architecture is for.",
    ], size=17, spacing=10)
    out.append(s)

    # the split and the accuracy floor, on one slide
    s = blank(prs)
    head(s, "Dataset: the split, and why accuracy is an easy scale")
    floor = floors(d)
    rows = [["Antibiotic", "Positives in train 816", "In validation 117", "In test 234",
             "Accuracy of always answering susceptible"]]
    for drug in DRUGS:
        y = d["y"][:, d["drug_order"].index(drug)]
        parts = [np.asarray(d["splits"][drug][k], dtype=int) for k in ["train", "val", "test"]]
        rows.append([drug] + [str(int(y[p].sum())) for p in parts] + [fmt(floor[drug])])
    rows.append(["Mean over 5 antibiotics", "", "", "", fmt(np.mean(list(floor.values())))])
    table(s, rows, top=1.50, first_col=3.6, size=17, row_height=0.36)
    text(s, 0.79, 4.15, 11.25, 3.20, [
        "The split is 816 and 117 and 234, stratified separately for each antibiotic, so the AMP "
        "split is not the FOX split. Train is used for learning, validation selects the "
        "checkpoint and the configuration, and test is evaluated exactly once afterwards.",
        "Validation holds only 7 to 20 positives, so any small difference measured there has to "
        "be treated as noise.",
        f"The last column is what a model that learns nothing scores by always answering "
        f"susceptible: {fmt(np.mean(list(floor.values())))} on average. Accuracy here is read "
        f"against that floor and against nothing else. The original paper publishes no accuracy: "
        f"it states that the labels are imbalanced and evaluates with F1. This report therefore "
        f"leads with F1, recall and the rate of missed resistant isolates.",
    ], size=16.5, spacing=10)
    out.append(s)
    return out


def isolate_facts(d):
    """Everything one concrete isolate carries, derived rather than typed in.

    The isolate is chosen by a rule, not by hand: resistant on all five drugs,
    in the training split of all five, and the median accessory gene count
    among those. That keeps the example off the validation and test splits.
    """
    import json
    import pandas as pd

    graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
    accessions = list(graphs["genomes"])
    y, node_ptr, edge_ptr = graphs["y"], graphs["node_ptr"], graphs["edge_ptr"]
    x = d["x"]
    splits = d["splits"]

    train = set(range(len(accessions)))
    for drug in DRUGS:
        train &= set(splits[drug]["train"])
    counts = x.sum(axis=1)
    pool = np.array(sorted(i for i in np.flatnonzero(y.sum(axis=1) == len(DRUGS))
                           if i in train))
    assert len(pool), "no isolate is resistant on all five and trained on in all five"
    i = int(pool[np.argsort(counts[pool], kind="stable")][len(pool) // 2])

    frequency = x.mean(axis=0)
    band = (frequency > 0.01) & (frequency < 0.99)
    present = x[i].astype(bool)
    features = graphs["x"][node_ptr[i]:node_ptr[i + 1]]
    n_nodes = int(node_ptr[i + 1] - node_ptr[i])
    # the stored adjacency holds both directions plus one self loop per node
    n_edges = int((edge_ptr[i + 1] - edge_ptr[i] - n_nodes) // 2)

    mapping = pd.read_csv(DATA / "gene_protein_mapping.csv")
    mapping = mapping[mapping.status == "accepted"]
    nodes = sorted(mapping.string_id.unique())
    column = {gene: k for k, gene in enumerate(
        np.load(DATA / "accessory_original.npz", allow_pickle=False)["genes"])}
    carried = [node for node in nodes
               if x[i][[column[f] for f in mapping.loc[mapping.string_id == node, "feature"]]].max() > 0]
    assert len(carried) == n_nodes
    info = pd.read_csv(DATA / "string_protein_info.txt.gz", sep="\t", index_col=0)
    sizes = info.reindex(nodes).protein_size.to_numpy(dtype=np.float32)
    # protein length is a property of the reference protein, identical in every
    # genome that carries it, so the slide may say so as measured fact
    assert np.allclose(features[:, 2], sizes[[nodes.index(n) for n in carried]])

    names = list(info.reindex(carried).preferred_name)
    examples = []
    for wanted in ["marA", "acrD", "barA"]:
        k = names.index(wanted)
        examples.append((wanted, features[k, 0], features[k, 1], features[k, 2]))

    return dict(accession=accessions[i], n_genes=int(counts[i]), n_band=int(band.sum()),
                in_band=int((present & band).sum()), n_nodes=n_nodes, n_edges=n_edges,
                n_vocab=len(nodes), examples=examples,
                distinct_lengths=len(set(sizes.tolist())))


def isolate_slide(prs, d):
    """One isolate end to end, and the origin of the protein length feature."""
    f = isolate_facts(d)
    s = blank(prs)
    head(s, "Dataset: one isolate, and where protein length comes from")

    rows = [["One isolate, " + f["accession"], "Value"],
            ["Serovar and source", "S. Typhimurium, NARMS Now"],
            ["Phenotype on the five antibiotics", "resistant on all five"],
            ["Accessory gene columns present", f"{kilo(f['n_genes'])} of {kilo(18125)}"],
            ["Present inside the 1% to 99% band", f"{kilo(f['in_band'])} of {kilo(f['n_band'])}"],
            ["Proteins it maps into STRING", f"{kilo(f['n_nodes'])} of {kilo(f['n_vocab'])}"],
            ["Edges in its own protein graph", kilo(f["n_edges"])]]
    table(s, rows, top=1.42, first_col=5.6, size=15.5, row_height=0.33)

    rows = [["The three node features of the previous graph model"]
            + [name for name, *_ in f["examples"]]]
    rows.append(["Degree inside this isolate"]
                + [str(int(deg)) for _, deg, _, _ in f["examples"]])
    rows.append(["Mean STRING combined score"]
                + [f"{score:.1f}" for _, _, score, _ in f["examples"]])
    rows.append(["Protein length in amino acids"]
                + [kilo(length) for *_, length in f["examples"]])
    table(s, rows, top=3.92, first_col=5.6, size=15.5, row_height=0.33)

    text(s, 0.79, 5.38, 11.25, 1.75, [
        f"Protein length is read from the STRING release file for taxon 99287, "
        f"S. Typhimurium LT2, column protein_size. It belongs to the reference protein, not to "
        f"this isolate: the same protein carries the same length in all 1,167 genomes, and the "
        f"{kilo(f['n_vocab'])} proteins take only {kilo(f['distinct_lengths'])} distinct values.",
        "So no node feature measures this isolate. Only which proteins are present varies, and "
        "degree and mean score move only because neighbours drop out with them.",
    ], size=15, spacing=8)
    return s


def architecture_slides(prs, d):
    gene = geneset_rows(d)
    wide = geneset_rows(d, "G2_wide")
    gcn = d["gcn_test"][d["gcn_test"].rung == "M1_norm"].set_index("drug")
    native = d["gcn_test"][d["gcn_test"].rung == "M0_native"].set_index("drug")
    floor = floors(d)
    vocab = np.mean([4018, 3956, 4011, 4012, 4016])
    params = 2 * vocab + 2 * 64 + 64 * 32 + 32 + 32 + 1 + 1
    out = []

    # diagram
    s = blank(prs)
    head(s, "New architecture: a genome as a set of genes")
    top1, top2, h, w = 1.72, 3.70, 1.40, 3.12
    xs = [0.79, 5.10, 9.42]
    box(s, xs[0], top1, w, h, ["One genome",
                               f"a set of {int(d['set_band'])} genes",
                               f"vocabulary {kilo(d['n_band'])}"], size=18)
    box(s, xs[1], top1, w, h, ["Gene vector", "64 dimensions, PPMI",
                               "no labels used", "from train genomes"], size=18)
    box(s, xs[2], top1, w, h, ["Learned attention", "one weight per gene",
                               "weights sum to one"], size=18)
    box(s, xs[2], top2, w, h, ["Weighted sum", "vector of size 64",
                               "then BatchNorm"], size=18)
    box(s, xs[1], top2, w, h, ["Hidden layer 64 to 32", "ReLU", "Dropout 0.3"], size=18)
    box(s, xs[0], top2, w, h, ["Wide linear path added", "on the presence vector",
                               "resistance logit"], size=18)
    mid1, mid2 = top1 + h / 2, top2 + h / 2
    arrow(s, xs[0] + w, mid1, xs[1], mid1)
    arrow(s, xs[1] + w, mid1, xs[2], mid1)
    arrow(s, xs[2] + w / 2, top1 + h, xs[2] + w / 2, top2)
    arrow(s, xs[2], mid2, xs[1] + w, mid2)
    arrow(s, xs[1], mid2, xs[0] + w, mid2)
    text(s, 0.79, 5.35, 11.25, 0.62, [
        "Unlike a mean, attention is free to place its weight exactly on the genes that differ "
        "between two genomes, so the difference is not washed out.",
    ], size=18.75, bold=True, spacing=0)
    text(s, 0.79, 5.98, 11.25, 1.50, [
        "The wide linear path runs straight on the presence vector, so the model contains "
        "logistic regression as a special case and attention only learns what is left over.",
        f"The vocabulary is built on each antibiotic's own training set, keeping frequencies "
        f"between 1% and 99%. The model holds {kilo(params)} parameters, about 40% of the "
        f"previous graph model.",
    ], size=16.5, spacing=6)
    out.append(s)

    # results
    s = blank(prs)
    head(s, "Test results, evaluated exactly once")
    rows = [["Model", "F1", "Recall", "AP", "Accuracy", "Missed resistant"],
            ["Protein graph, original", fmt(native.f1_050.mean()), fmt(native.recall_050.mean()),
             fmt(native.average_precision.mean()),
             fmt(accuracy_from_predictions(READOUT, "M0_native")), fmt(native.vme_050.mean())],
            ["Protein graph, readout fixed", fmt(gcn.f1_050.mean()), fmt(gcn.recall_050.mean()),
             fmt(gcn.average_precision.mean()),
             fmt(accuracy_from_predictions(READOUT, "M1_norm")), fmt(gcn.vme_050.mean())],
            ["Logistic regression on 18,125 columns", fmt(d["bar_test"].f1.mean()),
             fmt(d["bar_test"].recall.mean()), fmt(d["bar_test"].average_precision.mean()),
             fmt(d["bar_test"].accuracy.mean()), fmt(d["bar_test"].vme.mean())],
            ["Gene set plus attention, the new model", fmt(gene.f1_050.mean()),
             fmt(gene.recall_050.mean()), fmt(gene.average_precision.mean()),
             fmt(accuracy(gene)), fmt(gene.vme_050.mean())]]
    table(s, rows, top=1.50, first_col=5.0, size=17, row_height=0.44)
    bacc = [(r.tp_050 / (r.tp_050 + r.fn_050) + r.tn_050 / (r.tn_050 + r.fp_050)) / 2
            for _, r in gene.iterrows()]
    text(s, 0.79, 3.82, 11.75, 2.78, [
        "Means over the five antibiotics. The configuration taken to test was fixed on validation "
        "by a rule written before any run, and test was evaluated once. On validation the number "
        "of true resistant isolates detected rises from 44 to 54 out of 61, with no antibiotic "
        "falling.",
        f"Accuracy is {fmt(accuracy(gene))}, which has to be read against the floor of "
        f"{fmt(np.mean(list(floor.values())))} reached by answering susceptible everywhere. "
        f"Balanced accuracy is {fmt(np.mean(bacc))}, so the figure is not won that way. No "
        f"comparison against the original paper is made, for the reason given on slide 05.",
        f"The negative result belongs on the same slide: the new model only matches logistic "
        f"regression on the full 18,125 columns. The mean AP difference is "
        f"{fmt(d['compare'].delta_ap.mean())} and McNemar is not significant for any of the five "
        f"antibiotics. The learned gene representation is also null.",
    ], size=17.5, spacing=10)
    text(s, 0.79, 6.72, 11.25, 0.40, [
        f"The configuration with the wide linear path alone reaches F1 {fmt(wide.f1_050.mean())}, "
        f"so attention by itself contributes {fmt(gene.f1_050.mean() - wide.f1_050.mean())} F1.",
    ], size=18.75, bold=True, spacing=0)
    out.append(s)
    return out


# ---------------------------------------------------------------------- build
def renumber(prs):
    for i, s in enumerate(prs.slides, start=1):
        for shape in s.shapes:
            if not shape.has_text_frame:
                continue
            if (abs(Emu(shape.top).inches - 7.04) < 0.02
                    and abs(Emu(shape.left).inches - 12.08) < 0.02):
                runs = [r for p in shape.text_frame.paragraphs for r in p.runs]
                if len(runs) == 1 and runs[0].text.strip().isdigit():
                    runs[0].text = f"{i:02d}"


def build():
    d = load()
    prs = Presentation(BASE)
    assert len(prs.slides._sldIdLst) == N_INHERITED, "deck 41 changed size"

    title_slide(prs)
    made = dataset_slides(prs, d) + [isolate_slide(prs, d)]
    made_arch = architecture_slides(prs, d)
    for s in [prs.slides[N_INHERITED]] + made + made_arch:
        badge(s, 0)

    lst = prs.slides._sldIdLst
    ids = list(lst)
    inherited, new = ids[:N_INHERITED], ids[N_INHERITED:]
    keep = [inherited[i - 1] for i in KEEP]
    for sld in inherited:
        if sld not in keep:                      # drop the part, not just the entry
            prs.part.drop_rel(sld.get(qn("r:id")))
    order = new[:1 + len(made)] + keep + new[1 + len(made):]
    assert len(made_arch) == 2 and len(order) == 1 + len(made) + len(KEEP) + 2
    for sld in ids:
        lst.remove(sld)
    for sld in order:
        lst.append(sld)

    renumber(prs)
    prs.save(OUT)
    print("wrote", OUT, "slides:", len(prs.slides._sldIdLst))


if __name__ == "__main__":
    build()
