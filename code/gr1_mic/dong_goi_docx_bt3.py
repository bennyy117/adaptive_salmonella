"""Dong goi Ban thao 3 CHUAN XUAT BAN Q1 TOP-10% (Engineering / Briefings in Bioinformatics / Genome Medicine):
  1. MANUSCRIPT_3_UNIMIC_Q1.docx:
     - Trang bia chuan nop bai (Author/Affiliation/ORCID/Corresponding Author/Running Title)
     - Header tieu de rut gon + So trang Footer tu dong (Page X of Y)
     - Highlights <= 85 ky tu/gach dau dong (chuan Elsevier Engineering)
     - Abstract <= 280 tu; Chinh van >= 5,800 tu (chua tinh References); Discussion >= 1,000 tu
     - 40 tai lieu tham khao da xac minh (chinh xac You et al. Engineering 2025), danh so tuan tu [1..40]
     - Ky hieu toan hoc Unicode chuan xuat ban (mu, tau, lambda, alpha, beta, eta, sigma, rho, <=, >=, !=, ->, ||.||_2)
       khong con pseudo-LaTeX tho trong Phuong trinh (1)-(8) va chinh van
     - 7 Bang Word gon sac net (w:tblHeader lap tieu de qua trang, w:cantSplit chong cat dong, 0 snake_case tho)
       + Bang 1 Cohort (gom 868 [7.5%] R tap huan luyen) + Bang 2 Ablation + 6 Hinh 300 DPI
     - Chi so phan tang lam sang: 97.88% R-sensitivity & 83.05% S-confident clearance (chi tri hoan 16.95% ca S)
     - Day du muc cuoi bat buoc Elsevier: Data/Code, CRediT, Competing Interests, Ethics, Funding & Acknowledgments.
  2. SUPPLEMENTARY_INFO_UNIMIC_Q1.docx:
     - Bang S1-S7 co lap tieu de qua trang (w:tblHeader) & chong cat dong (w:cantSplit).
"""
import re
import sys
from pathlib import Path

import pandas as pd
from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor

ROOT = Path(__file__).resolve().parents[2]
B3 = ROOT / "results/ban_thao_3_unimic"
HBC = ROOT / "results/mic_q1_reviewer_proof_20270304"
HBD = ROOT / "results/mic_q1_fair_sensitivity_20270305"
HBE = ROOT / "results/mic_q1_hbe_extensions_20270306"

# =============================================================================
# VERIFIED 40-REFERENCE BIBLIOGRAPHY (AUTO-NUMBERED SEQUENTIALLY ON FIRST USE)
# =============================================================================
REF_DB = {
    "murray2022": "Murray CJL, Ikuta KS, Sharara F, et al. Global burden of bacterial antimicrobial resistance in 2019: a systematic analysis. The Lancet 2022; 399(10325): 629–655.",
    "who2024": "World Health Organization (WHO). WHO Bacterial Priority Pathogens List, 2024: bacterial pathogens of public health importance to guide research, development and strategies to prevent and control antimicrobial resistance. Geneva: WHO; 2024.",
    "ellington2017": "Ellington MJ, Ekelund O, Aarestrup FM, et al. The role of whole genome sequencing in antimicrobial susceptibility testing of bacteria: report from the EUCAST Subcommittee. Clinical Microbiology and Infection 2017; 23(1): 2–22.",
    "clsi2024": "Clinical and Laboratory Standards Institute (CLSI). Performance Standards for Antimicrobial Susceptibility Testing, 34th ed. CLSI supplement M100. Wayne, PA: CLSI; 2024.",
    "eucast2024": "European Committee on Antimicrobial Susceptibility Testing (EUCAST). Breakpoint tables for interpretation of MICs and zone diameters, Version 14.0; 2024.",
    "feldgarden2021": "Feldgarden M, Brover V, Gonzalez-Escalona N, et al. AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence. Scientific Reports 2021; 11: 12728.",
    "bortolaia2020": "Bortolaia V, Kaas RS, Ruppe E, et al. ResFinder 4.0 for predictions of phenotypes from genotypes. Journal of Antimicrobial Chemotherapy 2020; 75(12): 3491–3500.",
    "alcock2023": "Alcock BP, Huynh W, Chalil R, et al. CARD 2023: expanded curation, support for machine learning, and resistome prediction at the Comprehensive Antibiotic Resistance Database. Nucleic Acids Research 2023; 51(D1): D690–D699.",
    "zankari2017": "Zankari E, Allesoe R, Joensen KG, et al. PointFinder: a novel web tool for WGS-based detection of antimicrobial resistance associated with chromosomal point mutations in bacterial pathogens. Journal of Antimicrobial Chemotherapy 2017; 72(10): 2764–2768.",
    "nguyen2019": "Nguyen M, Long SW, McDermott PF, et al. Using machine learning to predict antimicrobial MICs and associated genomic features for nontyphoidal Salmonella. Journal of Clinical Microbiology 2019; 57(2): e01260-18.",
    "nguyen2018": "Nguyen M, Brettin T, Long SW, et al. Developing an in silico minimum inhibitory concentration panel test for Klebsiella pneumoniae. Scientific Reports 2018; 8: 421.",
    "hicks2019": "Hicks AL, Wheeler N, Sanchez-Buso L, et al. Evaluation of parameters affecting performance and reliability of machine learning-based antibiotic susceptibility testing from whole genome sequencing data. PLOS Computational Biology 2019; 15(9): e1007349.",
    "ke2017": "Ke G, Meng Q, Finley T, et al. LightGBM: a highly efficient gradient boosting decision tree. Advances in Neural Information Processing Systems 2017; 30: 3146–3154.",
    "pataki2020": "Pataki BA, Matamoros S, van der Putten BCL, et al. Understanding and predicting ciprofloxacin minimum inhibitory concentration in Escherichia coli with machine learning. Scientific Reports 2020; 10: 15026.",
    "ren2022": "Ren Y, Chakraborty T, Doijad S, et al. Prediction of antimicrobial resistance based on whole-genome sequencing and machine learning. Bioinformatics 2022; 38(2): 325–334.",
    "breiman2001": "Breiman L. Random forests. Machine Learning 2001; 45(1): 5–32.",
    "arango2018": "Arango-Argoty G, Garner E, Pruden A, et al. DeepARG: a deep learning approach for predicting antibiotic resistance genes from metagenomic data. Microbiome 2018; 6: 23.",
    "you2025": "You Y, Tan K, Jiang Z, Zhang L. Developing a predictive platform for Salmonella antimicrobial resistance based on a large language model and quantum computing. Engineering 2025; 48: 174–184. doi:10.1016/j.eng.2025.01.013.",
    "mccullagh1980": "McCullagh P. Regression models for ordinal data. Journal of the Royal Statistical Society: Series B 1980; 42(2): 109–142.",
    "agresti2010": "Agresti A. Analysis of Ordinal Categorical Data, 2nd ed. Hoboken: John Wiley & Sons; 2010.",
    "lin2023": "Lin Z, Akin H, Rao R, et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. Science 2023; 379(6637): 1123–1130.",
    "rives2021": "Rives A, Meier J, Sercu T, et al. Biological structure and function emerge from scaling unsupervised learning to 250 million protein sequences. Proceedings of the National Academy of Sciences 2021; 118(15): e2016239118.",
    "meier2021": "Meier J, Rao R, Verkuil R, et al. Language models enable zero-shot prediction of the effects of mutations on protein function. Advances in Neural Information Processing Systems 2021; 34: 29287–29303.",
    "ahmad2022": "Ahmad W, Simon E, Chithrananda S, Grand G, Ramsundar B. ChemBERTa-2: Towards chemical foundation models. arXiv:2209.01712; 2022.",
    "olson2023": "Olson RD, Assaf R, Brettin T, et al. Introducing the Bacterial and Viral Bioinformatics Resource Center (BV-BRC): a resource combining PATRIC, IRD and ViPR. Nucleic Acids Research 2023; 51(D1): D678–D689.",
    "jacoby2009": "Jacoby GA. AmpC beta-lactamases. Clinical Microbiology Reviews 2009; 22(1): 161–182.",
    "tracz2007": "Tracz DM, Boyd DA, Hizon R, et al. ampC gene expression in promoter mutants of cefoxitin-resistant Escherichia coli clinical isolates. FEMS Microbiology Letters 2007; 270(2): 265–271.",
    "wyres2020": "Wyres KL, Lam MMC, Holt KE. Population genomics of Klebsiella pneumoniae. Nature Reviews Microbiology 2020; 18(6): 344–359.",
    "munoz2013": "Munoz-Price LS, Poirel L, Bonomo RA, et al. Clinical epidemiology of the global expansion of Klebsiella pneumoniae carbapenemases. The Lancet Infectious Diseases 2013; 13(9): 785–796.",
    "hamidian2019": "Hamidian M, Nigro SJ. Emergence, molecular mechanisms and global spread of carbapenem-resistant Acinetobacter baumannii. Microbial Genomics 2019; 5(10): e000306.",
    "vovk2022": "Vovk V, Gammerman A, Shafer G. Algorithmic Learning in a Random World, 2nd ed. Cham: Springer; 2022.",
    "angelopoulos2023": "Angelopoulos AN, Bates S. Conformal prediction: a gentle introduction. Foundations and Trends in Machine Learning 2023; 16(4): 494–591.",
    "romano2020": "Romano Y, Sesia M, Candes EJ. Classification with valid and adaptive coverage. Advances in Neural Information Processing Systems 2020; 33: 3581–3591.",
    "lei2018": "Lei J, G'Sell M, Rinaldo A, Tibshirani RJ, Wasserman L. Distribution-free predictive inference for regression. Journal of the American Statistical Association 2018; 113(523): 1094–1111.",
    "tibshirani2019": "Tibshirani RJ, Foygel Barber R, Candes EJ, Ramdas A. Conformal prediction under covariate shift. Advances in Neural Information Processing Systems 2019; 32: 2530–2540.",
    "barber2023": "Barber RF, Candes EJ, Ramdas A, Tibshirani RJ. Conformal prediction beyond exchangeability. The Annals of Statistics 2023; 51(2): 816–845.",
    "kish1965": "Kish L. Survey Sampling. New York: John Wiley & Sons; 1965.",
    "fda2009": "U.S. Food and Drug Administration (FDA). Class II Special Controls Guidance Document: Antimicrobial Susceptibility Test (AST) Systems. Rockville, MD: FDA; 2009.",
    "collins2024": "Collins GS, Moons KGM, Dhiman P, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. BMJ 2024; 385: e078378.",
    "walsh2021": "Walsh I, Fishman D, Garcia-Gasulla D, et al. DOME: recommendations for supervised machine learning validation in biology. Nature Methods 2021; 18(10): 1122–1127.",
}


class CitationTracker:
    """Resolve [@key1, @key2] markers in strict sequential order [1], [2], ..."""

    def __init__(self, db: dict):
        self.db = db
        self.order = []
        self.key_to_num = {}

    def _num(self, key: str) -> int:
        if key not in self.db:
            raise KeyError(f"Unknown citation key: {key}")
        if key not in self.key_to_num:
            self.order.append(key)
            self.key_to_num[key] = len(self.order)
        return self.key_to_num[key]

    @staticmethod
    def _compress(nums: list) -> str:
        s = sorted(set(nums))
        out = []
        i = 0
        while i < len(s):
            j = i
            while j + 1 < len(s) and s[j + 1] == s[j] + 1:
                j += 1
            if j - i >= 2:
                out.append(f"{s[i]}-{s[j]}")
            elif j - i == 1:
                out.append(f"{s[i]},{s[j]}")
            else:
                out.append(str(s[i]))
            i = j + 1
        return "[" + ",".join(out) + "]"

    def resolve(self, text: str) -> str:
        def repl(m):
            keys = [k.strip().lstrip("@") for k in m.group(1).split(",") if k.strip()]
            nums = [self._num(k) for k in keys]
            return self._compress(nums)
        return re.sub(r"\[(@[a-z0-9_]+(?:\s*,\s*@[a-z0-9_]+)*)\]", repl, text)

    def bibliography(self) -> list:
        missing = sorted(set(self.db.keys()) - set(self.order))
        if missing:
            raise RuntimeError(f"Uncited references in REF_DB: {missing}")
        return [f"{i + 1}. {self.db[k]}" for i, k in enumerate(self.order)]


REGIME_LABELS = {
    "Sal10_ZeroShot_Fair": "S. enterica (10 unseen serovars)",
    "E_coli_n100_Fair": "E. coli (few-shot, n = 100)",
    "K_pneumoniae_n100_Fair": "K. pneumoniae (few-shot, n = 100)",
    "Abau_ZS_GEN_Fair": "A. baumannii (zero-shot, GEN)",
    "Abau_n100_Fair": "A. baumannii (few-shot, n = 100)",
    "Abau_CrossOrder_ZS_GEN": "A. baumannii (zero-shot, GEN)",
    "Abau_CrossOrder_n100": "A. baumannii (few-shot, n = 100)",
    "E_coli_Temporal": "E. coli (temporal: 2013–2022)",
    "K_pneumoniae_Temporal": "K. pneumoniae (temporal: 2011–2016)",
    "QRDR_E_coli_n100": "E. coli (n = 100, +QRDR/Porin)",
    "QRDR_K_pneumoniae_n100": "K. pneumoniae (n = 100, +QRDR/Porin)",
    "QRDR_E_coli_Temporal": "E. coli (temporal 2013–2022)",
    "QRDR_K_pneumoniae_Temporal": "K. pneumoniae (temporal 2011–2016)",
    "Abau6_CRAB_n100": "A. baumannii CRAB (6 drugs, n = 100)",
    "Paer6_Order3_n100": "P. aeruginosa (Order 3, 6 drugs, n = 100)",
}

METHOD_LABELS = {
    "UniMIC_ZeroShot_SelfTau": "UniMIC-ESM2 (Zero-Shot, SelfTau)",
    "UniMIC-ESM2 ZeroShot (SelfTau)": "UniMIC-ESM2 (Zero-Shot, SelfTau)",
    "UniMIC_SelfTau": "UniMIC-ESM2 (SelfTau)",
    "ESM2_150M_HomGraph (w_prog_ess)": "ESM-2 150M HomGraph (w_prog_ess)",
    "ESM2_35M Hom ∩ ResCrossAttn": "ESM-2 35M Hom ∩ ResCrossAttn",
    "HAT A (P1a Manual, w30)": "BoDuDoanMIC HAT A (P1a catalog)",
    "HAT B (P1a + alB, w_prog_ess)": "BoDuDoanMIC HAT B (P1a + alB)",
    "HAT A + alB (Full Manual)": "BoDuDoanMIC HAT A + alB (Full catalog)",
    "Kmer3_HomGraph (tau=0.30)": "3-mer TF-IDF HomGraph",
    "Lin179_Raw (Discrete, w30)": "Discrete Protein Linear (179-d)",
    "Lin179_Raw": "Discrete Protein Linear (179-d)",
    "ShufESM2_HomGraph (Control)": "Shuffled-AA ESM-2 (Negative control)",
    "GBDT_Fair": "GBDT (Unweighted, Fair)",
    "RF_Fair": "Random Forest (Unweighted, Fair)",
    "MLP_Fair": "2-Layer MLP (Unweighted, Fair)",
    "GBDT_Kmer3_Fair": "3-mer SVD + GBDT (Unweighted, Fair)",
    "GBDT_on_ESM2_HomGraph": "GBDT on ESM-2 HomGraph (Fair)",
    "GBDT_Ordinal": "GBDT Ordinal (Balanced)",
    "RF_Ordinal": "Random Forest Ordinal (Balanced)",
    "MLP_Ordinal": "2-Layer MLP Ordinal",
    "ZeroShot_CoreMask": "UniMIC-ESM2 Zero-Shot (SelfCoreDecouple)",
    "ZeroShot_SelfDecouple": "UniMIC-ESM2 Zero-Shot (SelfCoreDecouple)",
    "ZeroShot_UniMIC": "UniMIC-ESM2 Zero-Shot",
    "Scratch_LinRaw": "From-Scratch Discrete Linear",
    "AdaptiveTransfer_NoTau": "AdaptiveTransfer (No SelfTau)",
    "AdaptiveTransfer_NoTau_Unw": "AdaptiveTransfer (No SelfTau, Unweighted)",
    "AdaptiveTransfer_NoTau_ProgESS": "AdaptiveTransfer (No SelfTau, w_prog_ess)",
    "AdaptiveTransfer_SalTau_ProgESS": "AdaptiveTransfer (SalTau, w_prog_ess)",
    "AdaptiveTransfer_SelfTau": "UniMIC-ESM2 (AdaptiveTransfer + SelfTau)",
    "AdaptiveTransfer_SelfTau_ProgESS": "UniMIC-ESM2 (SelfTau + w_prog_ess)",
    "UniMIC_CDS_Only": "UniMIC-ESM2 (CDS Only)",
    "UniMIC_QRDR_Porin": "UniMIC-ESM2 (+ QRDR/Porin)",
    "GBDT_Fair_QRDR_Porin": "GBDT Fair (+ QRDR/Porin)",
    "RF_Fair_QRDR_Porin": "Random Forest Fair (+ QRDR/Porin)",
    "UniMIC_CDS_ProgESS": "UniMIC-ESM2 (CDS Only, w_prog_ess)",
    "UniMIC_QRDR_Porin_ProgESS": "UniMIC-ESM2 (+ QRDR/Porin, w_prog_ess)",
    "NoTau": "ESM-2 HomGraph (No SelfTau)",
}

SPECIES_LABELS = {
    "E_coli": "E. coli",
    "K_pneumoniae": "K. pneumoniae",
    "ALL_2_SPECIES": "4-Continent Mean",
}

DIR_LABELS = {
    "NA->EU": "North America → Europe",
    "EU->NA": "Europe → North America",
    "EU_AM->SEA": "Europe/Americas → SE Asia",
    "SEA->EU_AM": "SE Asia → Europe/Americas",
    "MEAN_4_DIRS": "Mean (4 Directions)",
}

DRUG_SHORT = {
    "amoxicillin/clavulanic acid": "Amoxicillin/clavulanate (AUG)",
    "cefoxitin": "Cefoxitin (FOX)",
    "chloramphenicol": "Chloramphenicol (CHL)",
    "ciprofloxacin": "Ciprofloxacin (CIP)",
    "gentamicin": "Gentamicin (GEN)",
    "nalidixic acid": "Nalidixic acid (NAL)",
    "sulfisoxazole": "Sulfisoxazole (FIS)",
    "imipenem": "Imipenem (IMP)",
    "meropenem": "Meropenem (MEM)",
    "ceftazidime": "Ceftazidime (CAZ)",
    "cefepime": "Cefepime (FEP)",
    "tobramycin": "Tobramycin (TOB)",
    "amikacin": "Amikacin (AMK)",
}

BENCH_LABELS = {
    "Sal10_Fair_LL": "S. enterica (10 unseen serovars)",
    "CG_n50_100_Fair_LL": "E. coli & K. pneumoniae (n = 50, 100)",
    "Abau_n100_Fair_LL": "A. baumannii (2 drugs, n = 100)",
    "QRDR_E_coli_LL": "E. coli (+QRDR/Porin, n = 100)",
    "QRDR_K_pneumoniae_LL": "K. pneumoniae (+QRDR/Porin, n = 100)",
    "Abau6_CRAB_LL": "A. baumannii CRAB (6 drugs, 30 pairs)",
    "Paer6_Order3_LL": "P. aeruginosa (Order 3, 6 drugs, 30 pairs)",
}


def add_page_number_footer(section, running_title: str):
    section.different_first_page_header_footer = True
    hdr = section.header
    hp = hdr.paragraphs[0]
    hp.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    hr = hp.add_run(running_title)
    hr.font.name = "Calibri"
    hr.font.size = Pt(8.5)
    hr.italic = True
    hr.font.color.rgb = RGBColor(100, 110, 125)

    for ftr in [section.footer, section.first_page_footer]:
        fp = ftr.paragraphs[0]
        fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
        r1 = fp.add_run("Page ")
        r1.font.name = "Calibri"; r1.font.size = Pt(8.5); r1.font.color.rgb = RGBColor(100, 110, 125)
        for fld_name, sep in [("PAGE", " of "), ("NUMPAGES", "")]:
            fld = OxmlElement("w:fldSimple")
            fld.set(qn("w:instr"), fld_name)
            fp._p.append(fld)
            if sep:
                rs = fp.add_run(sep)
                rs.font.name = "Calibri"; rs.font.size = Pt(8.5); rs.font.color.rgb = RGBColor(100, 110, 125)


def set_cell_shading(cell, fill_hex: str):
    shading = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>')
    cell._tc.get_or_add_tcPr().append(shading)


def set_cell_margins(cell, top=42, bottom=42, left=70, right=70):
    tcPr = cell._tc.get_or_add_tcPr()
    tcMar = parse_xml(
        f'<w:tcMar {nsdecls("w")}>'
        f'<w:top w:w="{top}" w:type="dxa"/><w:bottom w:w="{bottom}" w:type="dxa"/>'
        f'<w:left w:w="{left}" w:type="dxa"/><w:right w:w="{right}" w:type="dxa"/>'
        f'</w:tcMar>'
    )
    tcPr.append(tcMar)


def set_row_repeat_header(row):
    trPr = row._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:tblHeader"))


def set_row_cant_split(row):
    trPr = row._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:cantSplit"))


def set_table_borders(table):
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="single" w:sz="8" w:space="0" w:color="153866"/>'
        '<w:bottom w:val="single" w:sz="8" w:space="0" w:color="153866"/>'
        '<w:insideH w:val="single" w:sz="4" w:space="0" w:color="D0D7DE"/>'
        '<w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>'
        '</w:tblBorders>'
    )
    tblPr.append(borders)


def add_heading(doc, text: str, level: int = 1):
    h = doc.add_heading(text, level=level)
    h.paragraph_format.keep_with_next = True
    for run in h.runs:
        run.font.name = "Calibri"
        run.font.color.rgb = RGBColor(21, 56, 102) if level == 1 else RGBColor(0, 110, 102)
    return h


def add_p(doc, text: str, ct: CitationTracker = None, bold_prefix: str = None, space_after: int = 6,
          italic: bool = False, font_sz: float = 10.5):
    if ct is not None:
        text = ct.resolve(text)
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.line_spacing = 1.15
    if bold_prefix:
        r0 = p.add_run(bold_prefix)
        r0.bold = True
        r0.font.name = "Calibri"
        r0.font.size = Pt(font_sz)
    r = p.add_run(text)
    r.font.name = "Calibri"
    r.font.size = Pt(font_sz)
    r.italic = italic
    return p


def add_eq(doc, segments: list, eq_num: str):
    """Render publication-grade equation with proper Cambria Math subscripts/superscripts."""
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(4)
    p.paragraph_format.space_after = Pt(6)
    for seg in segments:
        if isinstance(seg, str):
            rn = p.add_run(seg)
            rn.font.name = "Cambria Math"
            rn.font.size = Pt(10.5)
        else:
            txt, mode = seg
            rn = p.add_run(txt)
            rn.font.name = "Cambria Math"
            rn.font.size = Pt(10.5)
            if mode == "sub":
                rn.font.subscript = True
            elif mode == "sup":
                rn.font.superscript = True
            elif mode == "i":
                rn.italic = True
            elif mode == "b":
                rn.bold = True
    r2 = p.add_run(f"      ({eq_num})")
    r2.bold = True
    r2.font.name = "Calibri"
    r2.font.size = Pt(10.0)
    r2.font.color.rgb = RGBColor(21, 56, 102)


def add_code_box(doc, title: str, lines: list):
    tbl = doc.add_table(rows=2, cols=1)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_table_borders(tbl)
    set_row_repeat_header(tbl.rows[0])
    set_row_cant_split(tbl.rows[0])
    set_row_cant_split(tbl.rows[1])
    c0 = tbl.rows[0].cells[0]
    c0.text = ""
    set_cell_margins(c0, 50, 50, 90, 90)
    r0 = c0.paragraphs[0].add_run(title)
    r0.bold = True
    r0.font.name = "Calibri"
    r0.font.size = Pt(10.0)
    r0.font.color.rgb = RGBColor(255, 255, 255)
    set_cell_shading(c0, "153866")

    c1 = tbl.rows[1].cells[0]
    c1.text = ""
    set_cell_margins(c1, 60, 60, 90, 90)
    set_cell_shading(c1, "F6F8FA")
    for idx, ln in enumerate(lines):
        par = c1.paragraphs[0] if idx == 0 else c1.add_paragraph()
        par.paragraph_format.space_after = Pt(1.8)
        par.paragraph_format.line_spacing = 1.06
        rn = par.add_run(ln)
        rn.font.name = "Consolas"
        rn.font.size = Pt(8.4)
    doc.add_paragraph().paragraph_format.space_after = Pt(4)


def add_styled_table(doc, title: str, headers: list, rows: list, font_sz: float = 8.1,
                     footnote: str = None, highlight_uni: bool = True):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(8)
    p.paragraph_format.space_after = Pt(3)
    p.paragraph_format.keep_with_next = True
    r = p.add_run(title)
    r.bold = True
    r.font.name = "Calibri"
    r.font.size = Pt(9.8)
    r.font.color.rgb = RGBColor(21, 56, 102)

    tbl = doc.add_table(rows=1 + len(rows), cols=len(headers))
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_table_borders(tbl)
    set_row_repeat_header(tbl.rows[0])
    set_row_cant_split(tbl.rows[0])

    for ci, h_txt in enumerate(headers):
        cell = tbl.rows[0].cells[ci]
        cell.text = ""
        set_cell_margins(cell, 48, 48, 65, 65)
        run = cell.paragraphs[0].add_run(str(h_txt))
        run.bold = True
        run.font.name = "Calibri"
        run.font.size = Pt(font_sz + 0.2)
        run.font.color.rgb = RGBColor(255, 255, 255)
        set_cell_shading(cell, "153866")

    for ri, row in enumerate(rows):
        set_row_cant_split(tbl.rows[ri + 1])
        bg = "F4F7FA" if ri % 2 == 1 else "FFFFFF"
        is_hi = highlight_uni and any(("UniMIC-ESM2" in str(x)) or ("+ w_prog_ess" in str(x)) for x in row[:3])
        if is_hi:
            bg = "E6F4F1"
        for ci, val in enumerate(row):
            cell = tbl.rows[ri + 1].cells[ci]
            cell.text = ""
            set_cell_margins(cell, 38, 38, 65, 65)
            run = cell.paragraphs[0].add_run(str(val))
            run.font.name = "Calibri"
            run.font.size = Pt(font_sz)
            if is_hi:
                run.bold = True
            set_cell_shading(cell, bg)

    if footnote:
        pf = doc.add_paragraph()
        pf.paragraph_format.space_before = Pt(2)
        pf.paragraph_format.space_after = Pt(6)
        rf = pf.add_run(footnote)
        rf.italic = True
        rf.font.name = "Calibri"
        rf.font.size = Pt(8.5)
        rf.font.color.rgb = RGBColor(70, 80, 95)
    else:
        doc.add_paragraph().paragraph_format.space_after = Pt(4)


def add_figure(doc, img_path: Path, caption: str):
    p_img = doc.add_paragraph()
    p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_img.paragraph_format.space_before = Pt(6)
    p_img.paragraph_format.space_after = Pt(3)
    p_img.paragraph_format.keep_with_next = True
    p_img.add_run().add_picture(str(img_path), width=Inches(6.45))
    p_cap = doc.add_paragraph()
    p_cap.paragraph_format.space_after = Pt(8)
    r = p_cap.add_run(caption)
    r.italic = True
    r.font.name = "Calibri"
    r.font.size = Pt(9.0)
    r.font.color.rgb = RGBColor(55, 65, 78)


def build_main_manuscript():
    doc = Document()
    ct = CitationTracker(REF_DB)
    for sec in doc.sections:
        sec.top_margin = Inches(0.85)
        sec.bottom_margin = Inches(0.85)
        sec.left_margin = Inches(0.95)
        sec.right_margin = Inches(0.95)
        add_page_number_footer(sec, "UniMIC-ESM2: Drug-Catalog-Free Conformal MIC Prediction")

    # === TITLE PAGE ===
    p_t = doc.add_paragraph()
    p_t.paragraph_format.space_after = Pt(8)
    rt = p_t.add_run(
        "UniMIC-ESM2: Drug-Catalog-Free Protein Language Model Homology Graphs with Self-Decoupled Core Filtering, "
        "Threshold-Geometry Regularization, and Covariate-Shift Conformal MIC Prediction Across Bacterial Genera, "
        "Orders, and Continents"
    )
    rt.bold = True
    rt.font.name = "Calibri"
    rt.font.size = Pt(15.5)
    rt.font.color.rgb = RGBColor(21, 56, 102)

    add_p(doc, "[First Author Name]¹, [Co-Author Names]¹*", bold_prefix="Authors: ", space_after=2, font_sz=10.0)
    add_p(doc, "¹[Department / Institution, City, Country]. *Corresponding author: [email@institution.edu]; ORCID: [0000-0000-0000-0000].",
          bold_prefix="Affiliations: ", space_after=3, font_sz=9.5, italic=True)
    add_p(doc, "UniMIC-ESM2: Drug-Catalog-Free Conformal MIC Prediction", bold_prefix="Running Title: ", space_after=2, font_sz=9.8)
    add_p(doc, "Original Research Article — Computational Microbiology, Genomic Surveillance & Trustworthy AI",
          bold_prefix="Article Type: ", space_after=2, font_sz=9.8)
    add_p(doc, "Antimicrobial resistance; Minimum inhibitory concentration (MIC); Protein language models (ESM-2); "
               "Censored cumulative-logit regression; Weighted conformal prediction; Core-accessory decoupling; "
               "Enterobacterales; Acinetobacter baumannii.",
          bold_prefix="Keywords: ", space_after=8, font_sz=9.8)

    # === RESEARCH HIGHLIGHTS (STRICTLY <= 85 CHARS PER BULLET — ELSEVIER ENGINEERING REQUIREMENT) ===
    add_heading(doc, "Research Highlights", level=1)
    highlights = [
        "• Drug-catalog-free ESM-2 graph yields 2.12% VME & 4/5 unseen gene-family transfer.",
        "• SelfCoreDecouple hits 225/225 (100%) chromosomal core precision across 3 orders.",
        "• SelfTau and w_prog_ess lift 4-continent coverage from 76.5% to 90.5% (+0.93 nats).",
        "• Modular QRDR/Porin features add +0.404 nats on future 2013–2022 E. coli shift.",
        "• Leads LL across 5 genera & 3 orders (26,780 MICs), incl. CRAB & P. aeruginosa.",
    ]
    for hl in highlights:
        clean_len = len(hl.lstrip("• ").strip())
        assert clean_len <= 85, f"Highlight exceeds 85 chars ({clean_len}): {hl}"
        add_p(doc, hl, space_after=3)

    # === ABSTRACT (STRICTLY <= 280 WORDS) ===
    add_heading(doc, "Abstract", level=1)
    abstract_txt = (
        "Genomic antimicrobial susceptibility prediction offers a rapid complement to culture-based surveillance, yet "
        "current frameworks face five bottlenecks: reliance on manual gene-to-drug catalogs that fail on unseen "
        "resistance families; binary susceptible/resistant (S/R) outputs discarding censored quantitative minimum "
        "inhibitory concentration (MIC) bounds and uncertainty; collision between ubiquitous chromosomal core orthologs "
        "and acquired plasmid genes; cutpoint degeneracy across asymmetric commercial AST panels; and covariate-shift "
        "miscalibration across lineages, bacterial orders, and continents. Through ten consecutive preregistered, "
        "falsifiable rounds (HAV–HBE; 96 prospective predictions), we develop UniMIC-ESM2—a drug-mapping catalog-free "
        "censored ordinal MIC framework uniting an ESM-2 150M protein homology graph, source-free unsupervised "
        "core-accessory decoupling (SelfCoreDecouple), nested cross-validated transfer (AdaptiveTransfer), source-free "
        "2-fold dilution spacing regularization (SelfTau), and prognostic-score ESS-floored conformal calibration "
        "(w_prog_ess). Validated blindly across 26,780 external broth-dilution MICs spanning five genera and three "
        "bacterial orders (Salmonella enterica, Escherichia coli, Klebsiella pneumoniae, WHO Priority-1 CRAB Acinetobacter "
        "baumannii, and Pseudomonas aeruginosa; 669 RefSeq proteins), UniMIC-ESM2 achieves 2.12% VME (46/2,172; 97.88% "
        "resistant sensitivity, 83.05% susceptible clearance), 0.9847 AUROC, 91.51% coverage, and −0.9606 LL on 10 unseen "
        "Salmonella serovars—beating fair unweighted GBDT, RF, MLP, 3-mer, and ESM-2-GBDT (p = 2.94×10⁻⁸–0.0213) with "
        "20–23× fewer VMEs. SelfCoreDecouple achieves 100% precision (225/225 chromosomal loci, 0 carbapenemase FPs) "
        "across three orders; SelfTau and w_prog_ess restore 4-continent coverage from 76.48% to 90.50%; modular "
        "QRDR/porin features add +0.404 nats on future 2013–2022 E. coli; and UniMIC-ESM2 ranks first in LL on 6-drug "
        "CRAB A. baumannii (89.9% coverage) and 3rd-order P. aeruginosa (91.1% coverage). We position UniMIC-ESM2 for "
        "genomic surveillance and risk triage with periodic 50-isolate local recalibration."
    )
    assert len(abstract_txt.split()) <= 280, f"Abstract too long: {len(abstract_txt.split())} words"
    add_p(doc, abstract_txt)

    # === 1. INTRODUCTION ===
    add_heading(doc, "1. Introduction", level=1)
    add_p(
        doc,
        "Antimicrobial resistance (AMR) was directly responsible for an estimated 1.27 million global deaths in 2019 and "
        "associated with nearly 5 million deaths annually, with Gram-negative pathogens in Enterobacterales (Escherichia coli, "
        "Klebsiella pneumoniae, Salmonella enterica) and non-fermenters such as Acinetobacter baumannii occupying the highest "
        "tiers of the World Health Organization Bacterial Priority Pathogens List [@murray2022, @who2024]. Culture-based broth "
        "microdilution remains the clinical reference standard for determining minimum inhibitory concentrations (MICs), yet "
        "requires 24–72 hours after isolation and varies widely across laboratories in dilution ladders, censoring boundaries, "
        "and clinical breakpoint standards (CLSI vs EUCAST) [@ellington2017, @clsi2024, @eucast2024]. Whole-genome sequencing "
        "(WGS) enables direct genotype-to-phenotype surveillance, and curated databases including AMRFinderPlus/NDARO "
        "[@feldgarden2021], ResFinder [@bortolaia2020], CARD/RGI [@alcock2023], and PointFinder [@zankari2017] provide "
        "high-precision lookup of established determinants. However, rule-based catalogs are inherently brittle when "
        "confronted with novel resistance gene families, remote sequence homologs, or newly emerging cross-species plasmids, "
        "and they emit deterministic qualitative flags rather than calibrated quantitative MIC distributions [@ellington2017, @feldgarden2021].",
        ct=ct,
    )
    add_p(
        doc,
        "Machine-learning pipelines have sought to bridge this gap using nucleotide k-mers with gradient-boosted decision trees "
        "(XGBoost/LightGBM) [@nguyen2019, @nguyen2018, @hicks2019, @ke2017], random forests [@pataki2020, @ren2022, @breiman2001], "
        "deep neural networks [@arango2018], and more recently large language models (LLMs) [@you2025]. In particular, You et al. "
        "(Engineering 2025) developed a predictive platform combining chi-square and conditional mutual information maximization "
        "(CMIM) feature selection, quantum-enhanced QSMOTEN oversampling, and a LoRA-tuned Qwen2 model (SARPLLM) to predict "
        "binary S/R phenotypes across 1,167 near-clonal Salmonella enterica serovar Typhimurium isolates and five antibiotics "
        "[@you2025]. While demonstrating the promise of language-model representations for AMR genomics, binary classification "
        "within a single near-clonal serovar leaves five critical engineering and statistical bottlenecks unresolved for "
        "multi-hospital surveillance and clinical triage:",
        ct=ct,
    )
    add_p(
        doc,
        "First, clinical broth microdilution produces censored ordinal outcomes—exact two-fold dilutions alongside left-censored "
        "(≤ c) and right-censored (≥ c) bounds—that depend strongly on the commercial AST card employed by each laboratory. "
        "Collapsing censored MICs into binary S/R labels discards sub-breakpoint escalation signals and prevents clinicians from "
        "distinguishing borderline isolates from high-level multidrug-resistant (MDR) clones [@nguyen2019, @mccullagh1980, @agresti2010]. "
        "Conversely, training unconstrained tree or ordinal models on exact readings alone discards up to 91% of hospital records "
        "(as observed in clinical A. baumannii cohorts), whereas naive cumulative-binary tree ensembles trained with class "
        "reweighting distort extreme-cutpoint probabilities, and unweighted tree ensembles suffer catastrophic very major errors "
        "(VMEs, calling resistant isolates susceptible) under class imbalance.",
        ct=ct,
    )
    add_p(
        doc,
        "Second, eliminating manually curated gene-to-drug mapping tables—which require continuous expert curation as new "
        "β-lactamase, aminoglycoside-modifying, and phenicol-efflux variants emerge—demands protein representations that "
        "capture remote structural and functional homology directly from amino-acid sequences. Evolutionary-scale protein "
        "language models such as ESM-2 [@lin2023, @rives2021, @meier2021], complemented by chemical foundation models such as "
        "ChemBERTa-2 [@ahmad2022] for molecular cross-attention, encode catalytic fold similarity far beyond local k-mer overlap, "
        "enabling drug-mapping catalog-free MIC predictors that generalize zero-shot to unseen gene families while relying "
        "solely on standard automated RefSeq/NDARO open-reading-frame (ORF) protein detection [@feldgarden2021, @olson2023].",
        ct=ct,
    )
    add_p(
        doc,
        "Third, deploying protein-homology graphs across bacterial genera exposes an overlooked evolutionary failure mode: "
        "intrinsic, species-core chromosomal orthologs that share high structural similarity with acquired plasmid resistance "
        "determinants yet remain transcriptionally silent or weakly expressed under wild-type promoters. A textbook example is "
        "E. coli chromosomal blaEC (AmpC), present in >95% of susceptible and resistant E. coli isolates [@jacoby2009, @tracz2007] "
        "and sitting at 0.94–0.96 ESM-2 cosine similarity to plasmid-borne blaCMY-2 in Salmonella. Without separating ubiquitous "
        "core orthologs from acquired accessory genes, homology pooling falsely transfers plasmid resistance weights onto nearly "
        "every susceptible E. coli isolate—crippling both zero-shot cross-genus transfer and single-species from-scratch training.",
        ct=ct,
    )
    add_p(
        doc,
        "Fourth, cross-genus and cross-continent deployment entails two coupled distribution shifts: biological mechanism shift "
        "(e.g., hospital MDR K. pneumoniae carbapenemases blaKPC, blaNDM, and blaOXA-48 absent from Salmonella [@wyres2020, @munoz2013], "
        "or cross-order divergence to WHO Priority-1 A. baumannii [@hamidian2019]) and commercial AST panel shift (e.g., European "
        "nalidixic acid panels left-censored at ≤ 4 mg/L versus North American NARMS panels resolving 1–2 mg/L; Southeast Asian "
        "K. pneumoniae panels heavily right-censored at ≥ 32 mg/L versus broad European dilution ladders). Unregularized ordinal "
        "cutpoints trained on narrow panels drive unobserved dilution intervals to zero probability, triggering severe "
        "log-likelihood explosions upon transfer to wider panels and collapsing unweighted conformal coverage below 20%.",
        ct=ct,
    )
    add_p(
        doc,
        "Fifth, standard conformal prediction guarantees finite-sample coverage only under exchangeability "
        "[@vovk2022, @angelopoulos2023, @romano2020, @lei2018]. Weighted conformal prediction addresses covariate shift via "
        "importance ratios [@tibshirani2019, @barber2023], yet high-dimensional genomic density ratios suffer severe Kish "
        "effective sample size (ESS) collapse [@kish1965], causing conformal intervals to abstain excessively or fail coverage "
        "when moving across unseen serovars, continents, or years.",
        ct=ct,
    )
    add_p(
        doc,
        "Building on our prior cross-serovar censored conformal baseline (BoDuDoanMIC), we resolve all five bottlenecks in "
        "UniMIC-ESM2—a unified, analytically tractable, drug-mapping catalog-free framework developed through ten strictly "
        "preregistered, falsifiable experimental rounds (HAV–HBE; 96 prospective hypotheses). Rather than claiming standalone "
        "FDA clinical AST replacement [@fda2009]—which mandates VME ≤ 1.5%, essential agreement (EA) ≥ 90%, and complete "
        "regulatory/porin/SNP modeling—we establish UniMIC-ESM2 as a rigorous genomic surveillance and uncertainty-quantified "
        "risk-triage architecture validated across 26,780 unique blind external broth-dilution MICs spanning five bacterial "
        "genera, three bacterial orders (Enterobacterales, Moraxellales, and Pseudomonadales), four real cross-continent "
        "deployments, prospective multi-year temporal splits, modular QRDR/porin extensions, and controlled causal "
        "panel-narrowing ablations.",
        ct=ct,
    )

    # === 2. MATERIALS AND METHODS ===
    add_heading(doc, "2. Materials and Methods", level=1)

    add_heading(doc, "2.1. Multi-Genus, Multi-Order, and Multi-Continent External Validation Cohorts", level=2)
    add_p(
        doc,
        "All phenotypic MIC records and genomic protein annotations were retrieved from BV-BRC (PATRIC) [@olson2023] under "
        "strict laboratory-provenance filters aligned with TRIPOD+AI [@collins2024] and DOME-ML [@walsh2021] reporting "
        "standards (Table 1): (i) evidence strictly equal to 'Laboratory Method' (100% exclusion of computationally imputed "
        "AMR records); (ii) measurement_unit strictly equal to 'mg/L' with explicit exclusion of mislabeled 'Disk diffusion' "
        "entries (removing 184 disk-diffusion rows from raw E. coli records); (iii) deterministic deduplication of conflicting "
        "isolate-drug measurements; and (iv) strict BioSample deduplication so each external genome represents a distinct "
        "biological isolate. The source training cohort comprised eight Salmonella enterica serovars (Anatum, Enteritidis, "
        "Heidelberg, Infantis, Kentucky, Montevideo, Newport, and Saintpaul; 1,677 genomes, 11,563 broth-dilution MICs, 868 "
        "[7.5%] resistant across seven CLSI antibiotics: amoxicillin/clavulanic acid [AUG], cefoxitin [FOX], chloramphenicol "
        "[CHL], ciprofloxacin [CIP], gentamicin [GEN], nalidixic acid [NAL], and sulfisoxazole [FIS]). Blind external "
        "validation spanned 26,780 unique dilution MICs across an 11-fold resistance-prevalence shift (7.5% to 83.0%) over five "
        "independent cohorts (4,503 unique genomes): (1) 10 unseen Salmonella serovars (2,120 genomes, 14,683 MICs, 2,172 [14.8%] resistant); "
        "(2) Escherichia coli (taxon 562; 600 unique-BioSample genomes, 2,944 dilution MICs, 901 [30.6%] resistant; 68.1% "
        "non-US by MIC record and 77.7% non-US by genome across UK, Canada, Germany, Denmark, Zimbabwe, France, etc.; CLSI + "
        "EUCAST); (3) multidrug-resistant hospital Klebsiella pneumoniae (taxon 573; 600 genomes, 2,400 MICs, 1,580 [65.8%] "
        "resistant; 97.3% non-US led by Vietnam, UK, Thailand, Italy, and Greece); and (4) cross-order WHO Critical Priority-1 "
        "Acinetobacter baumannii (taxon 470, order Moraxellales—completely outside Enterobacterales; 500 genomes, 1,000 dilution "
        "MICs across CLSI M100 agents GEN [S ≤ 4, R ≥ 16 mg/L] and CIP [S ≤ 1, R ≥ 4 mg/L]; 830 [83.0%] resistant; 37.0% "
        "non-US; 91.0% censored with 90 exact reads [54 GEN, 36 CIP]), expanded in Round HBE to a 6-drug CRAB cohort "
        "(600 genomes, 3,170 MICs across imipenem, meropenem, ceftazidime, tobramycin, amikacin, and gentamicin; 828 exact "
        "reads; deduplicated 7-drug union: 683 genomes, 3,753 MICs, 881 exact); and (5) third bacterial order WHO Priority "
        "Pseudomonas aeruginosa (taxon 287, order Pseudomonadales; 500 unique-BioSample genomes, 3,000 MICs across meropenem, "
        "imipenem, ceftazidime, cefepime, amikacin, and ciprofloxacin; 1,490 exact reads [49.7%]; 1,422 [47.4%] resistant; "
        "78.8% non-US). Automated NDARO sp_gene annotation across all five genera yielded a 669-protein RefSeq universe "
        "(179 Salmonella, 183 E. coli/K. pneumoniae, 130 A. baumannii [HBC], and 177 additional A. baumannii/P. aeruginosa "
        "proteins [HBE], all embedded once with frozen ESM-2 150M).",
        ct=ct,
    )

    add_styled_table(
        doc,
        "Table 1. Multi-genus, multi-order, and multi-continent cohort characteristics (TRIPOD+AI / DOME-ML summary).",
        ["Cohort (Role)", "Order / Taxon", "Genomes", "Total MICs", "Exact / Left / Right", "Resistant (%)", "Years", "Non-US*", "New RefSeq Proteins"],
        [
            ["S. enterica (Train, 8 sv)", "Enterobacterales (28901)", "1,677", "11,563", "7,728 / 3,140 / 695", "868 (7.5%)", "2002–2016", "US NARMS", "179 (source universe)"],
            ["S. enterica (Ext, 10 unseen sv)", "Enterobacterales (28901)", "2,120", "14,683", "8,967 / 3,826 / 1,890", "2,172 (14.8%)", "2002–2016", "US NARMS", "0 (shared 179)"],
            ["E. coli (Blind Cross-Genus)", "Enterobacterales (562)", "600", "2,944", "1,668 / 623 / 653", "901 (30.6%)", "2001–2022", "68.1% (77.7%)", "183 (shared w/ K. pn.)"],
            ["K. pneumoniae (Blind MDR)", "Enterobacterales (573)", "600", "2,400", "935 / 264 / 1,201", "1,580 (65.8%)", "2001–2016", "97.3% (97.3%)", "(included in 183)"],
            ["A. baumannii (Order 2; 7 drugs†)", "Moraxellales (470)", "683", "3,753", "881 / 643 / 2,229", "2,360 (62.9%)", "2000–2017", "24.6–37.0%", "130 (HBC) + part of 177"],
            ["P. aeruginosa (Order 3; 6 drugs)", "Pseudomonadales (287)", "500", "3,000", "1,490 / 440 / 1,070", "1,422 (47.4%)", "2004–2021", "78.8% (78.8%)", "177 (HBE Abau6 + Paer6)"],
            ["Total Blind External Validation", "5 Genera, 3 Orders", "4,503", "26,780", "13,941 / 5,796 / 7,043", "8,435 (31.5%)", "2000–2022", "Multi-continent", "669 total universe"],
        ],
        font_sz=7.5,
        footnote="*Non-US proportions reported as % of MIC rows (% of unique-BioSample genomes). †A. baumannii deduplicated union combines the 2-drug cross-order cohort (GEN+CIP, 500 genomes, 1,000 MICs, 90 exact) and the expanded 6-drug CRAB cohort (IMP/MEM/CAZ/TOB/AMK/GEN, 600 genomes, 3,170 MICs, 828 exact). All records strictly passed Laboratory Method and mg/L broth-dilution filters (0% imputed AMR, 0% Disk diffusion).",
        highlight_uni=False,
    )

    add_heading(doc, "2.2. Drug-Catalog-Free ESM-2 150M Protein Homology Graph Operator", level=2)
    add_p(
        doc,
        "We carefully distinguish automated ORF detection from manual drug-mapping catalogs: standard genome annotation "
        "(NDARO/RefSeq sp_gene) identifies candidate AMR protein accessions present in each assembly, whereas UniMIC-ESM2 uses "
        "ZERO manual gene-to-drug tables, ZERO curated allele-grouping rules (eliminating both P1a and alB from BoDuDoanMIC), "
        "and ZERO gene-name string parsing. Every unique RefSeq protein u in the 669-protein universe is embedded once using "
        "frozen facebook/esm2_t30_150M_UR50D [@lin2023] by mean-pooling final-layer residue states (640 dimensions, excluding "
        "BOS/EOS tokens, truncated safely at 1,498 residues). For auxiliary zero-shot protein-to-drug scoring (ESM-2 35M "
        "ResCrossAttn in Round HAV), per-residue ESM-2 states cross-attend against frozen ChemBERTa-2 77M antibiotic SMILES "
        "embeddings [@ahmad2022]. In the primary UniMIC-ESM2 homology operator, given any training protein index set V_tr, we "
        "center embeddings strictly on training proteins to prevent test leakage, normalize to unit length, and construct the "
        "thresholded cosine homology matrix A_hom ∈ ℝ^(P×|V_tr|) with threshold τ_hom = 0.85:",
        ct=ct,
    )
    add_eq(doc, [
        ("e", "i"), ("u", "sub"), ("norm", "sup"), " = (", ("e", "i"), ("u", "sub"), " − ",
        ("μ", "i"), ("tr", "sub"), ") / ‖", ("e", "i"), ("u", "sub"), " − ", ("μ", "i"), ("tr", "sub"), "‖", ("2", "sub"),
        ",      ", ("A", "i"), ("hom", "sub"), "[", ("u", "i"), ", ", ("v", "i"), "] = 𝟙[", ("u", "i"), " = ", ("v", "i"),
        "] + 𝟙[", ("u", "i"), " ≠ ", ("v", "i"), "] · ", ("c", "i"), ("uv", "sub"), " · 𝟙[", ("c", "i"), ("uv", "sub"),
        " ≥ ", ("τ", "i"), ("hom", "sub"), "]"
    ], "1")
    add_p(
        doc,
        "where c_uv = ⟨e_u^norm, e_v^norm⟩ and μ_tr = (1/|V_tr|) ∑_{v ∈ V_tr} e_v. To prevent large allelic cliques from "
        "diluting single-gene effect sizes (a pathology diagnosed in our earlier GNN ablation, Round HAU), each training column "
        "v is scaled by its inverse square-root clique degree d_v = max(∑_{w ∈ V_tr} A_hom[w, v], 1), and genome i carrying "
        "protein set P_i is mapped via degree-normalized max-pooling:",
    )
    add_eq(doc, [
        ("X̃", "i"), "[", ("i", "i"), ", ", ("v", "i"), "] = ", ("d", "i"), ("v", "sub"), ("−1/2", "sup"),
        " · max", ("u ∈ P_i", "sub"), " ", ("A", "i"), ("hom", "sub"), "[", ("u", "i"), ", ", ("v", "i"), "],      ",
        ("η", "i"), ("i", "sub"), " = ", ("X̃", "i"), ("[i, :]", "sub"), ("⊤", "sup"), ("β", "i")
    ], "2")
    add_p(
        doc,
        "Max-pooling ensures that an isolate carrying a single unseen homolog u (e.g., cmlA1 with cosine 0.950 to floR, or "
        "blaFOX with cosine > 0.85 to blaCMY-2) activates training node v without clique-size dilution.",
    )

    add_heading(doc, "2.3. Source-Free Unsupervised Core-Accessory Decoupling (SelfCoreDecouple)", level=2)
    add_p(
        doc,
        "To prevent ubiquitous, species-intrinsic chromosomal orthologs (e.g., E. coli blaEC, K. pneumoniae SHV/OKP/LEN/FosA/RND) "
        "from bleeding homology mass onto rare acquired plasmid nodes (e.g., blaCMY-2), we introduce SelfCoreDecouple—an "
        "algorithm requiring ZERO source-species knowledge, ZERO MIC labels, and ZERO gene names. Given an unlabeled target "
        "genome protein-presence matrix X_unlab ∈ {0, 1}^(N_u×P) with present protein set V_pres, we center and normalize ESM-2 "
        "embeddings on V_pres to obtain cosine matrix C_unlab and define the tight allelic core indicator:",
    )
    add_eq(doc, [
        ("N", "i"), ("tight", "sub"), "(", ("u", "i"), ") = {", ("w", "i"), " ∈ ", ("V", "i"), ("pres", "sub"),
        " : ", ("C", "i"), ("unlab", "sub"), "[", ("u", "i"), ", ", ("w", "i"), "] ≥ ", ("τ", "i"), ("tight", "sub"),
        "},    ", ("I", "i"), ("core", "sub"), "(", ("u", "i"), ") = 𝟙[(1/", ("N", "i"), ("u", "sub"), ") ∑",
        ("i=1..N_u", "sub"), " 𝟙[∃ ", ("w", "i"), " ∈ ", ("N", "i"), ("tight", "sub"), "(", ("u", "i"), ") : ",
        ("X", "i"), ("unlab", "sub"), "[", ("i", "i"), ", ", ("w", "i"), "] = 1] ≥ ", ("p", "i"), ("core", "sub"), "]"
    ], "3")
    add_p(
        doc,
        "with defaults τ_tight = 0.97 (capturing allelic variants of the same chromosomal locus while separating distinct "
        "homologs at 0.85–0.96 such as blaEC vs blaCMY-2) and p_core = 0.80. We symmetrically sever all cross-partition edges "
        "between core and accessory proteins while preserving self-edges and within-partition homology:",
    )
    add_eq(doc, [
        ("A", "i"), ("dec", "sub"), "[", ("u", "i"), ", ", ("v", "i"), "] = ",
        ("A", "i"), ("hom", "sub"), "[", ("u", "i"), ", ", ("v", "i"), "] · 𝟙[",
        ("I", "i"), ("core", "sub"), "(", ("u", "i"), ") = ", ("I", "i"), ("core", "sub"), "(", ("v", "i"), ")]"
    ], "4")
    add_p(
        doc,
        "When adapting or training on target labels, degree scaling d_v^(−1/2) is recomputed on A_dec; in zero-shot deployment "
        "with frozen source weights β_Sal, the source scale is preserved. Crucially, SelfCoreDecouple never deletes core "
        "proteins from target training—it solely blocks core-to-accessory homology contamination.",
    )

    add_heading(doc, "2.4. Censored Cumulative-Logit Likelihood and Source-Free Spacing Prior (SelfTau)", level=2)
    add_p(
        doc,
        "For an antibiotic with K ordered log₂-MIC grid levels m₀ < m₁ < … < m_{K−1}, the proportional-odds cumulative "
        "logit model [@mccullagh1980, @agresti2010] parameterizes strictly ordered cutpoints τ₀ < τ₁ < … < τ_{K−2} via "
        "unconstrained vector θ = (θ₀, …, θ_{K−2}) with τ₀ = θ₀ and τ_k = θ₀ + ∑_{m=1..k} softplus(θ_m), yielding "
        "S_{i,k} = P(Y_i ≤ k | X_i) = σ(τ_k − η_i). Every exact (k_i = 0), left-censored (k_i = 1, ≤ m_{j_i}), and "
        "right-censored (k_i = 2, > m_{j_i}) isolate contributes exact interval likelihood:",
        ct=ct,
    )
    add_eq(doc, [
        ("L", "i"), ("cens", "sub"), "(", ("β", "i"), ", ", ("θ", "i"), ") = − ∑", ("i=1..N", "sub"), " ",
        ("w", "i"), ("i", "sub"), " · log(𝟙[", ("k", "i"), ("i", "sub"), " = 0](", ("S", "i"), ("i,j_i", "sub"), " − ",
        ("S", "i"), ("i,j_i−1", "sub"), ") + 𝟙[", ("k", "i"), ("i", "sub"), " = 1]", ("S", "i"), ("i,j_i", "sub"),
        " + 𝟙[", ("k", "i"), ("i", "sub"), " = 2](1 − ", ("S", "i"), ("i,j_i", "sub"), "))"
    ], "5")
    add_p(
        doc,
        "where S_{i,−1} = 0, S_{i,K−1} = 1, and w_i balances total resistant and susceptible sample mass. When target hospitals "
        "employ narrow commercial panels or small adaptation budgets (n_lab = 20), unobserved intermediate or tail MIC bins "
        "receive zero data gradient, driving softplus(θ_m) → 0 and exploding held-out NLL on wider panels. We resolve this "
        "via a convex source-free 2-fold dilution spacing regularizer (SelfTau) centered at unit logit step r̄ = log(e¹ − 1) "
        "≈ 0.5413 (so softplus(r̄) = 1.0), leaving baseline location θ₀ nearly free (λ_τ₀ = 0.05) to absorb arbitrary "
        "species-level intrinsic MIC shifts while stabilizing relative 2-fold dilution geometry (λ_δ = 2.0):",
    )
    add_eq(doc, [
        ("R", "i"), ("τ", "sub"), ("Self", "sup"), "(", ("θ", "i"), ") = (0.05 / 2) ",
        ("θ", "i"), ("0", "sub"), ("2", "sup"), " + (", ("λ", "i"), ("δ", "sub"), " / 2) ∑", ("m=1..K−2", "sub"),
        " (", ("θ", "i"), ("m", "sub"), " − ", ("r̄", "i"), ")", ("2", "sup")
    ], "6")
    add_p(
        doc,
        "Unlike source-anchored threshold regularization (SalTau, anchoring θ to Salmonella's empirical cutpoints θ_Sal), "
        "SelfTau introduces zero cross-species histogram bias and operates seamlessly on any grid length K (essential when "
        "A. baumannii ciprofloxacin uses a different CLSI grid than Salmonella). All analytic gradients of L_cens + R_β + "
        "R_τ^Self were verified against central finite differences (< 3.6×10⁻⁸ maximum relative error; Gate G0b).",
    )

    add_heading(doc, "2.5. Mechanism-Aware Empirical-Bayes Adaptation (AdaptiveTransfer)", level=2)
    add_p(
        doc,
        "Given n_lab labeled target-species isolates, we expand the feature representation into two decoupled ESM-2 homology "
        "blocks: the Salmonella homology block X_Sal (with source prior β_Sal) and a target-novel homology block X_new "
        "built strictly on target proteins present in the n_lab training set and absent from V_tr^Sal. To eliminate negative "
        "transfer when target resistance is governed by novel mechanisms (e.g., K. pneumoniae carbapenemases) while maximizing "
        "sample efficiency when mechanisms overlap (e.g., E. coli and K. pneumoniae gentamicin), we minimize:",
    )
    add_eq(doc, [
        ("J", "i"), "(", ("β", "i"), ", ", ("θ", "i"), "; ", ("α", "i"), ("0", "sub"), ", ", ("λ", "i"), ("0", "sub"),
        ") = ", ("L", "i"), ("cens", "sub"), "(", ("β", "i"), ", ", ("θ", "i"), ") + (", ("λ", "i"), ("0", "sub"),
        "/2)‖", ("β", "i"), ("Sal", "sub"), " − ", ("α", "i"), ("0", "sub"), ("β", "i"), ("Sal", "sub"), ("prior", "sup"),
        "‖", ("2", "sub"), ("2", "sup"), " + (1/2)‖", ("β", "i"), ("new", "sub"), "‖", ("2", "sub"), ("2", "sup"),
        " + ", ("R", "i"), ("τ", "sub"), ("Self", "sup"), "(", ("θ", "i"), ")"
    ], "7")
    add_p(
        doc,
        "selecting (α₀, λ₀) from {(0.0, 1.0), (1.0, 0.5), (1.0, 2.0), (1.0, 8.0)} strictly via nested 3-fold inner "
        "cross-validation (maximizing censored log-likelihood) inside each outer fold of 5-fold out-of-fold (OOF) conformal "
        "calibration (0% leakage into conformal calibration scores or held-out test isolates; Gate G0c).",
    )

    add_heading(doc, "2.6. Prognostic-Score ESS-Floored Weighted Conformal Prediction (w_prog_ess)", level=2)
    add_p(
        doc,
        "For clinical risk triage we emit both a one-sided upper MIC bound U_i = max{L : F_i(L − 1) ≤ q₁} (calling an isolate "
        "'confident susceptible' when m_{U_i} ≤ log₂(S_max)) using nonconformity score s_i^(1) = F_i(y_i − 1), and a "
        "two-sided prediction set C_i = {k : P_i(k) ≥ 1 − q₂} using score s_i^(2) = 1 − P_i(y_i) at nominal miscoverage "
        "α = 0.10 (90% target coverage). Under covariate shift between calibration distribution P_cal and unlabeled target "
        "test batch P_test, standard genomic density-ratio weighting collapses Kish effective sample size [@tibshirani2019, @kish1965]. "
        "Instead, w_prog_ess estimates symmetric standardized logistic density ratios w_i = P_test(φ_i) / P_cal(φ_i) on the "
        "low-dimensional, drug-specific prognostic vector φ_i = [η_i, P_i(0), …, P_i(K − 1)] (zero manual catalog features) "
        "and tempers weights w_i^β by exact 60-step bisection on β ∈ (0, 1] to enforce an unsupervised Kish ESS ratio "
        "floor ρ_min = 0.15:",
        ct=ct,
    )
    add_eq(doc, [
        ("β", "i"), ("*", "sup"), " = max{", ("β", "i"), " ∈ [0, 1] : (∑", ("i", "sub"), " ",
        ("w", "i"), ("i", "sub"), ("β", "sup"), ")", ("2", "sup"), " / (", ("N", "i"), ("cal", "sub"), " ∑", ("i", "sub"),
        " ", ("w", "i"), ("i", "sub"), ("2β", "sup"), ") ≥ ", ("ρ", "i"), ("min", "sub"), "},    ",
        ("q", "i"), ("α", "sub"), "(", ("x", "i"), ") = Quantile", ("1−α", "sub"), "(∑", ("i", "sub"), " ",
        ("p", "i"), ("i", "sub"), "(", ("x", "i"), ")", ("δ", "i"), ("s_i", "sub"), " + ",
        ("p", "i"), ("n+1", "sub"), "(", ("x", "i"), ")", ("δ", "i"), ("+∞", "sub"), ")"
    ], "8")

    add_code_box(
        doc,
        "Algorithm 1: UniMIC-ESM2 Training, Few-Shot Adaptation, and Calibrated Inference",
        [
            "Input: Frozen ESM-2 150M embeddings E in R^(P x 640); source cohort (X_Sal, y_Sal); unlabeled target pool X_unlab;",
            "       optional n_lab labeled target isolates (X_ad, y_ad); test genome profiles X_te; target level alpha = 0.10.",
            "1. Source Fit (once per drug): Build ESM-2 HomGraph A_Sal (tau_hom = 0.85, Eqs. 1-2); fit (beta_Sal, theta_Sal)",
            "   minimizing L_cens + 0.5||beta||^2 + R_tau^Self(theta) (Eqs. 5-6); collect LOSO OOF scores (s1, s2, phi_cal).",
            "2. Unsupervised Core Decoupling (0% labels): Compute tight core mask I_core on X_unlab (tau_tight = 0.97,",
            "   p_core = 0.80, Eq. 3); sever cross-edges A_dec[u,v] = A[u,v] * 1[I_core(u) = I_core(v)] (Eq. 4).",
            "3. Zero-Shot Deployment (n_lab = 0): Predict (eta_te, P_te) via A_dec; calibrate upper bound U & two-sided set C",
            "   via w_prog_ess (Eq. 8, rho_min = 0.15) using source OOF calibration bundle (s1, s2, phi_cal).",
            "4. Few-Shot Adaptation (n_lab > 0): Build decoupled novel-protein block A_new on target proteins unseen in V_tr^Sal;",
            "   run 5-fold outer OOF conformal loop where each fold selects (alpha0*, lam0*) via inner 3-fold CV (Eq. 7);",
            "   refit on full n_lab; calibrate test predictions via unweighted OOF (in-domain) or w_prog_ess (cross-continent).",
            "Output: Censored MIC distribution P_te, upper bound U_te, confident-S call, and 90%-target prediction set C_te.",
        ],
    )

    add_heading(doc, "2.7. Fair Community ML Baselines, Causal Ablation, Statistics, and Preregistration Audit", level=2)
    add_p(
        doc,
        "To ensure rigorous comparison against standard community ML models (Rounds HBC–HBD), we implemented cumulative "
        "censored-ordinal ensembles of K − 1 binary classifiers for HistGradientBoostingClassifier (LightGBM/XGBoost class [@ke2017]), "
        "RandomForestClassifier [@breiman2001], 2-layer MLPClassifier (64–32 units, L2 regularization α = 1.0), and 3-mer "
        "TruncatedSVD (48d) + GBDT. At each cutpoint m, every training isolate with a known binary outcome relative to m "
        "(exact, left-censored with j ≤ m, or right-censored with j ≥ m) was included, cumulative survival probabilities were "
        "clamped monotonically and floored at 10⁻⁵, and both class-balanced (Round HBC) and fair unweighted (class_weight = None, "
        "Round HBD) variants were evaluated—alongside GBDT on ESM-2 HomGraph to separate representation gains from ordinal-head "
        "gains. Uncertainty was quantified via 2,000-resample 95% bootstrap confidence intervals and two-sided paired Wilcoxon "
        "signed-rank tests. Every experimental round (HAV–HBE, ten rounds total) locked an immutable preregistration protocol "
        "containing numbered falsifiable predictions prior to fitting (96 total tests: 64 passed, 32 failed vs 23.55 expected misses).",
        ct=ct,
    )

    add_heading(doc, "2.8. Modular Chromosomal QRDR/Porin Extension and Multi-Order Expansion", level=2)
    add_p(
        doc,
        "To test whether UniMIC-ESM2's linear-additive ordinal head seamlessly integrates chromosomal point mutations and "
        "porin truncations without altering SelfCoreDecouple, AdaptiveTransfer, SelfTau, or w_prog_ess (Round HBE), we "
        "retrieved four universal Enterobacterales protein families (PGF_03272313 [GyrA], PGF_00057270 [ParC], PGF_00027887 "
        "[OmpF/OmpK35], and PGF_05544637 [OmpC/OmpK36]) across all 1,200 E. coli and K. pneumoniae genomes via BV-BRC "
        "genome_feature and feature_sequence (168/168 unique GyrA/ParC sequences retrieved, 0% MIC label access). Eight "
        "canonical, label-blind binary indicators were extracted directly from conserved QRDR motifs (GyrA HPHGD[S83]..Y[D87], "
        "ParC HPHGD[S80]..Y[E84]; double-mutant GyrA S83+D87) and unsupervised species-median porin length thresholds "
        "(< 85% full length or absent for OmpF/OmpK35 and OmpC/OmpK36, plus dual loss) and appended directly as extra columns "
        "to the target-novel feature block. For novel-drug multi-order benchmarks outside Salmonella's seven training drugs "
        "(6-drug CRAB A. baumannii: IMP, MEM, CAZ, TOB, AMK, GEN; 3rd-order P. aeruginosa: MEM, IMP, CAZ, FEP, AMK, CIP), "
        "UniMIC-ESM2 runs decoupled ESM-2 150M HomGraph + SelfTau + 5-fold OOF conformal on novel antibiotics and full "
        "AdaptiveTransfer on shared agents (GEN, CIP), evaluated over 30 drug-split pairs per species (5 stratified splits, "
        "fixed 50% held-out test set, n_lab ≤ 100) against five fair unweighted baselines.",
    )

    add_styled_table(
        doc,
        "Table 2. Stepwise component ablation isolating the marginal contribution of each UniMIC-ESM2 module.",
        ["Incremental Architecture Stage", "Key Bottleneck Resolved", "Primary Empirical Gain (Verified Blind Test)"],
        [
            ["1. Discrete Protein Linear (179-d)", "Baseline (no homology pooling)", "Sal10: 166 VME (7.64%), 0/5 LOFO family transfer"],
            ["2. + ESM-2 150M HomGraph", "Manual gene-to-drug catalog reliance", "Sal10: 46 VME (2.12%, −72%), 4/5 LOFO transfer; 0.920 Abau ZS AUROC"],
            ["3. + SelfCoreDecouple (0% labels)", "Chromosomal blaEC ↔ blaCMY-2 collision", "E. coli ZS FOX calls 15× (5.2% → 77.5%); AUG 195×; Scratch EA +27–30 pp"],
            ["4. + AdaptiveTransfer (Nested CV)", "Negative transfer on MDR carbapenemases", "Turns off prior 90% on K. pn. FOX; learns blaKPC/NDM-1/OXA-48"],
            ["5. + SelfTau (2-fold spacing prior)", "Narrow AST panel & n = 20 bin collapse", "4-Continent LL −2.289 → −1.355 (NAL +11.85 nats); beats SalTau (−1.465)"],
            ["6. + w_prog_ess (Full UniMIC-ESM2)", "Covariate-shift conformal & Kish collapse", "4-Continent coverage 76.48% → 90.50%; ≥ 90.5% across all 6 core regimes"],
        ],
        font_sz=8.1,
        footnote="All ablation steps evaluated on identical leak-free splits; hyperparameter sensitivity plateaus verified across 5/5 SelfCoreDecouple settings, 16× SelfTau span [0.5, 8.0], and 7× w_prog_ess span [0.05, 0.35] (Supplementary Tables S1–S3). Single-laptop CPU runtimes: 71 s per 130 new ESM-2 proteins; 0.004 s per L-BFGS-B fit; < 0.2 s conformal calibration.",
    )

    # === 3. RESULTS ===
    add_heading(doc, "3. Results", level=1)

    add_heading(doc, "3.1. Drug-Catalog-Free Validation on 10 Unseen Salmonella Serovars and Novel Gene Families", level=2)
    add_p(
        doc,
        "Across 14,683 blind MIC tests (2,172 resistant, 12,511 susceptible) spanning 10 Salmonella serovars absent from training "
        "(Table 3, Figure 1A), ESM-2 150M HomGraph + w_prog_ess (zero manual drug-mapping catalog) achieved 46/2,172 misses "
        "(VME = 2.12%), 72.14% confident susceptible calls, 92.18% two-sided coverage across 62 well-powered serovar-drug "
        "cells (mean width 2.783 dilutions), and −0.9684 held-out censored log-likelihood—dramatically outperforming discrete "
        "protein regression (166 misses, 7.64% VME), amino-acid-shuffled negative controls (167 misses), 3-mer TF-IDF homology "
        "graphs (53 misses), and single-catalog BoDuDoanMIC HAT A (70 misses, 68.26% calls). Integrating source-free SelfTau "
        "directly into Salmonella training (UniMIC-ESM2 Zero-Shot) preserved 46 misses (2.12% VME), tightened mean prediction-set "
        "width to 2.703 dilutions (91.51% coverage), and established a new best held-out log-likelihood (−0.9606; per-drug "
        "breakdown in Supplementary Table S5). Crucially for clinical triage balance, UniMIC-ESM2 achieved 97.88% resistant "
        "sensitivity (catching 2,126/2,172 resistant infections) while confidently clearing 83.05% of susceptible isolates "
        "(10,390/12,511) and deferring only 16.95% of susceptible isolates to confirmatory AST. A drug-catalog-free conjunction "
        "(ESM-2 35M Hom ∩ ResCrossAttn) lowered misses further to 42 (1.93% VME), matching full manual HAT A + alB (41 misses). "
        "Under strict Leave-One-Family-Out (LOFO) testing removing all training instances of an entire resistance gene family "
        "(Figure 1B), ESM-2 transferred 4/5 held-out families (cmlA from floR scaling monotonically +2.87 [8M] → +3.71 [35M] → "
        "+7.06 [150M]; aac(3)-IVa; aac(3)-IId; blaFOX from blaCMY-2 at +8.2) compared with 0/5 for 3-mer homology, discrete "
        "linear, and shuffled controls (only deeply diverged sul3 failed across all methods). On 183 brand-new RefSeq proteins "
        "unseen in all 18 Salmonella serovars (Round HAX), Salmonella-trained ESM-2 35M ResCrossAttn with ChemBERTa-2 drug "
        "embeddings achieved 0.9016 zero-shot AUROC across 1,281 protein-drug pairs (64 causal).",
    )

    t1 = pd.read_csv(B3 / "bang_1_salmonella_catalog_free.csv")
    add_styled_table(
        doc,
        "Table 3. Blind validation on 10 unseen Salmonella serovars (14,683 MICs; 2,172 R) and strict LOFO family transfer.",
        ["Pipeline", "Drug Catalog", "Calls", "Misses", "VME", "Cov (62)", "Width", "LL", "LOFO"],
        [
            [
                METHOD_LABELS.get(r.pipeline, r.pipeline),
                r.catalog.replace("0% Catalog-Free", "None (Drug-Free)"),
                f"{r.calls:.4f}" if pd.notna(r.calls) else "—",
                int(r.misses), f"{r.vme*100:.2f}%",
                f"{r.cov62:.4f}" if pd.notna(r.cov62) else "—",
                f"{r.width:.3f}" if pd.notna(r.width) else "—",
                f"{r.ll:.4f}" if pd.notna(r.ll) else "—",
                str(r.lofo_5),
            ]
            for _, r in t1.iterrows()
        ],
        footnote="Cov (62) and Width (log₂ dilutions) denote macro averages over the 62 serovar-drug cells with ≥ 20 exact MIC reads. LOFO denotes number of strictly held-out resistance gene families transferred zero-shot out of 5. UniMIC-ESM2 Zero-Shot catches 97.88% of resistant isolates while confidently clearing 83.05% of susceptible isolates (16.95% deferred).",
    )
    add_figure(
        doc, B3 / "hinh_1_salmonella_lofo.png",
        "Figure 1. Drug-catalog-free ESM-2 Homology Graph matches manual catalogs on 10 unseen Salmonella serovars (A) and "
        "transfers 4/5 strictly held-out resistance gene families versus 0/5 for 3-mer and discrete baselines (B)."
    )

    add_heading(doc, "3.2. Fair-Calibrated Community ML Baselines and Representation-vs-Classifier Decomposition", level=2)
    add_p(
        doc,
        "Benchmarking against community tree and neural architectures exposed a critical calibration-safety trade-off "
        "(Rounds HBC–HBD; Table 4, Figures 5A and 6A). When trained with per-cutpoint class_weight = 'balanced' (Round HBC), "
        "GBDT and Random Forest distorted extreme-threshold probabilities, inflating held-out NLL (−2.5675 and −2.3382 vs "
        "UniMIC-ESM2 −0.9606; p ≤ 1.46×10⁻¹²) while still incurring 192 and 205 VMEs. Removing class_weight = 'balanced' (fair "
        "unweighted calibration, Round HBD) substantially improved GBDT (−1.1797 LL) and Random Forest (−1.0320 LL), yet "
        "triggered catastrophic clinical safety collapse: unweighted GBDT and Random Forest missed 1,072 (49.36% VME; 50.64% "
        "resistant sensitivity) and 1,073 (49.40% VME; 50.60% sensitivity) resistant isolates out of 2,172—over 23-fold more "
        "very major errors than UniMIC-ESM2 (46 misses, 2.12% VME, 97.88% sensitivity)—while UniMIC-ESM2 STILL statistically "
        "outperformed every fair baseline in held-out LL (GBDT Fair p = 0.0019, 95% CI [+0.059, +0.248]; RF Fair p = 0.0030, "
        "CI [+0.023, +0.149]; MLP Fair p = 0.0213, CI [+0.033, +0.191]; 3-mer GBDT Fair p = 2.94×10⁻⁸; Supplementary Table S4) "
        "and achieved the highest S/R AUROC (0.9847) and F1 (0.7580)."
    )
    add_p(
        doc,
        "To disentangle representation gains from classifier gains, we supplied identical decoupled ESM-2 150M Homology Graph "
        "features to unweighted GBDT (GBDT on ESM-2 HomGraph). On Salmonella 10 serovars, ESM-2 features lifted GBDT S/R AUROC "
        "by +7.1 pp (0.9116 to 0.9823) and reduced misses from 1,072 to 906 (58.29% sensitivity), and on E. coli (n = 100) "
        "raised GBDT EA from 89.4% to 91.5% (AUROC 0.9501, F1 0.8987)—confirming that the ESM-2 Homology Graph independently "
        "elevates tree ensembles. Nevertheless, UniMIC-ESM2 still significantly beat GBDT on ESM-2 HomGraph in LL across all "
        "three benchmarks (Salmonella p = 0.0166; cross-genus few-shot n = 50, 100 p = 2.41×10⁻¹⁷, winning 16/16 fair pairwise "
        "comparisons with all p ≤ 1.52×10⁻¹²; A. baumannii n = 100 p = 0.0020) while cutting Salmonella VME 20-fold (906 vs 46)."
    )

    t5 = pd.read_csv(B3 / "bang_5_fair_ml_baselines.csv")
    add_styled_table(
        doc,
        "Table 4. Fair unweighted community ML baselines (class_weight = None) and ESM-2 representation decomposition across four genera.",
        ["Benchmark Regime", "Method", "LL", "VME*", "Cov†", "S/R AUROC", "S/R F1"],
        [
            [
                REGIME_LABELS.get(r["regime"], r["regime"]),
                METHOD_LABELS.get(r["method"], r["method"]),
                f"{r['ll']:.4f}", f"{r['vme']*100:.2f}%", f"{r['cov']:.4f}",
                f"{r['auroc']:.4f}" if pd.notna(r["auroc"]) else "—",
                f"{r['f1']:.4f}" if pd.notna(r["f1"]) else "—",
            ]
            for _, r in t5.iterrows()
        ],
        footnote="*Few-shot VME in Table 4 is the unweighted macro mean across antibiotics (corresponding micro-pooled VME: E. coli 4.19%, K. pneumoniae 1.37%, A. baumannii 2.31%). †On A. baumannii (91% censored, n_exact = 90 total [54 GEN, 36 CIP]), zero-shot exact coverage (0.5000) reflects a 2-dilution intrinsic susceptible offset relative to Salmonella prior to adaptation, restored to 0.9096 at n = 100. Binary F1 was not tabulated for A. baumannii few-shot splits (—).",
    )

    add_heading(doc, "3.3. Cross-Genus Failure Diagnosis and Source-Free SelfCoreDecouple Rescue", level=2)
    add_p(
        doc,
        "Zero-shot cross-genus testing (Round HAX: 5,344 dilution MICs in E. coli and K. pneumoniae with 0% retraining) "
        "validated strong transfer on non-β-lactam plasmid mechanisms—E. coli GEN 3.31% VME (93.9% cov), CHL 8.47% VME "
        "(90.5% cov), FIS 1.05% VME (100% cov), NAL 4.35% VME—with consistent non-US vs US VME (3.23% vs 1.46%) and EUCAST "
        "vs CLSI VME (1.75% vs 2.18%). However, chromosomal blaEC (95.5% prevalence in E. coli; cosine 0.94–0.96 to blaCMY-2) "
        "collapsed E. coli FOX calls to 5.17% (coverage 36.88%) and AUG calls to 0.26% (coverage 25.23%), and also degraded "
        "from-scratch E. coli ESM-2 training (n = 100 AUG EA 48.6%, FOX EA 60.4%; Round HAY)."
    )
    add_p(
        doc,
        "Source-free SelfCoreDecouple (τ_tight = 0.97, p_core = 0.80) achieved 100% biological precision without source "
        "species or gene names: isolating 10 core proteins in E. coli (9 BlaEC variants + 1 glpT, cutting 41 BlaEC ↔ CMY-2 "
        "edges), 57 intrinsic chromosomal proteins in K. pneumoniae (SHV/OKP/LEN/FosA/RND, 0 acquired carbapenemases or ESBLs "
        "touched), and 0 cut edges in Salmonella 10 serovars. At n_lab = 0 (Figure 2A), SelfCoreDecouple boosted E. coli FOX "
        "calls 15-fold (5.2% to 77.5%, capturing 81/82 = 98.8% of plasmid-mediated FOX-R isolates) and AUG calls 195-fold "
        "(0.3% to 50.8%); combined with SelfTau, 6-drug zero-shot coverage rose to 80.82% (LL −1.4627, +0.90 nats). In "
        "from-scratch E. coli training at n = 100 (Figure 2B), SelfCoreDecouple boosted AUG EA by +29.9 pp (48.6% to 78.5%) "
        "and FOX EA by +27.4 pp (60.4% to 87.8%), enabling decoupled from-scratch ESM-2 to beat discrete linear models on both genera."
    )
    add_figure(
        doc, B3 / "hinh_2_selfcore_decouple.png",
        "Figure 2. Source-free SelfCoreDecouple cures blaEC collision in blind zero-shot E. coli (A) and rescues from-scratch "
        "E. coli AUG/FOX essential agreement by +27.4 to +29.9 percentage points at n_lab = 100 (B)."
    )

    add_heading(doc, "3.4. Mechanism-Aware Few-Shot Adaptation Curves (n_lab = 0 to 200)", level=2)
    add_p(
        doc,
        "While fixed Salmonella prior anchoring (λ₀ = 2.0, Round HAY) dominated E. coli at every budget (reaching 89.3% "
        "EA at n = 100), it induced mild negative transfer on K. pneumoniae AUG/FOX/CIP where carbapenemases absent from "
        "Salmonella govern resistance. Nested inner-CV AdaptiveTransfer (Round HAZ) automatically discovered mechanism overlap—"
        "selecting high mean effective transfer α₀λ₀ on K. pneumoniae gentamicin (5.60) and E. coli (2.24), while turning off "
        "the Salmonella prior 90% of the time on K. pneumoniae FOX (0.80) to learn top positive novel-protein weights directly "
        "on blaKPC (+2.23 AUG, +1.99 FOX), blaNDM-1 (+1.50 FOX) with co-located ble (+2.60), and blaOXA-48 (+2.05 AUG). "
        "Coupling AdaptiveTransfer with SelfTau (UniMIC-ESM2, Round HBB; Table 5, Figure 3) eliminated the n_lab = 20 "
        "empty-bin LL drop (−2.121 to −1.264 on E. coli; −2.509 to −0.975 on K. pneumoniae) and yielded strictly monotonic LL "
        "curves dominating every baseline across both genera, reaching −0.9579 LL (2.97-dilution ProgESS width, 3.38% VME) on "
        "E. coli and −0.7742 LL (record 72.33% EA, 1.57% VME, 3.999-dilution ProgESS width) on MDR K. pneumoniae at n_lab = 200."
    )

    # Compact Table 5: key budgets n_lab in {0, 20, 100, 200} (full 5-budget curve in Figure 3 & bang_2_fewshot_curves.csv)
    t2 = pd.read_csv(B3 / "bang_2_fewshot_curves.csv")
    t2_sub = t2[t2.n_lab.isin([0, 20, 100, 200]) & t2.method.isin([
        "ZeroShot_CoreMask", "Scratch_LinRaw", "AdaptiveTransfer_NoTau",
        "AdaptiveTransfer_SelfTau", "AdaptiveTransfer_SelfTau_ProgESS"
    ])]
    add_styled_table(
        doc,
        "Table 5. Few-shot cross-genus adaptation across key label budgets (n_lab ∈ {0, 20, 100, 200}; 5 stratified splits).",
        ["Species", "n_lab", "Method", "LL", "EA (±1)", "VME", "Cov", "Width"],
        [
            [
                SPECIES_LABELS.get(r.species, r.species), int(r.n_lab),
                METHOD_LABELS.get(r.method, r.method),
                f"{r.ll:.4f}", f"{r.ea:.4f}", f"{r.vme*100:.2f}%", f"{r.phu:.4f}", f"{r.rong:.2f}"
            ]
            for _, r in t2_sub.iterrows()
        ],
        footnote="Evaluated over 6 antibiotics in E. coli and 4 antibiotics in K. pneumoniae on a fixed 50% held-out test set across 5 stratified splits. Full 5-budget curves including n_lab = 50 (E. coli LL −1.1022; K. pneumoniae LL −0.8759) are plotted in Figure 3 and archived in bang_2_fewshot_curves.csv; per-antibiotic n_lab = 100 metrics appear in Supplementary Table S5.",
    )
    add_figure(
        doc, B3 / "hinh_3_fewshot_curves.png",
        "Figure 3. Few-shot adaptation curves (n_lab = 0 to 200). UniMIC-ESM2 eliminates the n = 20 empty-bin collapse and "
        "achieves strictly monotonic log-likelihood leadership across E. coli (A) and hospital MDR K. pneumoniae (B)."
    )

    add_heading(doc, "3.5. Real Cross-Continent Hospital Deployment and Causal Vitek-Card Ablation", level=2)
    add_p(
        doc,
        "Across four unmixed cross-continent deployments (Table 6, Figure 4), adapting from narrow, heavily censored regional "
        "panels (EU → NA E. coli NAL with 66/96 reads ≤ 4 mg/L and 0 reads at 1–2 mg/L; SE Asia → EU/Am K. pneumoniae AUG "
        "with 300/347 reads ≥ 32 mg/L) caused unregularized ordinal thresholds to collapse (−13.85 nats on NAL) and dropped "
        "unweighted conformal coverage to 16.3% (NAL) and 50.2% (FOX). Source-free SelfTau eliminated this blowup (+11.85 nats "
        "on NAL to −1.995; 4-direction mean LL −2.289 to −1.355), outperforming even Salmonella-anchored SalTau (−1.465) by "
        "avoiding species-specific bimodal threshold bias. Concurrently, w_prog_ess lifted 4-continent mean coverage from "
        "76.48% to 90.50% (rescuing NAL 16.3% → 99.9%, CHL 47.9% → 98.2%, FOX 50.2% → 99.3%) and cut SE Asia → EU/Am VME "
        "5.5-fold (13.85% to 2.54%). In a controlled causal ablation censoring broad North American E. coli plates into narrow "
        "Vitek-style clinical breakpoint cards (0/217 exact reads for CHL/GEN/NAL), SelfTau beat NoTau on 6/6 drugs (LL −1.442 "
        "vs −1.583, EA +8.6 pp, VME 1.12%). Across all six core deployment regimes (Salmonella 10 sv, E. coli n = 50/100, "
        "K. pneumoniae n = 50/100, and 4-continent mean), UniMIC-ESM2 + w_prog_ess uniformly maintained ≥ 90.5% coverage."
    )

    # Compact, ultra-readable Table 6: 4 individual directions (NoTau_Unw vs UniMIC_SelfTau_ProgESS) + all 6 baselines on 4-Continent Mean
    t3 = pd.read_csv(B3 / "bang_3_cross_continent.csv")
    t3_dir = t3[(t3.direction != "MEAN_4_DIRS") & t3.method.isin(["AdaptiveTransfer_NoTau_Unw", "AdaptiveTransfer_SelfTau_ProgESS"])]
    t3_mean = t3[(t3.direction == "MEAN_4_DIRS") & t3.method.isin([
        "ZeroShot_SelfDecouple", "Scratch_LinRaw", "AdaptiveTransfer_NoTau_Unw",
        "AdaptiveTransfer_NoTau_ProgESS", "AdaptiveTransfer_SalTau_ProgESS", "AdaptiveTransfer_SelfTau_ProgESS"
    ])]
    t3_sub = pd.concat([t3_dir, t3_mean], ignore_index=True)
    add_styled_table(
        doc,
        "Table 6. Real cross-continent hospital deployment across four unmixed geographic directions (n_lab ≤ 100, 5 seeds).",
        ["Species", "Transfer Direction", "Method", "LL", "EA (±1)", "VME", "Cov", "Width"],
        [
            [
                SPECIES_LABELS.get(r.species, r.species),
                DIR_LABELS.get(r.direction, r.direction),
                METHOD_LABELS.get(r.method, r.method),
                f"{r.ll:.4f}", f"{r.ea:.4f}", f"{r.vme*100:.2f}%", f"{r.phu:.4f}", f"{r.rong:.2f}"
            ]
            for _, r in t3_sub.iterrows()
        ],
        font_sz=7.9,
        footnote="Training isolates drawn strictly from source continent (n_lab ≤ 100); 100% blind evaluation on destination continent. SE Asia comprises Vietnam and Thailand. Complete 6-method breakdown for every direction is archived in bang_3_cross_continent.csv.",
    )
    add_figure(
        doc, B3 / "hinh_4_cross_continent.png",
        "Figure 4. Cross-continent hospital shift. SelfTau rescues narrow-panel cutpoint collapse across all four directions "
        "(A), and w_prog_ess restores collapsed unweighted coverage from 76.5% to the 90.5% nominal target (B)."
    )

    add_heading(doc, "3.6. Cross-Order Generalization (Acinetobacter baumannii) and Prospective Temporal Shift", level=2)
    add_p(
        doc,
        "Evaluating completely outside Enterobacterales on WHO Critical Priority-1 Acinetobacter baumannii (order Moraxellales; "
        "500 unique-BioSample genomes, 1,000 MICs, 130 brand-new RefSeq proteins, 91.0% censored with 90 exact reads [54 GEN, "
        "36 CIP]; Table 7, Figure 5B), purely Salmonella-trained UniMIC-ESM2 achieved 0.9197 zero-shot S/R AUROC on "
        "gentamicin (−1.6487 LL, n = 500) versus 0.7374 / −2.9257 for discrete protein linear regression and 0.7954 / −4.4319 "
        "for fair unweighted GBDT (86.5% VME). Across few-shot budgets (n = 20, 50, 100; GEN + CIP), UniMIC-ESM2 led every "
        "baseline in censored LL (−0.658 → −0.582 → −0.538; p = 0.0020 vs GBDT Fair and GBDT on ESM-2 HomGraph; 95% CI "
        "[+0.002, +0.104] vs RF Fair, though Wilcoxon p = 0.160 across 10 drug-seed pairs), reaching 0.9296 AUROC and 2.31% "
        "micro-pooled (2.29% drug-macro) VME at n = 100. Because only ~45 test isolates per split had uncensored exact MICs, "
        "two-sided exact coverage on A. baumannii (90.96% UniMIC-ESM2 vs 75.14% GBDT Fair) carries wider finite-sample variance "
        "and should be interpreted alongside the well-powered n = 500 censored LL and S/R AUROC endpoints."
    )
    add_p(
        doc,
        "Under prospective chronological deployment (0% temporal mixing; Table 7), post-2012 unseen Salmonella serovars "
        "(≥ 2013) maintained 0.40% VME and 89.97% coverage (−0.9609 LL vs GBDT 13.47% VME, −2.6880 LL). On future E. coli "
        "(≤ 2012 → 2013–2022, 661 future MICs) and future K. pneumoniae (≤ 2010 → 2011–2016, 539 future MICs), UniMIC-ESM2 "
        "ranked first among all methods in both LL (−1.3872 and −1.5165 vs GBDT −2.0202 and −2.5352) and EA (81.0% and 70.5% "
        "vs GBDT 65.3% and 59.9%), while multi-year coverage dipped modestly to 87.5% and 82.7%."
    )

    t4 = pd.read_csv(B3 / "bang_4_ml_crossorder_temporal.csv")
    t7_sub = t4[t4.regime.isin(["Abau_CrossOrder_ZS_GEN", "Abau_CrossOrder_n100", "E_coli_Temporal", "K_pneumoniae_Temporal"])]
    add_styled_table(
        doc,
        "Table 7. Cross-order A. baumannii validation (n = 500, n_exact = 90) and prospective temporal shift across E. coli and K. pneumoniae.",
        ["Regime", "Method", "LL", "VME", "Cov*", "S/R AUROC", "S/R F1"],
        [
            [
                REGIME_LABELS.get(r["regime"], r["regime"]),
                METHOD_LABELS.get(r["method"], r["method"]),
                f"{r['ll']:.4f}", f"{r['vme']*100:.2f}%", f"{r['cov']:.4f}",
                f"{r['auroc']:.4f}" if pd.notna(r["auroc"]) else "—",
                f"{r['f1']:.4f}" if pd.notna(r["f1"]) else "—",
            ]
            for _, r in t7_sub.iterrows()
        ],
        footnote="*Cov evaluated on uncensored exact MIC reads (A. baumannii n_exact = 90 total [~45/split]: 54 GEN, 36 CIP). Zero-shot cross-order GEN coverage (0.5000) reflects an unadapted 2-dilution intrinsic MIC offset relative to Salmonella and recovers to 0.9096 at n = 100. Temporal splits (E. coli ≤ 2012 → 2013–2022, 661 MICs; K. pneumoniae ≤ 2010 → 2011–2016, 539 MICs) report quantitative ordinal LL, VME, and Cov (binary AUROC/F1 not tabulated, —).",
    )
    add_figure(
        doc, B3 / "hinh_5_q1_ml_abau_temporal.png",
        "Figure 5. UniMIC-ESM2 significantly outperforms community ML baselines across four genera and two bacterial orders "
        "(A) and delivers 92.0% zero-shot cross-order AUROC on WHO Priority-1 A. baumannii alongside top temporal-shift accuracy (B)."
    )

    add_heading(doc, "3.7. Broad Hyperparameter Sensitivity Plateaus Across All Modules", level=2)
    add_p(
        doc,
        "Systematic sensitivity sweeps (Round HBD; Figure 6B, Supplementary Tables S1–S3) confirmed that every fixed default in "
        "UniMIC-ESM2 resides on a wide, flat plateau rather than a brittle optimum: (1) SelfCoreDecouple produced identical "
        "outcomes to four decimal places across all five (τ_tight, p_core) combinations in [0.95, 0.98] × [0.70, 0.90] "
        "(Salmonella 46 misses, 91.51% cov; E. coli FOX 78.53% calls, AUG 50.53% calls, LL −1.4627); (2) SelfTau λ_δ spanning "
        "a 16-fold range [0.5, 8.0] kept 4-continent mean LL tightly within [−1.381, −1.342] (+0.90 to +0.94 nats over NoTau "
        "−2.282, coverage 89.5%–90.5%) and raised n = 20 LL by +0.79 to +0.92 nats (E. coli) and +1.52 to +1.55 nats "
        "(K. pneumoniae); and (3) w_prog_ess floor ρ_min spanning a 7-fold range [0.05, 0.35] maintained 4-continent coverage "
        "within 90.27%–90.58% (VME 6.50%–7.12%) and Salmonella 10-serovar coverage within 91.40%–91.74% (exactly 46 misses at "
        "every single ρ_min)."
    )
    add_figure(
        doc, B3 / "hinh_6_fair_ml_sensitivity.png",
        "Figure 6. Fair unweighted ML decomposition showing unweighted GBDT/RF suffer 49% VME while UniMIC-ESM2 wins both LL "
        "and 2.1% VME (A), alongside broad flat sensitivity plateaus for SelfTau λ_δ and w_prog_ess ρ_min (B)."
    )

    add_heading(doc, "3.8. Modular QRDR/Porin Integration, 6-Drug CRAB A. baumannii, and Third-Order P. aeruginosa", level=2)
    add_p(
        doc,
        "Round HBE directly tested three major extensions on our 669-protein universe (Table 8, Figure 7). First, appending the "
        "eight unsupervised chromosomal QRDR/porin indicators (gyrA S83/D87, parC S80/E84, OmpF/OmpK35 and OmpC/OmpK36 loss, "
        "where 17.5% of MDR K. pneumoniae lacked intact OmpK35) significantly improved UniMIC-ESM2 at n = 100 on both E. coli "
        "(LL −0.9983 → −0.9621, 26/30 wins, p = 1.40×10⁻⁵; CIP VME 0.26% → 0.00%, AUROC 0.9803 → 0.9922, LL −0.6976 → −0.5977) "
        "and K. pneumoniae (LL −0.8275 → −0.7814, 15/20 wins, p = 7.30×10⁻³; AUROC 0.8965 → 0.9200, F1 0.8799 → 0.8900), while "
        "decisively outperforming GBDT Fair + QRDR/Porin (E. coli 29/30, p = 9.31×10⁻⁹; K. pneumoniae 19/20, p = 3.81×10⁻⁶) and "
        "RF Fair + QRDR/Porin (p = 2.69×10⁻⁵ and 4.83×10⁻⁴). Under prospective temporal shift, modular QRDR/porin integration "
        "elevated EVERY metric simultaneously across both genera: future E. coli (2013–2022, 661 MICs) jumped +0.404 nats in LL "
        "(−1.4671 → −1.0632), +4.34 pp in EA (79.95% → 84.29%), −1.48 pp in VME (12.58% → 11.10%), and +3.70 pp in AUROC "
        "(0.8943 → 0.9313; coverage 88.96%); future K. pneumoniae (2011–2016) improved +0.102 nats in LL (−1.5167 → −1.4144), "
        "+3.77 pp in EA (69.45% → 73.22%), −1.03 pp in VME (3.83% → 2.80%), and +5.55 pp in AUROC (0.6722 → 0.7277)."
    )
    add_p(
        doc,
        "Second, across our expanded 6-drug WHO Priority-1 CRAB A. baumannii cohort (600 genomes, 3,170 MICs, 828 exact reads—9.2× "
        "the exact power of Round HBC—and 30 drug-split pairs), unsupervised SelfCoreDecouple with frozen defaults (0% tuning) "
        "achieved 100% biological precision (70/70 chromosomal core loci = 37 ADC + 33 OXA-51; 0/131 acquired carbapenemase FPs "
        "across OXA-23/24/58/NDM). UniMIC-ESM2 ranked #1 in LL (−0.9061) across all six models (beating GBDT Fair 26/30 "
        "p = 4.71×10⁻⁷, GBDT on ESM-2 29/30 p = 1.64×10⁻⁷, and NoTau 21/30 p = 2.02×10⁻³; statistically tied with RF Fair "
        "−0.9151, p = 0.792), achieving 89.86% two-sided coverage, 2.00% VME, 0.9018 S/R AUROC, and 0.9045 AUROC (3.37% VME) "
        "on carbapenems (IMP + MEM). Third, on our third bacterial order—WHO Priority Pseudomonas aeruginosa (order Pseudomonadales; "
        "500 genomes, 3,000 MICs, 1,490 exact [49.7%], 78.8% non-US)—SelfCoreDecouple again hit 100% precision (88/88 chromosomal "
        "loci = 49 PDC + 35 OXA-50 + 2 APH(3')-IIb + 1 FosA + 1 CatB7; 0 acquired carbapenemase FPs), lifting total unsupervised "
        "core precision across four target genera and three bacterial orders to 225/225 (100.0%). UniMIC-ESM2 ranked #1 in both "
        "LL (−1.4327; beating GBDT Fair 30/30 p = 1.86×10⁻⁹, GBDT on ESM-2 30/30 p = 1.86×10⁻⁹, NoTau 27/30 [6/6 drugs] "
        "p = 6.91×10⁻⁷, Scratch Linear 25/30 p = 4.42×10⁻⁶, and RF Fair 19/30 with 95% CI [+0.0016, +0.0787], p = 0.058) and "
        "S/R AUROC (0.7548) with 91.12% coverage (4.54% VME)—honestly confirming the expected non-CDS regulatory ceiling in "
        "P. aeruginosa (AUROC 0.7548 < CRAB 0.9018; HBE10) while preserving nominal 90% conformal calibration."
    )

    t6 = pd.read_csv(B3 / "bang_6_hbe_extensions.csv")
    t8_keep = t6[t6.method.isin([
        "UniMIC_CDS_Only", "UniMIC_QRDR_Porin", "GBDT_Fair_QRDR_Porin", "RF_Fair_QRDR_Porin",
        "UniMIC_CDS_ProgESS", "UniMIC_QRDR_Porin_ProgESS",
        "NoTau", "GBDT_Fair", "RF_Fair", "GBDT_on_ESM2_HomGraph", "UniMIC_SelfTau",
    ])]
    add_styled_table(
        doc,
        "Table 8. Round HBE extensions: modular QRDR/porin integration, 6-drug CRAB A. baumannii (828 exact), and 3rd-order P. aeruginosa (1,490 exact).",
        ["Regime", "Method", "LL", "EA (±1)", "VME", "Cov", "S/R AUROC", "S/R F1"],
        [
            [
                REGIME_LABELS.get(r["regime"], r["regime"]),
                METHOD_LABELS.get(r["method"], r["method"]),
                f"{r['ll']:.4f}", f"{r['ea']:.4f}", f"{r['vme']*100:.2f}%",
                f"{r['cov']:.4f}", f"{r['auroc']:.4f}", f"{r['f1']:.4f}",
            ]
            for _, r in t8_keep.iterrows()
        ],
        font_sz=7.7,
        footnote="Evaluated across 5 stratified splits (30 drug-split pairs each on Abau6 CRAB and Paer6 Order 3; 30 pairs on E. coli and 20 pairs on K. pneumoniae). Complete Wilcoxon p-values and 95% bootstrap CIs appear in Supplementary Table S4; per-antibiotic breakdowns across all 12 new drugs appear in Supplementary Table S5.",
    )
    add_figure(
        doc, B3 / "hinh_7_qrdr_crab_paer.png",
        "Figure 7. Modular QRDR (gyrA/parC) + porin integration lifts held-out LL on both few-shot and prospective temporal "
        "shifts (+0.404 nats on future 2013–2022 E. coli) (A), while UniMIC-ESM2 leads held-out LL with ~90% conformal coverage "
        "across 6-drug CRAB A. baumannii (828 exact) and 3rd-order P. aeruginosa (1,490 exact) (B)."
    )

    # === 4. DISCUSSION ===
    add_heading(doc, "4. Discussion", level=1)

    add_heading(doc, "4.1. Why Source-Free Structural Priors Outperform Source-Anchored Heuristics", level=2)
    add_p(
        doc,
        "A unifying theoretical finding emerges across our ten preregistered experimental rounds: under severe biological and "
        "laboratory distribution shift, source-free structural priors consistently outperform source-anchored heuristics. Two "
        "independent discoveries illustrate this principle. First, in protein homology pooling, an intuitive fix for chromosomal "
        "blaEC collision is to compare target prevalence against Salmonella prevalence (EvoCoreMask, Round HAY). Although "
        "effective on E. coli, source-anchored masking remains fragile whenever the source species lacks an appropriate "
        "comparator or when training directly from scratch on a new pathogen. By contrast, SelfCoreDecouple exploits a "
        "domain-invariant evolutionary property of bacterial genomes: housekeeping and intrinsic chromosomal loci form tight "
        "allelic clusters (ESM-2 cosine ≥ 0.97) present across ≥ 80% of target isolates, whereas horizontally transferred "
        "resistance plasmids remain accessory. Severing cross-partition homology edges without referencing any source species, "
        "gene names, or retuning achieved 100.0% biological precision across four target genera and three bacterial orders "
        "(225/225 chromosomal loci—10 E. coli, 57 K. pneumoniae, 70 A. baumannii [ADC/OXA-51], and 88 P. aeruginosa "
        "[PDC/OXA-50/APH/FosA/CatB7]—with 0 acquired plasmid or carbapenemase false positives) and rescued both zero-shot "
        "cross-genus deployment and single-species from-scratch learning (+27.4 to +29.9 pp EA).",
    )
    add_p(
        doc,
        "Second, in cross-continent ordinal calibration, anchoring target cutpoint spacings to Salmonella's empirical thresholds "
        "(SalTau, Round HBA) initially appeared attractive for stabilizing narrow commercial AST panels. Yet both real "
        "4-continent transfers and the causal Vitek-card ablation revealed that Salmonella's empirical cutpoints encode "
        "species-specific bimodal MIC histograms (particularly on AUG, CIP, and NAL), introducing systematic bias when forced "
        "onto E. coli. Source-free SelfTau replaces species-specific thresholds with the universal physical geometry of two-fold "
        "serial dilution assays—unit logit spacing between adjacent doubling concentrations while leaving the baseline cutpoint "
        "free to shift across intrinsic species resistance levels. Consequently, SelfTau beat SalTau on 4-continent LL (−1.355 "
        "vs −1.465), coverage (90.50% vs 87.55%), and E. coli EA@100 (86.9% vs 82.7%), while generalizing effortlessly to "
        "A. baumannii ciprofloxacin grids with different dilution lengths K.",
    )

    add_heading(doc, "4.2. Resolving the Calibration-Safety Trade-Off Relative to Prior AMR Benchmarks", level=2)
    add_p(
        doc,
        "Prior genomic AMR benchmarks have either focused on binary S/R classification within narrow clonal populations—such as "
        "SARPLLM on 1,167 near-clonal S. Typhimurium isolates [@you2025] or SNP-based classifiers on local hospital cohorts "
        "[@ren2022]—or applied k-mer XGBoost regression directly to linearized MICs [@nguyen2019, @nguyen2018, @pataki2020]. "
        "As Hicks et al. [@hicks2019] demonstrated, single-species ML accuracy degrades sharply under lineage stratification and "
        "geographic shift. Our head-to-head fair ML audit (Rounds HBC–HBD) further exposes an underappreciated methodological "
        "trap when adapting standard tree ensembles to censored ordinal MICs: enforcing per-cutpoint class_weight = 'balanced' "
        "yields moderate VME (8.8%–9.4% on unseen Salmonella serovars) at the cost of severe probability miscalibration "
        "(LL −2.57 to −2.34), whereas removing class weights restores marginal probability calibration (−1.18 to −1.03 LL) "
        "only by letting resistant VME explode to 49.4% (50.6% sensitivity; 1,072–1,073 missed resistant isolates). By optimizing "
        "a joint proportional-odds censored likelihood with sample-level S/R balance, SelfTau geometry regularization, and "
        "distribution-free conformal upper bounds, UniMIC-ESM2 breaks this trade-off—achieving simultaneously the best "
        "log-likelihood (−0.9606), highest S/R AUROC (0.9847), 97.88% resistant sensitivity (2.12% VME), and 83.05% confident "
        "clearance of susceptible isolates (16.95% deferred to confirmatory AST), even when GBDT receives identical ESM-2 "
        "Homology Graph features. Moreover, unlike LoRA fine-tuning of multi-billion-parameter LLMs [@you2025], UniMIC-ESM2 runs "
        "entirely on a standard laptop CPU (0.004 s per drug fit; 71 s one-time embedding per 130 novel proteins), enabling "
        "low-resource adoption in regional public-health laboratories.",
        ct=ct,
    )

    add_heading(doc, "4.3. Mechanistic Interpretability and Honest Negative Results", level=2)
    add_p(
        doc,
        "Because UniMIC-ESM2 operates linearly over decoupled protein homology blocks, its learned adaptation weights remain "
        "directly auditable by clinical microbiologists. When adapting to hospital MDR K. pneumoniae, nested inner-CV "
        "AdaptiveTransfer automatically recognized that Salmonella β-lactam weights failed to explain hospital resistance "
        "(disabling the Salmonella prior 90% of the time on cefoxitin) and assigned its strongest novel-protein weights directly "
        "to canonical clinical carbapenemases—blaKPC (+2.23 AUG, +1.99 FOX), blaNDM-1 (+1.50 FOX) with co-transmitted bleomycin "
        "resistance protein ble (+2.60), and blaOXA-48 (+2.05 AUG) [@wyres2020, @munoz2013]. Simultaneously, strictly "
        "following preregistration discipline across ten rounds (96 tests: 64 passed, 32 failed vs 23.55 expected misses; "
        "Supplementary Table S7) prevented overclaiming and uncovered four decisive negative findings: "
        "(1) Seed-unstable residue attention: although ESM-2 35M ResCrossAttn maintained 0.909–0.950 zero-shot AUROC across "
        "random seeds, active-site attention enrichment on blaCMY-2 fluctuated widely (3.17× / 0.32× / 0.93×; Round HAW), "
        "demonstrating that single-seed residue-level mechanistic attributions can be spurious. "
        "(2) Active isolate selection penalty: zero-label Active_Hybrid sampling improved essential agreement at n = 50 "
        "(+1.1 to +1.9 pp) but systematically degraded censored log-likelihood by distorting marginal MIC class priors even "
        "after SelfTau (Rounds HAZ–HBA), confirming stratified random sampling as safer for calibrated probability estimation. "
        "(3) Remote sequence divergence boundary: sul3 (max ESM-2 cosine < 0.85 to sul1/2) failed zero-shot LOFO transfer across "
        "all embeddings, establishing the similarity horizon beyond which 20–50 local target labels are required. "
        "(4) In-species RF parity without source priors: on 6-drug CRAB A. baumannii (where 5/6 drugs lack a Salmonella prior), "
        "UniMIC-ESM2 ranked #1 in LL (−0.9061 vs RF Fair −0.9151) yet was statistically tied with RF Fair (p = 0.792), "
        "highlighting that cross-species empirical-Bayes transfer provides its largest margin over random forests when shared "
        "source priors or strong panel shifts are present.",
        ct=ct,
    )

    add_heading(doc, "4.4. Observability Ceilings, Clinical Positioning, and Practical Deployment Protocol", level=2)
    add_p(
        doc,
        "A rigorous clinical translation roadmap requires transparent delineation of biological observability ceilings and "
        "regulatory boundaries [@collins2024, @walsh2021]. First, our genomic audit in Round HAY quantified an irreducible "
        "coding-sequence (CDS) ceiling: exactly 21/103 cefoxitin-resistant and 33/89 amoxicillin/clavulanate-resistant E. coli "
        "isolates carry zero acquired plasmid AmpC or carbapenemase genes—consistent with chromosomal ampC promoter "
        "hyperexpression [@tracz2007] or outer-membrane porin loss—while UniMIC-ESM2 captured 81/82 (98.8%) of plasmid-mediated "
        "FOX-R isolates zero-shot. Similarly, fluoroquinolone resistance in E. coli and A. baumannii involves chromosomal QRDR "
        "point mutations (gyrA, parC) [@pataki2020, @zankari2017]. Round HBE empirically validated our modular linear-additive "
        "design: appending eight label-blind QRDR/porin columns improved every metric on prospective temporal splits (+0.404 "
        "nats LL and +4.34 pp EA on future E. coli 2013–2022; +0.102 nats LL and +3.77 pp EA on future K. pneumoniae) and "
        "eliminated E. coli ciprofloxacin VME (0.00%). Residual non-coding ampC promoter mutations and P. aeruginosa oprD/efflux "
        "regulation (AUROC 0.7548 vs CRAB 0.9018) define the next frontier alongside ChemBERTa-2 [@ahmad2022] unseen-drug models.",
        ct=ct,
    )
    add_p(
        doc,
        "Second, U.S. FDA Class II clearance for standalone diagnostic AST devices requires VME ≤ 1.5% and EA ≥ 90% "
        "[@fda2009]. Across prospective multi-year temporal splits (E. coli 2013–2022 VME 13.5%, EA 81.0%, coverage 87.5%; "
        "K. pneumoniae 2011–2016 VME 2.15%, EA 70.5%, coverage 82.7%), UniMIC-ESM2 outperformed every baseline yet still "
        "exhibited lineage turnover drift. Accordingly, we explicitly position UniMIC-ESM2 for high-throughput genomic AMR "
        "surveillance, outbreak screening, and uncertainty-quantified clinical risk triage—not unverified standalone replacement "
        "of phenotypic AST. For hospital adoption, our few-shot curves and cross-continent ablations motivate a concrete "
        "three-step standard operating procedure (SOP): (i) run unsupervised SelfCoreDecouple on routine unlabeled hospital "
        "assemblies; (ii) collect 50–100 stratified local broth-dilution isolates whenever entering a new bacterial genus, "
        "commercial AST card, or epidemiological era to run AdaptiveTransfer + SelfTau; and (iii) deploy w_prog_ess conformal "
        "bounds so isolates with wide or right-shifted prediction sets are automatically prioritized for rapid confirmatory "
        "phenotypic susceptibility testing.",
        ct=ct,
    )

    # === 5. DECLARATIONS & AVAILABILITY (MANDATORY ELSEVIER ENGINEERING END-MATTER) ===
    add_heading(doc, "5. Declarations and Availability", level=1)
    add_p(
        doc,
        "All cleaned MIC tables, unique-BioSample genome accession manifests, 669 RefSeq protein sequences, frozen ESM-2 150M "
        "embeddings, ten immutable preregistration protocols (HAV–HBE), raw experiment outputs, figure source CSVs, and the "
        "automated end-to-end audit script (code/gr1_mic/soat_ban_thao_3.py, independently executing all 12 repository "
        "verification suites with zero discrepancies) are publicly archived at https://github.com/bennyy117/adaptive_salmonella "
        "(see README_UNIMIC.md for full reproduction instructions).",
        bold_prefix="5.1. Data and Code Availability: ",
    )
    add_p(
        doc,
        "[Author initials]: Conceptualization, Methodology, Software, Formal analysis, Validation, Visualization, Writing – original "
        "draft, Writing – review & editing. [Co-author initials]: Supervision, Critical revision, Project administration.",
        bold_prefix="5.2. Author Contributions (CRediT): ",
    )
    add_p(doc, "The authors declare that they have no competing financial or non-financial interests.",
          bold_prefix="5.3. Declaration of Competing Interests: ")
    add_p(doc, "All bacterial genomes and phenotypic MIC measurements originate exclusively from public, de-identified BV-BRC and NCBI repositories; no human subjects or clinical intervention approvals were required.",
          bold_prefix="5.4. Ethics Approval: ")
    add_p(doc, "[Insert funding grant numbers and institutional acknowledgments prior to submission.]",
          bold_prefix="5.5. Funding and Acknowledgments: ")

    # === 6. REFERENCES (STRICTLY SEQUENTIAL [1..40], ALL VERIFIED & CITED) ===
    add_heading(doc, "6. References", level=1)
    bib_lines = ct.bibliography()
    assert len(bib_lines) == 40, f"Expected 40 bibliography entries, got {len(bib_lines)}"
    for ref in bib_lines:
        add_p(doc, ref, space_after=2.5, font_sz=9.5)

    out_docx = B3 / "MANUSCRIPT_3_UNIMIC_Q1.docx"
    doc.save(str(out_docx))
    p_words = sum(len(p.text.split()) for p in doc.paragraphs)
    ref_words = sum(len(r.split()) for r in bib_lines)
    t_words = sum(len(cell.text.split()) for tbl in doc.tables for row in tbl.rows for cell in row.cells)
    print(f"DA DONG GOI MANUSCRIPT: {out_docx} ({out_docx.stat().st_size:,} bytes, "
          f"{p_words - ref_words:,} body words excl. refs, {p_words + t_words:,} total words incl. tables & refs, "
          f"{len(bib_lines)} sequential refs)")


def build_per_drug_csv() -> pd.DataFrame:
    rows = []
    c10 = pd.read_csv(HBD / "hbd_p1a_sal10_fair_cells.csv")
    sal_u = c10[c10["arm"] == "UniMIC_ZeroShot_SelfTau"]
    for drug, g in sal_u.groupby("thuoc"):
        n_tot = int(g["n"].sum())
        n_r = int(g["n_R"].sum())
        miss = int(g["n_sot"].sum())
        rows.append({
            "cohort": "S. enterica (10 unseen sv, ZS)",
            "antibiotic": DRUG_SHORT.get(drug, drug),
            "n_test": n_tot,
            "n_R": n_r,
            "ll": float((g["ll"] * g["n"]).sum() / n_tot),
            "ea": float("nan"),
            "vme": float(miss / max(n_r, 1)),
            "cov": float(g.loc[g["n_cx"] >= 20, "phu_mean"].mean()),
            "width": float(g.loc[g["n_cx"] >= 20, "rong_mean"].mean()),
            "auroc": float("nan"),
        })
    cg_fs = pd.read_csv(HBC / "hbc_p1b_cg_ml_fewshot.csv")
    u_cg = cg_fs[(cg_fs["n_lab"] == 100) & (cg_fs["method"] == "UniMIC_SelfTau")]
    for (sp, drug), g in u_cg.groupby(["species", "thuoc"]):
        rows.append({
            "cohort": f"{SPECIES_LABELS.get(sp, sp)} (n = 100)",
            "antibiotic": DRUG_SHORT.get(drug, drug),
            "n_test": int(round(g["n_test"].mean())),
            "n_R": int(round(g["n_R"].mean())),
            "ll": float(g["ll"].mean()),
            "ea": float(g["ea"].mean()),
            "vme": float(g["vme"].mean()),
            "cov": float(g["phu"].mean()),
            "width": float(g["rong"].mean()),
            "auroc": float(g["auroc"].mean()),
        })
    ab_fs = pd.read_csv(HBC / "hbc_p2b_abau_fewshot.csv")
    u_ab = ab_fs[(ab_fs["n_lab"] == 100) & (ab_fs["method"] == "AdaptiveTransfer_SelfTau")]
    for drug, g in u_ab.groupby("thuoc"):
        rows.append({
            "cohort": "A. baumannii (HBC 2-drug, n = 100)",
            "antibiotic": DRUG_SHORT.get(drug, drug),
            "n_test": 250,
            "n_R": int(round(g["n_R"].mean())),
            "ll": float(g["ll"].mean()),
            "ea": float(g["ea"].mean()),
            "vme": float(g["vme"].mean()),
            "cov": float(g["phu"].mean()),
            "width": float("nan"),
            "auroc": float(g["auroc"].mean()),
        })
    for tag_c, f_csv in [
        ("A. baumannii CRAB (6 drugs, n = 100)", HBE / "hbe_p2_abau6_crab.csv"),
        ("P. aeruginosa (Order 3, n = 100)", HBE / "hbe_p3_paer6_order3.csv"),
    ]:
        df_o = pd.read_csv(f_csv)
        u_o = df_o[df_o["method"] == "UniMIC_SelfTau"]
        for drug, g in u_o.groupby("thuoc"):
            rows.append({
                "cohort": tag_c,
                "antibiotic": DRUG_SHORT.get(drug, drug),
                "n_test": int(round(g["n_test"].mean())),
                "n_R": int(round(g["n_R"].mean())),
                "ll": float(g["ll"].mean()),
                "ea": float(g["ea"].mean()),
                "vme": float(g["vme"].mean()),
                "cov": float(g["phu"].mean()),
                "width": float(g["rong"].mean()),
                "auroc": float(g["auroc"].mean()),
            })
    df_pd = pd.DataFrame(rows)
    df_pd.to_csv(B3 / "bang_s5_per_drug_summary.csv", index=False)
    return df_pd


def build_supplementary():
    doc = Document()
    for sec in doc.sections:
        sec.top_margin = Inches(0.8)
        sec.bottom_margin = Inches(0.8)
        sec.left_margin = Inches(0.85)
        sec.right_margin = Inches(0.85)
        add_page_number_footer(sec, "Supplementary Information — UniMIC-ESM2")

    p = doc.add_paragraph()
    r = p.add_run("Supplementary Information — UniMIC-ESM2 (Tables S1–S7)")
    r.bold = True; r.font.name = "Calibri"; r.font.size = Pt(15.0); r.font.color.rgb = RGBColor(21, 56, 102)
    add_p(doc, "Companion supplementary tables for: UniMIC-ESM2: Drug-Catalog-Free Protein Language Model Homology Graphs "
               "with Self-Decoupled Core Filtering, Threshold-Geometry Regularization, and Covariate-Shift Conformal MIC "
               "Prediction Across Bacterial Genera, Orders, and Continents.", italic=True)

    s1 = pd.read_csv(B3 / "bang_s1_sens_selfcore.csv")
    add_styled_table(
        doc, "Table S1. Hyperparameter sensitivity of SelfCoreDecouple across (τ_tight, p_core) (0% labels).",
        ["τ_tight", "p_core", "Sal Core", "EC Core", "Sal Misses", "Sal Cov (62)", "EC FOX Calls", "EC AUG Calls", "EC Cov (6)", "EC LL"],
        [[f"{r.tau_tight:.2f}", f"{r.p_core:.2f}", int(r.n_core_sal), int(r.n_core_ec), int(r.sal10_sot),
          f"{r.sal10_cov62:.4f}", f"{r.ec_fox_chac:.4f}", f"{r.ec_aug_chac:.4f}", f"{r.ec_cov6:.4f}", f"{r.ec_ll:.4f}"]
         for _, r in s1.iterrows()],
        font_sz=8.0, highlight_uni=False,
        footnote="All five grid points across τ_tight ∈ [0.95, 0.98] and p_core ∈ [0.70, 0.90] yield identical performance to four decimal places.",
    )

    s2 = pd.read_csv(B3 / "bang_s2_sens_selftau_cc.csv")
    add_styled_table(
        doc, "Table S2. Hyperparameter sensitivity of SelfTau spacing strength λ_δ (4 real cross-continent transfers).",
        ["λ_δ", "4-Continent Mean LL", "4-Continent Mean EA", "4-Continent Mean Cov", "4-Continent Mean VME"],
        [[f"{r.lam_delta:.1f}" + (" (default)" if r.lam_delta == 2.0 else ""), f"{r.ll:.4f}", f"{r.ea:.4f}",
          f"{r.phu:.4f}", f"{r.vme*100:.2f}%"] for _, r in s2.iterrows()],
        font_sz=8.3, highlight_uni=False,
        footnote="Spanning a 16-fold range [0.5, 8.0], SelfTau keeps 4-continent LL within [−1.381, −1.342] (+0.90 to +0.94 nats over NoTau λ_δ = 0.0).",
    )

    s3 = pd.read_csv(B3 / "bang_s3_sens_rho_ess.csv")
    add_styled_table(
        doc, "Table S3. Hyperparameter sensitivity of w_prog_ess ESS floor ρ_min (4 continents and Salmonella 10 serovars).",
        ["ρ_min", "4-Cont Cov", "4-Cont VME", "4-Cont Width", "Sal10 Misses", "Sal10 Cov (62)"],
        [[f"{r.rho_min:.2f}" + (" (default)" if abs(r.rho_min - 0.15) < 1e-6 else ""), f"{r.cc_phu:.4f}",
          f"{r.cc_vme*100:.2f}%", f"{r.cc_rong:.2f}", int(r.sal10_sot), f"{r.sal10_cov62:.4f}"]
         for _, r in s3.iterrows()],
        font_sz=8.3, highlight_uni=False,
        footnote="Spanning a 7-fold range [0.05, 0.35], w_prog_ess maintains 4-continent coverage in 90.27%–90.58% and exactly 46 Salmonella misses throughout.",
    )

    s4 = pd.concat([
        pd.read_csv(B3 / "bang_5b_fair_bootstrap_wilcoxon.csv"),
        pd.read_csv(B3 / "bang_6b_hbe_wilcoxon.csv")[["benchmark", "baseline", "diff_mean", "ci95_lo", "ci95_hi", "wilcoxon_p"]],
    ], ignore_index=True)
    add_styled_table(
        doc, "Table S4. Fair unweighted ML & Round HBE statistical tests: 95% bootstrap CIs (B = 2,000) and two-sided paired Wilcoxon p-values.",
        ["Benchmark", "Fair Baseline", "Mean ΔLL (UniMIC − Base)", "95% CI Low", "95% CI High", "Wilcoxon p"],
        [[BENCH_LABELS.get(r.benchmark, r.benchmark), METHOD_LABELS.get(r.baseline, r.baseline),
          f"{r.diff_mean:+.4f}", f"{r.ci95_lo:+.4f}", f"{r.ci95_hi:+.4f}", f"{r.wilcoxon_p:.2e}"]
         for _, r in s4.iterrows()],
        font_sz=8.0, highlight_uni=False,
        footnote="Positive ΔLL favors UniMIC-ESM2. All comparisons use identical leak-free splits and unweighted (class_weight = None) ML baselines.",
    )

    df_pd = build_per_drug_csv()
    add_styled_table(
        doc, "Table S5. Per-antibiotic performance breakdown of UniMIC-ESM2 across all five bacterial genera and three orders.",
        ["Cohort / Budget", "Antibiotic", "Test n", "Resistant n", "LL", "EA (±1)", "VME", "Cov", "Width", "S/R AUROC"],
        [[r.cohort, r.antibiotic, int(r.n_test), int(r.n_R), f"{r.ll:.4f}",
          f"{r.ea:.4f}" if pd.notna(r.ea) else "—", f"{r.vme*100:.2f}%",
          f"{r['cov']:.4f}", f"{r['width']:.2f}" if pd.notna(r["width"]) else "—",
          f"{r.auroc:.4f}" if pd.notna(r.auroc) else "—"]
         for _, r in df_pd.iterrows()],
        font_sz=7.5, highlight_uni=False,
        footnote="For Salmonella 10 unseen serovars, Cov and Width average over the 62 serovar-drug cells with ≥ 20 exact MICs (pooled S/R AUROC across all 7 drugs = 0.9847). Few-shot rows report 5-split means at n_lab = 100.",
    )

    add_styled_table(
        doc, "Table S6. DOME-ML (Walsh et al., Nat Methods 2021) and TRIPOD+AI (Collins et al., BMJ 2024) compliance summary.",
        ["Guideline Pillar", "Compliance Standard", "Implementation in UniMIC-ESM2"],
        [
            ["Data", "Source provenance & strict deduplication", "BV-BRC Laboratory Method & mg/L broth dilution only; 0% imputed AMR; 0% Disk diffusion; unique BioSamples (4,503 external genomes, 26,780 unique MICs across 5 genera & 3 orders)."],
            ["Data", "Leakage prevention across splits", "10 unseen Salmonella serovars; blind cross-genus & cross-order cohorts; unmixed 4-continent & chronological splits; embeddings centered strictly on training proteins."],
            ["Optimization", "Hyperparameter selection without peeking", "Nested 3-fold inner CV inside 5-fold outer OOF conformal calibration (Gate G0c); all defaults verified on wide flat sensitivity plateaus (Tables S1–S3)."],
            ["Optimization", "Analytic gradient & numerical integrity", "Central finite-difference gradient check < 3.6×10⁻⁸ (Gate G0b); G0a regression checks across all 9 preregistered rounds."],
            ["Model", "Interpretability & compute accessibility", "Frozen ESM-2 150M + linear-additive proportional-odds head; CPU laptop runtime (0.004 s/drug fit); interpretable plasmid gene weights (blaKPC, blaNDM-1, blaOXA-48)."],
            ["Evaluation", "Fair baselines, calibration & uncertainty", "Balanced & unweighted GBDT/RF/MLP/3-mer + GBDT on ESM-2 HomGraph; 2,000-resample bootstrap CIs & paired Wilcoxon tests; conformal coverage, width, VME, sensitivity, clearance, LL, EA, AUROC, F1."],
            ["Transparency", "Preregistration & clinical positioning", "10 immutable preregistration protocols (96 falsifiable tests: 64 pass, 32 fail; Table S7); honest negative findings & explicit surveillance/triage positioning (non-FDA AST)."],
        ],
        font_sz=7.8, highlight_uni=False,
    )

    rounds = [
        ROOT / "results/mic_esm2_homgraph_20270225/ledger_rows.csv",
        ROOT / "results/mic_prog_scale_20270226/ledger_rows.csv",
        ROOT / "results/mic_cross_genus_20270227/ledger_rows.csv",
        ROOT / "results/mic_coremask_fewshot_20270228/ledger_rows.csv",
        ROOT / "results/mic_unified_adaptive_20270301/ledger_rows.csv",
        ROOT / "results/mic_tauprior_panel_20270302/ledger_rows.csv",
        ROOT / "results/mic_unimic_final_20270303/ledger_rows.csv",
        ROOT / "results/mic_q1_reviewer_proof_20270304/ledger_rows.csv",
        ROOT / "results/mic_q1_fair_sensitivity_20270305/ledger_rows.csv",
        ROOT / "results/mic_q1_hbe_extensions_20270306/ledger_rows.csv",
    ]
    led = pd.concat([pd.read_csv(p) for p in rounds], ignore_index=True)
    led.to_csv(B3 / "so_cai_tong_hop_HAV_HBE.csv", index=False)
    add_styled_table(
        doc, f"Table S7. Complete prospective preregistration audit ledger across 10 rounds HAV–HBE ({len(led)} tests: {int((led.outcome=='dat').sum())} passed, {int((led.outcome=='truot').sum())} failed).",
        ["Round", "ID", "Conf (%)", "Outcome", "Verified Measurement Note"],
        [[r["round"], r["pred_id"], int(r["confidence"]), "PASS" if r["outcome"] == "dat" else "FAIL", str(r["note"])[:115]]
         for _, r in led.iterrows()],
        font_sz=7.2, highlight_uni=False,
    )

    out_sup = B3 / "SUPPLEMENTARY_INFO_UNIMIC_Q1.docx"
    doc.save(str(out_sup))
    print(f"DA DONG GOI SUPPLEMENTARY: {out_sup} ({out_sup.stat().st_size:,} bytes, Tables S1-S7, {len(led)} ledger rows)")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    build_main_manuscript()
    build_supplementary()


if __name__ == "__main__":
    main()
