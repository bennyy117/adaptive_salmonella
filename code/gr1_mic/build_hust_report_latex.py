import shutil
import subprocess
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
B3 = ROOT / "results/ban_thao_3_unimic"
ARCH = ROOT / "submission_final_unimic/figures_arch"
OUT = ROOT / "submission_final_unimic/report_latex"
CH = OUT / "Chapter"
FIGS = OUT / "figures"

for d in [OUT, CH, FIGS]:
    d.mkdir(parents=True, exist_ok=True)


# thoát các ký tự đặc biệt để hiển thị an toàn trong tài liệu latex
def tex_esc(s: str) -> str:
    s = str(s)
    for a, b in [("\\", "\\textbackslash{}"), ("_", "\\_"), ("%", "\\%"), ("&", "\\&"), ("#", "\\#"), ("$", "\\$")]:
        s = s.replace(a, b)
    s = (s.replace("→", "$\\rightarrow$").replace("↔", "$\\leftrightarrow$")
          .replace("≥", "$\\geq$").replace("≤", "$\\leq$").replace("±", "$\\pm$")
          .replace("×", "$\\times$").replace("−", "-").replace("∩", "$\\cap$")
          .replace("∪", "$\\cup$").replace("∈", "$\\in$"))
    return s


# sao chép các hình ảnh vào thư mục biên dịch báo cáo
def copy_figures():
    src_figs = [
        (ARCH / "arch_overall.png", "arch_overall.png"),
        (ARCH / "crop_b2_esm2_homgraph.png", "crop_b2_esm2_homgraph.png"),
        (ARCH / "crop_b3_selfcore.png", "crop_b3_selfcore.png"),
        (ARCH / "crop_b5_adaptive_selftau.png", "crop_b5_adaptive_selftau.png"),
        (ARCH / "crop_b6_conformal_wprog.png", "crop_b6_conformal_wprog.png"),
        (ARCH / "plot_loss_lbfgs.png", "plot_loss_lbfgs.png"),
        (ARCH / "plot_sensitivity_plateaus.png", "plot_sensitivity_plateaus.png"),
        (B3 / "hinh_1_salmonella_lofo.png", "hinh_1_lo_trinh_hieu_nang.png"),
        (B3 / "hinh_2_selfcore_decouple.png", "hinh_2_selfcore_decouple.png"),
        (B3 / "hinh_3_fewshot_curves.png", "hinh_3_fewshot_curves.png"),
        (B3 / "hinh_4_cross_continent.png", "hinh_4_cross_continent_selftau.png"),
        (B3 / "hinh_5_q1_ml_abau_temporal.png", "hinh_5_ml_crossorder_temporal.png"),
        (B3 / "hinh_6_fair_ml_sensitivity.png", "hinh_6_fair_ml_sensitivity.png"),
        (B3 / "hinh_7_qrdr_crab_paer.png", "hinh_7_hbe_extensions.png"),
    ]
    for src, dst in src_figs:
        if src.exists():
            shutil.copy2(src, FIGS / dst)
        else:
            print(f"WARNING: missing figure {src}")


# trích xuất đoạn mã nguồn theo khoảng dòng từ tệp python
def extract_lines(rel_path: str, start: int, end: int) -> str:
    import unicodedata
    lines = (ROOT / rel_path).read_text(encoding="utf-8", errors="ignore").splitlines()
    chunk = lines[start - 1:end]
    clean = []
    for ln in chunk:
        ln = (ln.replace("→", "->").replace("≥", ">=").replace("≤", "<=")
                .replace("−", "-").replace("×", "x").replace("∈", "in")
                .replace("—", "--").replace("–", "-").replace("đ", "d").replace("Đ", "D"))
        ln = unicodedata.normalize("NFKD", ln).encode("ascii", "ignore").decode("ascii")
        clean.append(ln)
    return "\n".join(clean)


# tạo các bảng số liệu latex từ tệp kết quả csv
def build_latex_tables():
    t1 = pd.read_csv(B3 / "bang_1_salmonella_catalog_free.csv")
    rows1 = []
    for _, r in t1.iterrows():
        bold = "ESM-2 150M" in str(r["pipeline"])
        vals = [
            tex_esc(r["pipeline"]),
            tex_esc(r["catalog"]),
            f"{r['calls']*100:.1f}\\%",
            f"{int(r['misses'])} ({r['vme']*100:.2f}\\%)",
            f"{r['cov62']*100:.2f}\\%",
            f"{r['width']:.2f}",
            f"{r['ll']:.4f}",
            tex_esc(r["lofo_5"]),
        ]
        if bold:
            vals = [f"\\textbf{{{v}}}" for v in vals]
        rows1.append(" & ".join(vals) + " \\\\")
    tbl1 = "\n".join(rows1)

    t2 = pd.read_csv(B3 / "bang_2_fewshot_curves.csv")
    keep2 = ["ZeroShot_CoreMask", "Scratch_LinRaw", "Scratch_ESM2_Decoupled_SelfTau",
             "AdaptiveTransfer_NoTau", "AdaptiveTransfer_SelfTau"]
    t2s = t2[t2["method"].isin(keep2)].copy()
    rows2 = []
    for _, r in t2s.iterrows():
        sp = "\\textit{E. coli}" if r["species"] == "E_coli" else "\\textit{K. pneumoniae}"
        m = tex_esc(r["method"])
        bold = (r["method"] == "AdaptiveTransfer_SelfTau")
        vals = [
            sp, str(int(r["n_lab"])), m,
            f"{r['ll']:.4f}", f"{r['ea']*100:.2f}\\%",
            f"{r['vme']*100:.2f}\\%", f"{r['phu']*100:.2f}\\%", f"{r['rong']:.2f}"
        ]
        if bold:
            vals = [f"\\textbf{{{v}}}" for v in vals]
        rows2.append(" & ".join(vals) + " \\\\")
    tbl2 = "\n".join(rows2)

    t3 = pd.read_csv(B3 / "bang_3_cross_continent.csv")
    keep3 = ["ZeroShot_SelfDecouple", "Scratch_LinRaw", "AdaptiveTransfer_NoTau_Unw",
             "AdaptiveTransfer_SalTau_ProgESS", "AdaptiveTransfer_SelfTau_ProgESS",
             "AdaptiveTransfer_NoTau_ProgESS"]
    t3s = t3[t3["method"].isin(keep3)].copy()
    rows3 = []
    for _, r in t3s.iterrows():
        sp = "\\textit{E. coli}" if r["species"] == "E_coli" else "\\textit{K. pneumoniae}"
        bold = "SelfTau_ProgESS" in str(r["method"])
        vals = [
            sp, tex_esc(r["direction"]), tex_esc(r["method"]),
            f"{r['ll']:.4f}", f"{r['ea']*100:.2f}\\%",
            f"{r['vme']*100:.2f}\\%", f"{r['phu']*100:.2f}\\%", f"{r['rong']:.2f}"
        ]
        if bold:
            vals = [f"\\textbf{{{v}}}" for v in vals]
        rows3.append(" & ".join(vals) + " \\\\")
    tbl3 = "\n".join(rows3)

    t5 = pd.read_csv(B3 / "bang_5_fair_ml_baselines.csv")
    rows5 = []
    for _, r in t5.iterrows():
        bold = "UniMIC" in str(r["method"])
        vals = [
            tex_esc(r["regime"]), tex_esc(r["method"]),
            f"{r['ll']:.4f}", f"{r['vme']*100:.2f}\\%",
            f"{r['cov']*100:.2f}\\%", f"{r['auroc']:.4f}", f"{r['f1']:.4f}"
        ]
        if bold:
            vals = [f"\\textbf{{{v}}}" for v in vals]
        rows5.append(" & ".join(vals) + " \\\\")
    tbl5 = "\n".join(rows5)

    t6 = pd.read_csv(B3 / "bang_6_hbe_extensions.csv")
    rows6 = []
    for _, r in t6.iterrows():
        bold = ("UniMIC_QRDR" in str(r["method"])) or ("UniMIC_SelfTau" in str(r["method"]))
        vals = [
            tex_esc(r["regime"]), tex_esc(r["method"]),
            f"{r['ll']:.4f}", f"{r['ea']*100:.2f}\\%",
            f"{r['vme']*100:.2f}\\%", f"{r['cov']*100:.2f}\\%",
            f"{r['auroc']:.4f}", f"{r['f1']:.4f}"
        ]
        if bold:
            vals = [f"\\textbf{{{v}}}" for v in vals]
        rows6.append(" & ".join(vals) + " \\\\")
    tbl6 = "\n".join(rows6)

    t6w = pd.read_csv(B3 / "bang_6b_hbe_wilcoxon.csv")
    rows6w = []
    for _, r in t6w.iterrows():
        vals = [
            tex_esc(r["benchmark"]), tex_esc(r["baseline"]),
            f"{int(r['wins'])}/{int(r['n_pairs'])}",
            f"{r['diff_mean']:+.4f}",
            f"[{r['ci95_lo']:+.4f}, {r['ci95_hi']:+.4f}]",
            f"{r['wilcoxon_p']:.2e}",
        ]
        rows6w.append(" & ".join(vals) + " \\\\")
    tbl6w = "\n".join(rows6w)

    t5w = pd.read_csv(B3 / "bang_5b_fair_bootstrap_wilcoxon.csv")
    rows5w = []
    for _, r in t5w.iterrows():
        vals = [
            tex_esc(r["benchmark"]), tex_esc(r["baseline"]),
            f"{r['diff_mean']:+.4f}",
            f"[{r['ci95_lo']:+.4f}, {r['ci95_hi']:+.4f}]",
            f"{r['wilcoxon_p']:.2e}",
        ]
        rows5w.append(" & ".join(vals) + " \\\\")
    tbl5w = "\n".join(rows5w)

    s1 = pd.read_csv(B3 / "bang_s1_sens_selfcore.csv")
    rows_s1 = [
        f"{r['tau_tight']:.2f} & {r['p_core']:.2f} & {int(r['n_core_sal'])} & {int(r['n_core_ec'])} & "
        f"{int(r['sal10_sot'])} & {r['sal10_cov62']*100:.2f}\\% & {r['ec_fox_chac']*100:.2f}\\% & "
        f"{r['ec_aug_chac']*100:.2f}\\% & {r['ec_ll']:.4f} \\\\"
        for _, r in s1.iterrows()
    ]
    s2 = pd.read_csv(B3 / "bang_s2_sens_selftau_cc.csv")
    rows_s2 = [
        f"{r['lam_delta']:.1f} & {r['ll']:.4f} & {r['ea']*100:.2f}\\% & {r['phu']*100:.2f}\\% & {r['vme']*100:.2f}\\% \\\\"
        for _, r in s2.iterrows()
    ]
    s3 = pd.read_csv(B3 / "bang_s3_sens_rho_ess.csv")
    rows_s3 = [
        f"{r['rho_min']:.2f} & {r['cc_phu']*100:.2f}\\% & {r['cc_vme']*100:.2f}\\% & {r['cc_rong']:.2f} & "
        f"{int(r['sal10_sot'])} & {r['sal10_cov62']*100:.2f}\\% \\\\"
        for _, r in s3.iterrows()
    ]

    return dict(
        tbl1=tbl1, tbl2=tbl2, tbl3=tbl3, tbl5=tbl5, tbl5w=tbl5w,
        tbl6=tbl6, tbl6w=tbl6w,
        tbl_s1="\n".join(rows_s1), tbl_s2="\n".join(rows_s2), tbl_s3="\n".join(rows_s3),
    )


# ghi toàn bộ các tệp chương latex cho báo cáo tốt nghiệp
def write_all_files():
    copy_figures()
    T = build_latex_tables()

    main_tex = r"""\documentclass[a4paper,13pt,3p,twoside]{report}
\usepackage{scrextend}
\changefontsizes{13pt}
\usepackage[utf8]{vietnam}
\usepackage[top=2cm, bottom=2cm, left=3.5cm, right=2.5cm]{geometry}
\usepackage{xurl}
\usepackage{appendix}
\usepackage[english]{babel}
\usepackage{xcolor}
\usepackage{outlines}
\usepackage{graphicx}
\usepackage{fancybox}
\usepackage{indentfirst}
\usepackage{amsthm}
\usepackage{latexsym}
\usepackage{amsmath}
\usepackage{amssymb}
\usepackage{amsbsy}
\usepackage{times}
\usepackage{array}
\usepackage{booktabs}
\usepackage{longtable}
\usepackage{enumitem}
\usepackage{subfiles}
\usepackage{titlesec}
\usepackage{titletoc}
\usepackage{chngcntr}
\usepackage{pdflscape}
\usepackage{afterpage}
\usepackage[ruled,vlined,linesnumbered]{algorithm2e}
\usepackage{capt-of}
\usepackage{multirow}
\usepackage{fancyhdr}
\usepackage[font=small,labelfont=bf]{caption}
\usepackage{listings}
\usepackage{float}
\usepackage{subcaption}

\usepackage[nonumberlist, nopostdot, nogroupskip, acronym]{glossaries}
\usepackage{glossary-superragged}
\setglossarystyle{superraggedheaderborder}
\usepackage{setspace}
\usepackage{parskip}
\usepackage{tocbasic}

\usepackage[backend=bibtex,style=ieee]{biblatex}
\addbibresource{reference.bib}

\input{lstlisting}
\input{glossary}

\fancypagestyle{plain}{%
\fancyhf{}
\fancyfoot[RO,RE]{\thepage}
\renewcommand{\headrulewidth}{0pt}
\renewcommand{\footrulewidth}{0pt}}

\setlength{\headheight}{15pt}

\def \TITLE{UniMIC-ESM2: Drug-Catalog-Free Conformal MIC Prediction Across Bacterial Orders and Continents}
\def \AUTHOR{Nguyen Bich Loan}

\titleformat{\chapter}[hang]{\centering\bfseries}{CHAPTER \thechapter.\ }{0pt}{}[]
\titlespacing*{\chapter}{0pt}{-20pt}{20pt}

\titleformat{\section}[hang]{\bfseries}{\thechapter.\arabic{section}\ \ \ \ }{0pt}{}[]
\titlespacing{\section}{0pt}{\parskip}{0.5\parskip}

\titleformat{\subsection}[hang]{\bfseries}{\thechapter.\arabic{section}.\arabic{subsection}\ \ \ \ }{0pt}{}[]
\titlespacing{\subsection}{20pt}{\parskip}{0.5\parskip}

\renewcommand\thesubsubsection{\alph{subsubsection}}
\titleformat{\subsubsection}[hang]{\bfseries}{\alph{subsubsection}, \ }{0pt}{}[]
\titlespacing{\subsubsection}{35pt}{\parskip}{0.5\parskip}

\usepackage{hyperref}
\hypersetup{pdfborder = {0 0 0}, pdftitle={\TITLE}, pdfauthor={\AUTHOR}}
\usepackage[all]{hypcap}

\graphicspath{{figures/}{../figures/}}
\counterwithin{figure}{chapter}
\counterwithin{table}{chapter}
\counterwithin{equation}{chapter}

\title{\bf \TITLE}
\author{\AUTHOR}
\setcounter{secnumdepth}{3}

\theoremstyle{definition}
\newtheorem{definition}{Definition}[chapter]
\newtheorem{theorem}{Theorem}[chapter]
\newtheorem{proposition}{Proposition}[chapter]
\newtheorem{remark}{Remark}[chapter]
\newtheorem{example}{Example}[chapter]

\onehalfspacing
\setlength{\parskip}{6pt}
\setlength{\parindent}{15pt}

\begin{document}
\subfile{Cover}
\subfile{Cover2}

\pagestyle{empty}
\newpage
\pagenumbering{gobble}
\subfile{Chapter/0_2_Acknowledgment.tex}

\newpage
\pagenumbering{gobble}
\subfile{Chapter/0_3_Abstract.tex}

\newpage
\pagenumbering{gobble}
\renewcommand*\contentsname{TABLE OF CONTENTS}
\titlecontents{chapter}[0.0cm]{\bfseries\vspace{0.25cm}}{{\bfseries{\scshape} CHAPTER \thecontentslabel.\ }}{}{\titlerule*[0.3pc]{.}\contentspage}
\titlecontents{section}[0.0cm]{\vspace{0.18cm}}{\thecontentslabel \ }{}{\titlerule*[0.3pc]{.}\contentspage}
\titlecontents{subsection}[0.8cm]{\vspace{0.12cm}}{\thecontentslabel \ }{}{\titlerule*[0.3pc]{.}\contentspage}

\addtocontents{toc}{\protect\thispagestyle{empty}}
\tableofcontents
\thispagestyle{empty}
\cleardoublepage

\pagenumbering{roman}
\renewcommand{\listfigurename}{LIST OF FIGURES}
{\let\oldnumberline\numberline
\renewcommand{\numberline}{Figure~\oldnumberline}
\listoffigures}
\newpage

\renewcommand{\listtablename}{LIST OF TABLES}
{\let\oldnumberline\numberline
\renewcommand{\numberline}{Table~\oldnumberline}
\listoftables}
\newpage

\glsaddall
\renewcommand*{\acronymname}{LIST OF ABBREVIATIONS}
\renewcommand*{\entryname}{Abbreviation}
\renewcommand*{\descriptionname}{Definition}
\printnoidxglossaries

\renewcommand\appendixname{APPENDIX}
\renewcommand\appendixpagename{APPENDIX}
\renewcommand\appendixtocname{APPENDIX}
\renewcommand{\figurename}{Figure}
\renewcommand{\tablename}{Table}
\renewcommand{\chaptername}{CHAPTER}

\newpage
\pagenumbering{arabic}
\pagestyle{fancy}
\fancyhf{}
\fancyhead[RE, LO]{\small\leftmark}
\fancyfoot[RE, LO]{\thepage}

\chapter{INTRODUCTION}
\label{ch:intro}
\subfile{Chapter/1_Introduction}

\newpage
\chapter{LITERATURE REVIEW}
\label{ch:lit}
\subfile{Chapter/2_Literature_review}

\newpage
\chapter{METHODOLOGY AND SYSTEM ARCHITECTURE}
\label{ch:method}
\subfile{Chapter/3_Methodology}

\newpage
\chapter{THEORETICAL ANALYSIS AND ANTI-LEAKAGE GUARANTEES}
\label{ch:theory}
\subfile{Chapter/4_Theoretical_analysis}

\newpage
\chapter{IMPLEMENTATION AND NUMERICAL RESULTS}
\label{ch:results}
\subfile{Chapter/5_Numerical_results}

\newpage
\chapter{CONCLUSIONS AND FUTURE WORK}
\label{ch:concl}
\subfile{Chapter/6_Conclusions}

\newpage
\renewcommand\bibname{REFERENCES}
\printbibliography
\phantomsection\addcontentsline{toc}{chapter}{REFERENCES}

\appendixpage
\appendix
\addappheadtotoc
\titleformat{\chapter}[hang]{\centering\bfseries}{APPENDIX \thechapter.\ }{0pt}{}[]
\titlespacing*{\chapter}{0pt}{-20pt}{20pt}

\chapter{PREREGISTERED 96-TEST LEDGER AND REPRODUCIBILITY AUDIT}
\label{app:ledger}
\subfile{Chapter/Appendix_A}

\end{document}
"""
    (OUT / "main.tex").write_text(main_tex, encoding="utf-8")

    cover1 = r"""\documentclass[main.tex]{subfiles}
\begin{document}
\begin{titlepage}
\thispagestyle{empty}
\begin{center}
{\textbf{\large{HANOI UNIVERSITY OF SCIENCE AND TECHNOLOGY}}}\\[3.2cm]
{\textbf{\huge{GRADUATION RESEARCH II}}}\\[0.9cm]
{\textbf{\Large{UniMIC-ESM2: Drug-Catalog-Free Conformal MIC Prediction Across Bacterial Orders and Continents}}}\\[1.2cm]

{\textbf{\large{NGUYEN BICH LOAN}}}\\
{\large{loan.nb235966@sis.hust.edu.vn}}\\
{\large{Student ID: 20235966}}\\[0.5cm]
{\textbf{\large{Program: Global ICT}}}\\[3.5cm]

\begin{table}[H]
\centering
\resizebox{\textwidth}{!}{%
\begin{tabular}{ll}
\textbf{Supervisor:} & Nguyen Hong Quang \hspace{0.5cm} \\[0.45cm]
\textbf{Department:} & Computer Engineering \hspace{0.5cm} \\[0.45cm]
\textbf{School:} & School of Information and Communications Technology \hspace{0.5cm} \\[4.2cm]
\multicolumn{2}{c}{\textbf{HANOI, 2026}}
\end{tabular}%
}
\end{table}
\end{center}
\end{titlepage}
\end{document}
"""
    cover2 = cover1.replace(
        r"\textbf{Supervisor:} & Nguyen Hong Quang \hspace{0.5cm} \\[0.45cm]",
        r"\textbf{Supervisor:} & Nguyen Hong Quang \hspace{0.5cm} \underline{\hspace{3cm}} \\[0.25cm] & \multicolumn{1}{r}{Signature} \\[0.35cm]"
    )
    (OUT / "Cover.tex").write_text(cover1, encoding="utf-8")
    (OUT / "Cover2.tex").write_text(cover2, encoding="utf-8")

    lst_tex = r"""\definecolor{codebg}{rgb}{0.985,0.99,0.995}
\definecolor{codeframe}{rgb}{0.75,0.80,0.86}
\definecolor{codegray}{rgb}{0.38,0.42,0.48}
\definecolor{codekw}{rgb}{0.0,0.20,0.45}
\definecolor{codestr}{rgb}{0.0,0.42,0.36}

\lstdefinestyle{py}{
  language=Python,
  backgroundcolor=\color{white},
  rulecolor=\color{codeframe},
  basicstyle=\ttfamily\footnotesize,
  breaklines=true,
  breakatwhitespace=true,
  frame=single,
  framesep=5pt,
  numbers=left,
  numberstyle=\tiny\color{codegray},
  captionpos=b,
  showstringspaces=false,
  keywordstyle=\color{codekw}\bfseries,
  commentstyle=\color{codegray}\itshape,
  stringstyle=\color{codestr},
  tabsize=4,
  columns=fullflexible
}
\lstset{style=py}
"""
    (OUT / "lstlisting.tex").write_text(lst_tex, encoding="utf-8")

    glossary_tex = r"""\makenoidxglossaries
\newacronym{AMR}{AMR}{Antimicrobial Resistance}
\newacronym{AST}{AST}{Antimicrobial Susceptibility Testing}
\newacronym{AUROC}{AUROC}{Area Under the Receiver Operating Characteristic Curve}
\newacronym{BVBRC}{BV-BRC}{Bacterial and Viral Bioinformatics Resource Center}
\newacronym{CDS}{CDS}{Coding DNA Sequence}
\newacronym{CLSI}{CLSI}{Clinical and Laboratory Standards Institute}
\newacronym{CRAB}{CRAB}{Carbapenem-Resistant \textit{Acinetobacter baumannii}}
\newacronym{CV}{CV}{Cross-Validation}
\newacronym{EA}{EA}{Essential Agreement (within $\pm 1$ two-fold dilution)}
\newacronym{ESM2}{ESM-2}{Evolutionary Scale Modeling 2 (Protein Language Model)}
\newacronym{ESS}{ESS}{Kish Effective Sample Size}
\newacronym{EUCAST}{EUCAST}{European Committee on Antimicrobial Susceptibility Testing}
\newacronym{FDA}{FDA}{U.S. Food and Drug Administration}
\newacronym{GBDT}{GBDT}{Gradient Boosted Decision Trees}
\newacronym{LL}{LL}{Censored Held-Out Log-Likelihood (nats)}
\newacronym{LOFO}{LOFO}{Leave-One-Family-Out Evaluation}
\newacronym{ME}{ME}{Major Error (Susceptible isolate misclassified as Resistant)}
\newacronym{MIC}{MIC}{Minimum Inhibitory Concentration (mg/L)}
\newacronym{MLP}{MLP}{Multi-Layer Perceptron}
\newacronym{NDARO}{NDARO}{National Database of Antibiotic Resistant Organisms (NCBI)}
\newacronym{NLL}{NLL}{Negative Log-Likelihood}
\newacronym{OOF}{OOF}{Out-of-Fold}
\newacronym{ORF}{ORF}{Open Reading Frame}
\newacronym{PLM}{PLM}{Protein Language Model}
\newacronym{QRDR}{QRDR}{Quinolone Resistance-Determining Region (\textit{gyrA}, \textit{parC})}
\newacronym{RF}{RF}{Random Forest}
\newacronym{SARPLLM}{SARPLLM}{\textit{Salmonella} AMR Predictive Large Language Model (You et al., 2025)}
\newacronym{VME}{VME}{Very Major Error (Resistant isolate misclassified as Susceptible)}
\newacronym{WGS}{WGS}{Whole-Genome Sequencing}
\newacronym{WHO}{WHO}{World Health Organization}
"""
    (OUT / "glossary.tex").write_text(glossary_tex, encoding="utf-8")

    ref_bib = r"""@article{you2025sarpllm,
  author  = {You, Y. and Tan, K. and Jiang, Z. and Zhang, L.},
  title   = {Developing a predictive platform for {Salmonella} antimicrobial resistance based on a large language model and quantum computing},
  journal = {Engineering},
  year    = {2025},
  volume  = {48},
  pages   = {174--184},
  doi     = {10.1016/j.eng.2025.01.013}
}
@article{murray2022global,
  author  = {Murray, C. J. L. and Ikuta, K. S. and Sharara, F. and others},
  title   = {Global burden of bacterial antimicrobial resistance in 2019: a systematic analysis},
  journal = {The Lancet},
  year    = {2022},
  volume  = {399},
  number  = {10325},
  pages   = {629--655}
}
@article{lin2023esm2,
  author  = {Lin, Z. and Akin, H. and Rao, R. and Hie, B. and Zhu, Z. and Lu, W. and Smetanin, N. and Verkuil, R. and Kabeli, O. and Shmueli, Y. and others},
  title   = {Evolutionary-scale prediction of atomic-level protein structure with a language model},
  journal = {Science},
  year    = {2023},
  volume  = {379},
  number  = {6637},
  pages   = {1123--1130}
}
@article{ahmad2022chemberta2,
  author  = {Ahmad, W. and Simon, E. and Chithrananda, S. and Grand, G. and Ramsundar, B.},
  title   = {{ChemBERTa-2}: Towards chemical foundation models},
  journal = {arXiv preprint arXiv:2209.01712},
  year    = {2022}
}
@article{nguyen2019using,
  author  = {Nguyen, M. and Long, S. W. and McDermott, P. F. and Olsen, R. J. and Olson, R. and Stevens, R. L. and Davis, J. J.},
  title   = {Using machine learning to predict antimicrobial {MICs} and associated genomic features for nontyphoidal {Salmonella}},
  journal = {Journal of Clinical Microbiology},
  year    = {2019},
  volume  = {57},
  number  = {2},
  pages   = {e01260-18}
}
@article{olson2023bvbrc,
  author  = {Olson, R. D. and Assaf, R. and Brettin, T. and Conrad, N. and Cucinell, C. and Davis, J. J. and others},
  title   = {Introducing the {Bacterial and Viral Bioinformatics Resource Center (BV-BRC)}: a resource combining {PATRIC}, {IRD} and {ViPR}},
  journal = {Nucleic Acids Research},
  year    = {2023},
  volume  = {51},
  number  = {D1},
  pages   = {D678--D689}
}
@article{feldgarden2021amrfinderplus,
  author  = {Feldgarden, M. and Brover, V. and Gonzalez-Escalona, N. and Frye, J. G. and Haendiges, J. and Haft, D. H. and others},
  title   = {{AMRFinderPlus} and the {Reference Gene Catalog} facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence},
  journal = {Scientific Reports},
  year    = {2021},
  volume  = {11},
  pages   = {12728}
}
@article{earle2016identifying,
  author  = {Earle, S. G. and Wu, C.-H. and Charlesworth, J. and Stoesser, N. and Gordon, N. C. and Walker, T. M. and others},
  title   = {Identifying lineage effects when controlling for population structure improves power in bacterial association studies},
  journal = {Nature Microbiology},
  year    = {2016},
  volume  = {1},
  pages   = {16041}
}
@inproceedings{tibshirani2019conformal,
  author    = {Tibshirani, R. J. and Foygel Barber, R. and Candes, E. and Ramdas, A.},
  title     = {Conformal prediction under covariate shift},
  booktitle = {Advances in Neural Information Processing Systems (NeurIPS)},
  year      = {2019},
  volume    = {32},
  pages     = {2530--2540}
}
@book{vovk2005algorithmic,
  author    = {Vovk, V. and Gammerman, A. and Shafer, G.},
  title     = {Algorithmic Learning in a Random World},
  publisher = {Springer},
  year      = {2005}
}
@article{angelopoulos2023conformal,
  author  = {Angelopoulos, A. N. and Bates, S.},
  title   = {Conformal prediction: a gentle introduction},
  journal = {Foundations and Trends in Machine Learning},
  year    = {2023},
  volume  = {16},
  number  = {4},
  pages   = {494--591}
}
@article{mccullagh1980regression,
  author  = {McCullagh, P.},
  title   = {Regression models for ordinal data},
  journal = {Journal of the Royal Statistical Society: Series B},
  year    = {1980},
  volume  = {42},
  number  = {2},
  pages   = {109--127}
}
@book{kish1965survey,
  author    = {Kish, L.},
  title     = {Survey Sampling},
  publisher = {John Wiley \& Sons},
  year      = {1965}
}
@misc{clsi2024m100,
  author = {{Clinical and Laboratory Standards Institute}},
  title  = {Performance Standards for Antimicrobial Susceptibility Testing, {CLSI} Supplement {M100}, 34th ed.},
  year   = {2024}
}
@misc{fda2009ast,
  author = {{U.S. Food and Drug Administration}},
  title  = {Class {II} Special Controls Guidance Document: Antimicrobial Susceptibility Test ({AST}) Systems},
  year   = {2009}
}
@misc{who2024bppl,
  author = {{World Health Organization}},
  title  = {{WHO} Bacterial Priority Pathogens List, 2024: Bacterial pathogens of public health importance to guide research, development and strategies to prevent and control antimicrobial resistance},
  year   = {2024}
}
@article{hooper2015mechanisms,
  author  = {Hooper, D. C. and Jacoby, G. A.},
  title   = {Mechanisms of drug resistance: quinolone resistance},
  journal = {Annals of the New York Academy of Sciences},
  year    = {2015},
  volume  = {1354},
  number  = {1},
  pages   = {12--31}
}
@article{jacoby2009ampc,
  author  = {Jacoby, G. A.},
  title   = {{AmpC} $\beta$-lactamases},
  journal = {Clinical Microbiology Reviews},
  year    = {2009},
  volume  = {22},
  number  = {1},
  pages   = {161--182}
}
@article{pages2008porins,
  author  = {Pag{\`e}s, J.-M. and James, C. E. and Winterhalter, M.},
  title   = {The porin and the permeating antibiotic: a selective diffusion barrier in {Gram}-negative bacteria},
  journal = {Nature Reviews Microbiology},
  year    = {2008},
  volume  = {6},
  number  = {12},
  pages   = {893--903}
}
@article{lister2009paeruginosa,
  author  = {Lister, P. D. and Wolter, D. J. and Hanson, N. D.},
  title   = {Antibacterial-resistant \textit{Pseudomonas aeruginosa}: clinical impact and complex regulation of chromosomally encoded resistance mechanisms},
  journal = {Clinical Microbiology Reviews},
  year    = {2009},
  volume  = {22},
  number  = {4},
  pages   = {582--610}
}
@article{kapoor2023leakage,
  author  = {Kapoor, S. and Narayanan, A.},
  title   = {Leakage and the reproducibility crisis in machine-learning-based science},
  journal = {Patterns},
  year    = {2023},
  volume  = {4},
  number  = {9},
  pages   = {100804}
}
@misc{ultralytics2024leakage,
  author = {{Ultralytics}},
  title  = {Data Leakage in Machine Learning — Glossary and Prevention Guide},
  year   = {2024},
  url    = {https://www.ultralytics.com/vi/glossary/data-leakage}
}
@article{walsh2021dome,
  author  = {Walsh, I. and Fishman, D. and Garcia-Gasulla, D. and others},
  title   = {{DOME}: recommendations for supervised machine learning validation in biology},
  journal = {Nature Methods},
  year    = {2021},
  volume  = {18},
  pages   = {1122--1127}
}
@article{collins2024tripodai,
  author  = {Collins, G. S. and Moons, K. G. M. and Dhiman, P. and others},
  title   = {{TRIPOD+AI} statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods},
  journal = {BMJ},
  year    = {2024},
  volume  = {385},
  pages   = {e078378}
}
@article{byrd1995lbfgsb,
  author  = {Byrd, R. H. and Lu, P. and Nocedal, J. and Zhu, C.},
  title   = {A limited memory algorithm for bound constrained optimization},
  journal = {SIAM Journal on Scientific Computing},
  year    = {1995},
  volume  = {16},
  number  = {5},
  pages   = {1190--1208}
}
@article{alcock2023card,
  author  = {Alcock, B. P. and Huynh, W. and Chalil, R. and Smith, K. W. and Raphenya, A. R. and others},
  title   = {{CARD 2023}: expanded curation, support for machine learning, and resistome prediction at the {Comprehensive Antibiotic Resistance Database}},
  journal = {Nucleic Acids Research},
  year    = {2023},
  volume  = {51},
  number  = {D1},
  pages   = {D690--D699}
}
@article{bortolaia2020resfinder,
  author  = {Bortolaia, V. and Kaas, R. S. and Ruppe, E. and Roberts, M. C. and Schwarz, S. and others},
  title   = {{ResFinder 4.0} for predictions of phenotypes from genotypes},
  journal = {Journal of Antimicrobial Chemotherapy},
  year    = {2020},
  volume  = {75},
  number  = {12},
  pages   = {3491--3500}
}
@article{drouin2019interpretable,
  author  = {Drouin, A. and Letarte, G. and Raymond, F. and Marchand, M. and Corbeil, J. and Laviolette, F.},
  title   = {Interpretable genotype-to-phenotype classifiers with performance guarantees},
  journal = {Scientific Reports},
  year    = {2019},
  volume  = {9},
  pages   = {4071}
}
@article{moradigaravand2018prediction,
  author  = {Moradigaravand, D. and Palm, M. and Farewell, A. and Mustonen, V. and Warringer, J. and Parts, L.},
  title   = {Prediction of antibiotic resistance in \textit{Escherichia coli} from large-scale pan-genome data},
  journal = {PLOS Computational Biology},
  year    = {2018},
  volume  = {14},
  number  = {12},
  pages   = {e1006258}
}
@article{hicks2019evaluation,
  author  = {Hicks, A. L. and Wheeler, N. and S{\'a}nchez-Bus{\'o}, L. and Rakeman, J. L. and Harris, S. R. and Grad, Y. H.},
  title   = {Evaluation of parameters affecting performance and reliability of machine learning-based antibiotic susceptibility testing from whole genome sequencing data},
  journal = {PLOS Computational Biology},
  year    = {2019},
  volume  = {15},
  number  = {9},
  pages   = {e1007349}
}
"""
    (OUT / "reference.bib").write_text(ref_bib, encoding="utf-8")

    ack_tex = r"""\documentclass[../main.tex]{subfiles}
\begin{document}
\begin{center}
\Large{\textbf{ACKNOWLEDGMENT}}
\end{center}
\vspace{1.0cm}

I would like to express my deepest gratitude to my supervisor, Dr.\ Nguyen Hong Quang, Department of Computer Engineering, School of Information and Communications Technology (SoICT), Hanoi University of Science and Technology (HUST), for his dedicated mentorship, critical scientific feedback, and continuous encouragement throughout Graduation Research II. His rigorous insistence on preventing data leakage, documenting exact tensor specifications, and verifying every experimental claim directly shaped the preregistered methodology and automated verification suite presented in this thesis.

I am also grateful to the faculty members of the Global ICT program at SoICT--HUST for providing a strong foundation in machine learning, statistical modeling, and software engineering. Furthermore, I acknowledge the open scientific resources that made this large-scale multi-order validation possible: the Bacterial and Viral Bioinformatics Resource Center (BV-BRC) for curated laboratory broth-dilution antimicrobial susceptibility data, the National Center for Biotechnology Information (NCBI) RefSeq/NDARO protein repository, and Meta AI for releasing the open-source ESM-2 protein language models.

Finally, I thank my family and peers for their steady support during the research and writing of this report.

\vspace{1.2cm}
\begin{flushright}
\begin{tabular}{@{}c@{}}
Hanoi, 2026\\
\textbf{Nguyen Bich Loan}
\end{tabular}
\end{flushright}
\end{document}
"""
    (CH / "0_2_Acknowledgment.tex").write_text(ack_tex, encoding="utf-8")

    abs_tex = r"""\documentclass[../main.tex]{subfiles}
\begin{document}
\begin{center}
\Large{\textbf{ABSTRACT}}
\end{center}
\vspace{0.8cm}

Genomic antimicrobial susceptibility prediction promises rapid therapeutic guidance and epidemiological surveillance, yet existing pipelines face five coupled failure modes when translated from near-clonal benchmarks (such as You et al., \textit{Engineering} 2025, trained on 1,167 \textit{Salmonella} Typhimurium isolates for binary S/R classification) into multi-hospital deployment: (1) loss of quantitative censored Minimum Inhibitory Concentration (\gls{MIC}) distributions and calibrated clinical uncertainty; (2) dependence on manually curated gene-to-drug mapping catalogs that fail on unseen resistance families; (3) false-positive collisions between intrinsic chromosomal core genes (e.g., \textit{E.\ coli} \texttt{blaEC}) and acquired plasmid determinants in protein embedding spaces; (4) degenerate ordinal cutpoint collapse caused by asymmetric commercial \gls{AST} panels across continents; and (5) covariate-shift coverage collapse across bacterial lineages, genera, orders, and collection years.

Through ten consecutive preregistered, falsifiable experimental rounds (\texttt{HAV}--\texttt{HBE}; 96 prospective hypotheses: 64 passed, 32 failed versus 23.55 expected misses), this thesis introduces and validates \textbf{\texttt{UniMIC-ESM2}}, a drug-mapping catalog-free censored ordinal \gls{MIC} prediction framework uniting five analytically tractable modules and one modular chromosomal extension: (i) a frozen \texttt{ESM-2 150M} centered-cosine protein homology graph with degree-normalized max-pooling; (ii) source-free unsupervised core--accessory decoupling (\texttt{SelfCoreDecouple}); (iii) nested cross-validated empirical-Bayes transfer (\texttt{AdaptiveTransfer}); (iv) source-free two-fold dilution threshold-geometry regularization (\texttt{SelfTau}); (v) prognostic-score covariate-shift conformal calibration with an unsupervised Kish effective-sample-size floor (\texttt{w\_prog\_ess}); and (vi) an optional eight-feature unsupervised chromosomal \gls{QRDR}/\textit{Porin} extension.

Evaluated blindly across \textbf{26,780 unique external laboratory broth-dilution MICs} spanning \textbf{4,503 deduplicated genomes, five bacterial genera, three bacterial orders} (\textit{Enterobacterales}, \textit{Moraxellales}, and \textit{Pseudomonadales}), and \textbf{669 RefSeq proteins}, \texttt{UniMIC-ESM2} achieves \textbf{2.12\% \gls{VME}} (46/2,172; 97.88\% resistant sensitivity and 83.05\% confident susceptible clearance), \textbf{0.9847 S/R AUROC}, \textbf{91.51\% two-sided coverage}, and record held-out log-likelihood (\textbf{$-0.9606$ nats}) across 10 unseen \textit{Salmonella} serovars---statistically outperforming both class-balanced and fair unweighted (\texttt{class\_weight=None}) \gls{GBDT}, Random Forest, \gls{MLP}, 3-mer \gls{GBDT}, and \texttt{GBDT\_on\_ESM2\_HomGraph} (two-sided paired Wilcoxon $p = 2.94\times 10^{-8}$ to $0.0213$) while cutting \gls{VME} 20-fold to 23-fold and transferring \textbf{4/5} strictly held-out gene families (0/5 for baselines). \texttt{SelfCoreDecouple} reaches \textbf{225/225 (100.0\%)} chromosomal core precision across four target genera and three orders with zero carbapenemase false positives. Across four real cross-continent deployments, \texttt{SelfTau} rescues narrow-panel cutpoint collapse ($-2.289 \rightarrow -1.355$ nats; $+11.85$ nats on EU$\rightarrow$NA nalidixic acid) and \texttt{w\_prog\_ess} restores coverage from \textbf{76.48\% to 90.50\%}. Adding the eight \gls{QRDR}/\textit{Porin} features gains \textbf{$+0.404$ nats} on prospective 2013--2022 \textit{E.\ coli} shift and achieves \textbf{0.00\%} ciprofloxacin \gls{VME}. Every claim is reproduced by a single automated audit script (\texttt{soat\_ban\_thao\_3.py}: \textbf{104/104 exact matches}) on standard laptop CPU hardware.

\vspace{0.8cm}
\begin{flushright}
\begin{tabular}{@{}c@{}}
Student\\
\textbf{Nguyen Bich Loan}
\end{tabular}
\end{flushright}
\end{document}
"""
    (CH / "0_3_Abstract.tex").write_text(abs_tex, encoding="utf-8")

    ch1 = r"""\documentclass[../main.tex]{subfiles}
\begin{document}

\section{Clinical Context and Problem Statement}
\label{sec:ch1_problem}

Antimicrobial resistance (\gls{AMR}) represents one of the defining global public-health threats of the twenty-first century, with systematic global analyses attributing 1.27 million direct deaths and 4.95 million associated deaths annually to drug-resistant bacterial infections \cite{murray2022global}. Among Gram-negative pathogens, enteric bacteria of the order \textit{Enterobacterales} (\textit{Salmonella enterica}, \textit{Escherichia coli}, \textit{Klebsiella pneumoniae}) and non-fermenting opportunistic hospital pathogens of the orders \textit{Moraxellales} (\textit{Acinetobacter baumannii}) and \textit{Pseudomonadales} (\textit{Pseudomonas aeruginosa}) account for the highest clinical mortality burden and occupy the Critical and High Priority tiers of the 2024 \gls{WHO} Bacterial Priority Pathogens List \cite{who2024bppl}.

In clinical microbiology laboratories, therapeutic selection depends on phenotypic Antimicrobial Susceptibility Testing (\gls{AST}), with broth microdilution serving as the international reference standard. In broth microdilution, bacterial isolates are exposed to two-fold serial dilutions of an antibiotic (for example, $0.25, 0.5, 1, 2, 4, 8, 16, 32, 64$ mg/L) to determine the Minimum Inhibitory Concentration (\gls{MIC}), defined as the lowest concentration that inhibits visible growth. Clinicians then map the \gls{MIC} onto categorical interpretations---Susceptible (S), Intermediate (I), or Resistant (R)---using standardized breakpoints published by \gls{CLSI} \cite{clsi2024m100} or \gls{EUCAST}. Although phenotypically authoritative, culture-based \gls{AST} requires 24 to 72 hours after specimen collection, forcing clinicians to initiate empirical broad-spectrum therapy in critically ill patients before definitive susceptibility results become available.

Whole-Genome Sequencing (\gls{WGS}) provides a complementary pathway: sequencing an isolate's complete genome within hours allows computational models to infer susceptibility directly from genomic sequences \cite{nguyen2019using}. Formally, the computational problem addressed in this thesis is stated as follows:

\begin{definition}[Censored Quantitative MIC Prediction with Uncertainty]
Given the assembled genome $G_i$ of bacterial isolate $i$ and an antimicrobial agent $d$ defined on an ordered two-fold dilution ladder $\mathcal{M}_d = \{m_0 < m_1 < \dots < m_{K_d-1}\}$ (expressed in $\log_2$ mg/L units), predict:
\begin{enumerate}[leftmargin=22pt]
    \item A calibrated probability distribution $\hat{P}_{i,d} = (\hat{p}_{i,d,0}, \dots, \hat{p}_{i,d,K_d-1}) \in \Delta^{K_d-1}$ over all $K_d$ dilution bins, trained cleanly on a mixture of exact ($=$), left-censored ($\leq$), and right-censored ($>$) laboratory observations;
    \item A distribution-free two-sided conformal prediction set $\mathcal{C}_{1-\alpha}(G_i, d) \subseteq \mathcal{M}_d$ satisfying the finite-sample marginal coverage target $\mathbb{P}(Y_{i,d} \in \mathcal{C}_{1-\alpha}(G_i, d)) \geq 1 - \alpha$ (at $1 - \alpha = 0.90$) under realistic covariate shift; and
    \item A conservative one-sided upper bound $U_{i,d} \in \mathcal{M}_d$ enabling confident susceptible clearance ($U_{i,d} \leq S_{\max,d}$) while rigorously controlling Very Major Errors (\gls{VME}, misclassifying a truly resistant isolate as susceptible).
\end{enumerate}
\end{definition}

In clinical practice, classification errors are severely asymmetric. A \gls{VME} (true Resistant predicted as Susceptible) risks administering an ineffective drug to a septic patient and is strictly bounded by \gls{FDA} guidance for standalone \gls{AST} devices ($\text{VME} \leq 1.5\%$ and Essential Agreement $\text{EA} \geq 90\%$) \cite{fda2009ast}. Conversely, a Major Error (\gls{ME}, true Susceptible predicted as Resistant) leads to unnecessary escalation to last-resort agents such as carbapenems or colistin. Consequently, a clinically responsible genomic prediction system must neither collapse into uncalibrated binary hard decisions nor claim standalone diagnostic accuracy where biological limits exist; instead, it must quantify its own uncertainty so that clear cases can be acted upon while ambiguous cases are deferred to confirmatory phenotypic \gls{AST}.

\section{Critical Analysis of the Baseline Paper (You et al., 2025)}
\label{sec:ch1_baseline}

A prominent recent benchmark in this domain is the \gls{SARPLLM} platform introduced by You, Tan, Jiang, and Zhang in \textit{Engineering} (2025, Vol.\ 48, pp.\ 174--184) \cite{you2025sarpllm}. You et al.\ combined Chi-square ($\chi^2$) and Conditional Mutual Information Maximization (CMIM) feature selection, quantum-inspired synthetic oversampling (QSMOTEN), and Low-Rank Adaptation (LoRA) fine-tuning of the Qwen2 large language model to predict binary antimicrobial resistance phenotypes across five antibiotics in \textit{Salmonella}. While \gls{SARPLLM} demonstrated the feasibility of adapting general-purpose language models to genomic tables, translating its pipeline to multi-hospital genomic surveillance reveals five foundational engineering and statistical bottlenecks:

\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Binary S/R Collapse and Missing Uncertainty Quantification:} By discretizing all phenotypes into binary Resistant/Susceptible labels, \gls{SARPLLM} discards the quantitative two-fold dilution ladder and cannot exploit censored laboratory records ($\leq c$ or $> c$), which comprise up to 91\% of clinical records in hospital cohorts such as \textit{A.\ baumannii}. Furthermore, binary point predictions offer no finite-sample coverage guarantee or deferral mechanism to bound \gls{VME}.
    \item \textbf{Near-Clonal Single-Serovar Scope and Feature-Selection Leakage Risk:} You et al.\ evaluated 1,167 genomes drawn from a single near-clonal serovar (\textit{Salmonella} Typhimurium) using random train/test partitions after global $\chi^2$+CMIM selection. In bacterial genomics, strong phylogenetic linkage causes genetically nearly identical sibling isolates to populate both training and testing splits, inflating apparent accuracy while masking poor generalization to unseen serovars, species, or continents \cite{earle2016identifying, kapoor2023leakage}.
    \item \textbf{Inability to Generalize to Unseen Resistance Gene Families:} Treating discrete gene identifiers as fixed text tokens---or relying on manually curated gene-to-drug mapping catalogs such as ResFinder \cite{bortolaia2020resfinder} and CARD \cite{alcock2023card}---prevents zero-shot transfer when an emerging resistance family (for instance, \texttt{cmlA} replacing \texttt{floR}, or \texttt{blaFOX} replacing \texttt{blaCMY}) appears in a new outbreak.
    \item \textbf{Unaddressed Cross-Species, Cross-Order, and Cross-Continent Shifts:} Real surveillance networks span diverse bacterial genera and orders (\textit{E.\ coli}, \textit{K.\ pneumoniae}, \textit{A.\ baumannii}, \textit{P.\ aeruginosa}) equipped with distinct intrinsic chromosomal genes, divergent hospital carbapenemase repertoires, and heterogeneous commercial \gls{AST} cards (e.g., Vitek vs.\ Sensititre panels) whose censoring boundaries differ sharply across North America, Europe, and Southeast Asia.
    \item \textbf{Heavy GPU Footprint, Low Interpretability, and Absence of Preregistration:} Fine-tuning multi-billion-parameter LLMs via LoRA requires substantial GPU memory, yields opaque attention weights, and was evaluated without preregistered falsifiable hypotheses or automated reproducibility verification.
\end{enumerate}

\section{Research Objectives and Ten-Round Preregistered Discipline}
\label{sec:ch1_objectives}

The overarching objective of this Graduation Research II project is to engineer, mathematically formalize, and rigorously validate a \textbf{drug-mapping catalog-free}, uncertainty-calibrated, CPU-efficient censored ordinal \gls{MIC} framework---\textbf{\texttt{UniMIC-ESM2}}---that systematically resolves all five bottlenecks identified above while remaining 100\% transparent about biological and statistical boundaries.

To eliminate hindsight bias and selective reporting (\textit{p}-hacking), the entire research program was executed across \textbf{ten consecutive preregistered, falsifiable experimental rounds (\texttt{HAV} through \texttt{HBE})}. Before executing code in each round, an immutable \texttt{PREREGISTRATION\_*.md} protocol specifying exact primary hypotheses, negative-control sanity gates (\texttt{G0a}/\texttt{G0b}), prior confidence probabilities, and pass/fail thresholds was written and locked. Across all ten rounds, \textbf{96 falsifiable predictions} were scored prospectively: \textbf{64 passed and 32 failed} against a prior expected miss count of \textbf{23.55} (well-calibrated scientific humility). Every failure drove a principled mechanistic discovery rather than post-hoc tuning:
\begin{itemize}[leftmargin=20pt]
    \item Round \texttt{HAV} proved that frozen protein language model (\texttt{ESM-2}) homology graphs transfer unseen resistance families (4/5 vs.\ 0/5 for 3-mer/discrete models), whereas residue-level cross-attention suffered random-seed instability on \texttt{blaCMY-2}.
    \item Round \texttt{HAW} introduced prognostic-score covariate-shift conformal weighting with an unsupervised Kish \gls{ESS} floor (\texttt{w\_prog\_ess}) and scaled the encoder to \texttt{ESM-2 150M}.
    \item Round \texttt{HAX} expanded blindly to \textit{E.\ coli} and \textit{K.\ pneumoniae} and uncovered the \texttt{blaEC} intrinsic chromosomal core collision in \textit{E.\ coli}.
    \item Rounds \texttt{HAY} and \texttt{HAZ} solved the collision with source-free unsupervised \texttt{SelfCoreDecouple} and solved cross-species negative transfer on carbapenemase-producing \textit{K.\ pneumoniae} with nested cross-validated \texttt{AdaptiveTransfer}.
    \item Rounds \texttt{HBA} and \texttt{HBB} diagnosed narrow commercial \gls{AST} panel cutpoint explosion across four real continents and proved that source-free two-fold spacing regularization (\texttt{SelfTau}) beats both \texttt{NoTau} and \textit{Salmonella}-anchored \texttt{SalTau}, confirmed causally under synthetic Vitek censoring.
    \item Rounds \texttt{HBC} and \texttt{HBD} validated cross-order transfer to \gls{WHO} Critical Priority-1 \textit{A.\ baumannii}, temporal shift across 2001--2022, fair unweighted ML baselines (\texttt{class\_weight=None} and \texttt{GBDT\_on\_ESM2\_HomGraph}), and wide flat hyperparameter sensitivity plateaus.
    \item Round \texttt{HBE} added the modular unsupervised chromosomal \gls{QRDR}/\textit{Porin} extension, expanded \textit{A.\ baumannii} \gls{CRAB} to 6 drugs (828 exact MICs), and introduced a third bacterial order (\textit{Pseudomonas aeruginosa}, 1,490 exact MICs).
\end{itemize}

\section{Summary of Core Contributions}
\label{sec:ch1_contrib}

This thesis makes six concrete, verified contributions relative to You et al.\ (2025) \cite{you2025sarpllm} and prior genomic \gls{MIC} modeling literature:

\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Drug-Mapping Catalog-Free \texttt{ESM-2 150M} Homology Graph:} Replaces manual gene-to-drug mapping tables with a frozen \texttt{ESM-2 150M} ($d=640$) centered-cosine graph ($\tau_{\text{hom}}=0.85$) and degree-normalized max-pooling, achieving \textbf{2.12\% \gls{VME}} (46/2,172), \textbf{0.9847 AUROC}, \textbf{91.51\% coverage}, and \textbf{$-0.9606$ nats \gls{LL}} across 10 unseen \textit{Salmonella} serovars while transferring \textbf{4/5} strictly held-out resistance gene families (\texttt{LOFO}).
    \item \textbf{Source-Free Unsupervised \texttt{SelfCoreDecouple}:} Automatically separates intrinsic chromosomal core orthologs from acquired accessory genes using zero labels and zero source-species information, attaining \textbf{225/225 (100.0\%) biological precision} across four target genera and three bacterial orders with zero carbapenemase false positives, rescuing zero-shot \textit{E.\ coli} cefoxitin calls \textbf{15-fold} (5.2\% $\rightarrow$ 77.5\%) and amoxicillin/clavulanate calls \textbf{195-fold} (0.3\% $\rightarrow$ 50.8\%).
    \item \textbf{Adaptive Empirical-Bayes Transfer (\texttt{AdaptiveTransfer}) and Source-Free Threshold Geometry (\texttt{SelfTau}):} Prevents negative transfer via nested 3-fold \gls{CV} inside training splits (shutting off the \textit{Salmonella} prior 90\% of the time on \textit{K.\ pneumoniae} cefoxitin to learn \texttt{blaKPC}/\texttt{blaNDM-1}/\texttt{blaOXA-48}) and eliminates narrow-panel cutpoint explosion across four continents ($-2.289 \rightarrow -1.355$ nats; $+11.85$ nats on EU$\rightarrow$NA nalidixic acid; 6/6 drugs under Vitek causal ablation).
    \item \textbf{Prognostic-Score Weighted Conformal Calibration with Kish \gls{ESS} Floor (\texttt{w\_prog\_ess}):} Restores collapsed four-continent unweighted conformal coverage from \textbf{76.48\% to 90.50\%} (nalidixic acid $16.3\% \rightarrow 99.9\%$) without touching target labels and without suffering high-dimensional density-ratio collapse.
    \item \textbf{Modular Unsupervised Chromosomal \gls{QRDR}/\textit{Porin} Extension and Multi-Order Validation:} Evaluated blindly across \textbf{26,780 unique external laboratory broth-dilution MICs} (\textbf{4,503 genomes, 5 genera, 3 bacterial orders, 669 RefSeq proteins}), proving \texttt{\#1} held-out \gls{LL} on both 6-drug \gls{CRAB} \textit{A.\ baumannii} ($-0.9061$, 89.9\% coverage, 0.9045 carbapenem AUROC) and 3rd-order \textit{P.\ aeruginosa} ($-1.4327$, 91.1\% coverage, 30/30 wins vs.\ \texttt{GBDT\_Fair} at $p=1.86\times 10^{-9}$), while 8 unsupervised \gls{QRDR}/\textit{Porin} features gain \textbf{$+0.404$ nats} on 2013--2022 \textit{E.\ coli} temporal shift and drive ciprofloxacin \gls{VME} to \textbf{0.00\%}.
    \item \textbf{End-to-End Anti-Leakage Architecture and 104/104 Automated Verification:} Every dataset split, analytical gradient ($<10^{-6}$), sensitivity plateau, and table entry is audited automatically in $\sim 20$ seconds on a standard laptop CPU by \texttt{code/gr1\_mic/soat\_ban\_thao\_3.py} (\textbf{104/104 exact matches}) and publicly released at \url{https://github.com/bennyy117/adaptive_salmonella}.
\end{enumerate}

\section{Organization of the Report}
\label{sec:ch1_org}

The remainder of this report is structured as follows. Chapter~\ref{ch:lit} reviews biological resistance mechanisms in Gram-negative bacteria, prior genomic \gls{AST} modeling paradigms, protein language models, censored ordinal regression, conformal prediction under covariate shift, and data leakage in computational biology. Chapter~\ref{ch:method} details the seven-block \texttt{UniMIC-ESM2} system architecture, exact dataset schemas, vector/matrix dimensions, mathematical formulations, and concrete numerical tensor walkthroughs. Chapter~\ref{ch:theory} establishes the theoretical foundations, including exact analytical gradient derivations, cutpoint degeneracy analysis, weighted conformal exchangeability proofs, Kish \gls{ESS} bisection invariance, and a seven-vector anti-leakage audit. Chapter~\ref{ch:results} documents the Python implementation, real L-BFGS-B optimization traces, hyperparameter sensitivity plateaus, and comprehensive experimental results across all five genera, three orders, four continents, and temporal splits, together with honest negative findings. Chapter~\ref{ch:concl} summarizes conclusions, clinical deployment boundaries, and future research directions. Appendix~\ref{app:ledger} documents the full 96-test preregistered ledger and automated reproducibility verification specification.

\end{document}
"""
    (CH / "1_Introduction.tex").write_text(ch1, encoding="utf-8")

    ch2 = r"""\documentclass[../main.tex]{subfiles}
\begin{document}

\section{Molecular Mechanisms of Antimicrobial Resistance in Gram-Negative Pathogens}
\label{sec:ch2_bio}

Accurate genomic prediction of quantitative \gls{MIC} values requires aligning model representations with the underlying molecular biology of bacterial resistance. Across Gram-negative pathogens spanning \textit{Enterobacterales} (\textit{S.\ enterica}, \textit{E.\ coli}, \textit{K.\ pneumoniae}), \textit{Moraxellales} (\textit{A.\ baumannii}), and \textit{Pseudomonadales} (\textit{P.\ aeruginosa}), resistance phenotypes arise from four distinct genetic architectures that behave very differently under cross-species transfer:

\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Acquired Mobile Resistance Genes (Plasmid / Accessory Resistome):} Enzymatic inactivation and target-bypass genes carried on conjugative plasmids, transposons, and integrons dominate multidrug resistance across hospital outbreaks. Key examples include extended-spectrum and AmpC $\beta$-lactamases (\texttt{blaCMY-2}, \texttt{blaCTX-M}, \texttt{blaTEM}), carbapenemases (\texttt{blaKPC}, \texttt{blaNDM-1}, \texttt{blaOXA-48}, \texttt{blaOXA-23}), aminoglycoside-modifying enzymes (\texttt{aac(3)-IV}, \texttt{aph(3')-Ia}, \texttt{aadA}), phenicol exporters (\texttt{floR}, \texttt{cmlA}), tetracycline efflux pumps (\texttt{tet(A)}, \texttt{tet(B)}), and sulfonamide dihydropteroate synthases (\texttt{sul1}, \texttt{sul2}). Because plasmids transfer horizontally across genus and even order boundaries, a protein-level homology representation can recognize both known alleles and newly diverged homologs in unseen species.
    \item \textbf{Intrinsic Chromosomal Core Orthologs:} Nearly every Gram-negative species encodes constitutive or weakly expressed chromosomal $\beta$-lactamases and efflux genes present in 90\%--99\% of isolates regardless of clinical susceptibility \cite{jacoby2009ampc}. Canonical examples include chromosomal \texttt{blaEC} in \textit{E.\ coli} (present in 95.5\% of isolates, sharing 94\%--96\% \texttt{ESM-2} cosine similarity with plasmid-borne \texttt{blaCMY-2}), \texttt{blaSHV}/\texttt{blaOKP}/\texttt{blaLEN} and \texttt{oqxAB} in \textit{K.\ pneumoniae}, \texttt{blaADC} and \texttt{blaOXA-51}-like loci in \textit{A.\ baumannii}, and \texttt{blaPDC} and \texttt{blaOXA-50}-like loci in \textit{P.\ aeruginosa}. Unless hyper-expressed via upstream promoter mutations or insertion sequences (such as \texttt{ISAba1}), these intrinsic core genes remain phenotypically silent---yet they severely confound naive protein-similarity transfer across species.
    \item \textbf{Chromosomal Target-Site Point Mutations (\gls{QRDR}):} High-level fluoroquinolone resistance (e.g., ciprofloxacin and nalidixic acid) frequently arises not from acquired genes, but from single-amino-acid substitutions within the Quinolone Resistance-Determining Region (\gls{QRDR}) of DNA gyrase subunit A (\textit{gyrA}, canonical positions S83 and D87) and topoisomerase IV subunit A (\textit{parC}, positions S80 and E84) \cite{hooper2015mechanisms}. Because a single amino-acid change alters $<0.2\%$ of an 875-residue protein sequence, whole-protein mean embeddings alone cannot resolve single-residue \gls{QRDR} substitutions, motivating explicit modular sequence-motif extraction.
    \item \textbf{Outer-Membrane Permeability Barriers (\textit{Porins}) and Regulatory Efflux (\textit{non-CDS}):} Loss-of-function truncation or deletion of general outer-membrane diffusion channels---such as \texttt{OmpF}/\texttt{OmpK35} and \texttt{OmpC}/\texttt{OmpK36} in \textit{Enterobacterales}, or \texttt{OprD} in \textit{P.\ aeruginosa}---restricts intracellular entry of $\beta$-lactams and carbapenems \cite{pages2008porins}. In \textit{P.\ aeruginosa}, complex regulatory derepression of chromosomal \texttt{AmpC} and tripartite efflux pumps (\texttt{MexAB-OprM}, \texttt{MexXY}) further creates resistance phenotypes driven by non-coding promoter or regulator variants beyond acquired protein presence \cite{lister2009paeruginosa}.
\end{enumerate}

Understanding this four-part biological taxonomy explains both why \texttt{UniMIC-ESM2} requires source-free core--accessory decoupling (\texttt{SelfCoreDecouple}) plus modular \gls{QRDR}/\textit{Porin} features, and why \textit{P.\ aeruginosa} naturally exhibits a lower coding-sequence (\gls{CDS}) predictability ceiling than \textit{A.\ baumannii} \gls{CRAB}.

\section{Evolution of Genomic Antimicrobial Susceptibility Prediction}
\label{sec:ch2_ast_review}

Computational approaches to predicting phenotypic \gls{AST} from \gls{WGS} data have progressed through four major generations, summarized comparatively in Table~\ref{tab:lit_comparison}.

\begin{table}[H]
\centering
\caption{Comparative synthesis of genomic \gls{AST} prediction paradigms against \texttt{UniMIC-ESM2}.}
\label{tab:lit_comparison}
\footnotesize
\resizebox{\textwidth}{!}{%
\begin{tabular}{p{2.7cm}p{2.6cm}p{2.4cm}p{2.4cm}p{2.6cm}p{2.4cm}}
\toprule
\textbf{Paradigm / Representative Work} & \textbf{Input Representation} & \textbf{Prediction Target} & \textbf{Unseen Gene Transfer} & \textbf{Uncertainty / Shift Control} & \textbf{Key Limitation} \\
\midrule
Rule Catalogs (ResFinder 4.0 \cite{bortolaia2020resfinder}, CARD \cite{alcock2023card}) & Curated allele-to-drug lookup tables & Binary S/R rules & Fails on novel families & None & Manual curation lag; ignores MIC ladder \\
\addlinespace
$k$-mer / Tree Ensembles (Nguyen et al.\ \cite{nguyen2019using}, Drouin et al.\ \cite{drouin2019interpretable}) & DNA $k$-mers or gene presence + XGBoost/RF & Point MIC or binary S/R & 0/5 unseen families (\texttt{LOFO}) & Point prediction only & Lineage confounding; VME explosion if unweighted \\
\addlinespace
Pan-Genome / Core-SNP ML (Moradigaravand et al.\ \cite{moradigaravand2018prediction}, Hicks et al.\ \cite{hicks2019evaluation}) & Accessory gene matrix + population structure & Binary S/R & Limited to seen clusters & Calibration rarely under shift & Sensitive to cohort shift and rare classes \\
\addlinespace
LLM + Quantum Oversampling (\gls{SARPLLM}, You et al.\ 2025 \cite{you2025sarpllm}) & $\chi^2$+CMIM selected genes + QSMOTEN + Qwen2/LoRA & Binary S/R (5 drugs, 1 serovar) & Not evaluated & None & Heavy GPU; global selection leakage risk; no MIC \\
\addlinespace
\textbf{\texttt{UniMIC-ESM2} (This Thesis)} & \textbf{Frozen \texttt{ESM-2 150M} HomGraph + \texttt{SelfCoreDecouple} + \texttt{QRDR/Porin}} & \textbf{Censored MIC distribution + 90\% Conformal set + Safe Upper Bound} & \textbf{4/5 unseen families; 0.920 cross-order AUROC} & \textbf{\texttt{SelfTau} + \texttt{w\_prog\_ess} (90.5\% 4-continent cov)} & \textbf{Non-CDS promoter/efflux ceiling (transparently bounded)} \\
\bottomrule
\end{tabular}}
\end{table}

\subsection{Rule-Based Catalogs and Database Curation}
Tools such as \texttt{AMRFinderPlus} \cite{feldgarden2021amrfinderplus}, \texttt{ResFinder 4.0} \cite{bortolaia2020resfinder}, and \texttt{CARD} \cite{alcock2023card} achieve high specificity for well-characterized determinants by matching assembled open reading frames (\gls{ORF}s) against curated databases. However, rule-based systems suffer from two structural limitations: they produce brittle binary calls that discard quantitative \gls{MIC} shifts (e.g., stepwise \gls{MIC} elevation from additive mechanisms), and they require continuous expert curation whenever novel allele families emerge. Importantly, in \texttt{UniMIC-ESM2}, we distinguish strictly between \textit{automated ORF/RefSeq protein sequence extraction} (which merely identifies which protein sequences exist in a genome) and \textit{manual gene-to-drug mapping catalogs} (which encode human-curated rules mapping specific gene families to specific drugs). Our framework eliminates 100\% of manual gene-to-drug mapping tables while retaining standard automated RefSeq/\gls{NDARO} protein annotation.

\subsection{Machine Learning on $k$-mers and Accessory Genomes}
Large-scale supervised \gls{MIC} modeling was pioneered by Nguyen et al.\ \cite{nguyen2019using}, who trained XGBoost models on 10-mer DNA counts from 5,278 nontyphoidal \textit{Salmonella} genomes to predict broth-dilution \gls{MIC}s within $\pm 1$ two-fold dilution. Subsequent studies by Moradigaravand et al.\ \cite{moradigaravand2018prediction}, Drouin et al.\ \cite{drouin2019interpretable}, and Hicks et al.\ \cite{hicks2019evaluation} demonstrated that accessory gene presence captures dominant resistance signals but also revealed critical vulnerabilities:
\begin{itemize}[leftmargin=20pt]
    \item Treating censored endpoints ($\leq 0.25$ or $> 32$ mg/L) as exact numeric regression targets introduces systematic bias that worsens whenever two hospitals use commercial \gls{AST} cards with different dilution ranges.
    \item Standard multi-threshold binary ensembles (\gls{GBDT}, Random Forest, \gls{MLP}) face an acute calibration--safety dilemma: applying \texttt{class\_weight="balanced"} severely distorts predicted probabilities (degrading censored log-likelihood by $>1.5$ nats), whereas removing class weighting (\texttt{class\_weight=None}) improves likelihood at the cost of catastrophic \gls{VME} explosion (41.7\%--49.4\% missed resistant isolates on imbalanced cohorts).
    \item Discrete gene or $k$-mer features assign zero similarity to diverged homologs from held-out resistance families, yielding 0/5 unseen-family transfer in \texttt{LOFO} evaluations.
\end{itemize}

\subsection{Language-Model Approaches and the You et al.\ (2025) Benchmark}
In 2025, You et al.\ \cite{you2025sarpllm} published \gls{SARPLLM} in \textit{Engineering}, converting tabular gene presence indicators from 1,167 \textit{Salmonella} Typhimurium genomes into natural-language prompts for a LoRA-adapted Qwen2 model, preceded by $\chi^2$+CMIM feature filtering and quantum-inspired synthetic minority oversampling (QSMOTEN). While innovative as a proof of concept for prompt-based tabular classification, natural-language LLMs do not natively encode evolutionary protein structure, cannot handle censored ordinal likelihoods without bespoke statistical heads, require heavy GPU fine-tuning, and were not audited under serovar-disjoint, species-disjoint, continent-disjoint, or temporal splits.

\section{Protein Language Models and Evolutionary Representations}
\label{sec:ch2_plm}

Protein Language Models (\gls{PLM}s) trained via masked language modeling on tens of millions of evolutionary sequences (UniRef50) learn latent representations that capture secondary structure, active-site geometry, and biochemical function without explicit structural supervision. In particular, the \texttt{ESM-2} family developed by Lin et al.\ \cite{lin2023esm2} ranges from 8M parameters (6 layers, $d=320$) through 35M (12 layers, $d=480$) to 150M parameters (30 layers, $d=640$, model \texttt{facebook/esm2\_t30\_150M\_UR50D}) and employs Rotary Position Embeddings (RoPE), enabling arbitrary protein sequence lengths without truncation.

A well-documented geometric property of pretrained transformer embeddings is \textit{representation anisotropy}: raw embeddings cluster within a narrow cone in $\mathbb{R}^d$, inflating raw cosine similarity even between unrelated proteins. Subtracting the unsupervised training-set mean vector $\boldsymbol{\mu}_{\text{tr}}$ prior to $\ell_2$-normalization (\textit{centered cosine similarity}) restores isotropy, sharply separating true homologous resistance enzymes ($\cos \geq 0.85$) from amino-acid-shuffled null sequences (99.5th percentile $< 0.35$). Simultaneously, chemical foundation models such as \texttt{ChemBERTa-2} \cite{ahmad2022chemberta2} embed antibiotic SMILES strings into $\mathbb{R}^{384}$, supporting cross-attention analyses and future zero-shot drug extensions.

\section{Censored Ordinal Regression and Weighted Conformal Prediction}
\label{sec:ch2_stats}

\subsection{Cumulative-Logit Models for Censored Dilution Ladders}
Because \gls{MIC} values occupy a discrete ordered ladder $\mathcal{M}_d = \{0, 1, \dots, K-1\}$ (indexing $\log_2$ two-fold dilutions) and commercial \gls{AST} instruments produce exact ($=$), left-censored ($\leq$), and right-censored ($>$) readouts, the natural statistical formulation is the proportional-odds cumulative-logit model of McCullagh \cite{mccullagh1980regression}:
\begin{equation}
\label{eq:ch2_cumlogit}
\mathbb{P}(Y_i \leq k \mid \mathbf{x}_i) = \sigma(\tau_k - \eta_i), \qquad \tau_0 < \tau_1 < \dots < \tau_{K-2},
\end{equation}
where $\sigma(z) = (1 + e^{-z})^{-1}$ is the logistic sigmoid, $\eta_i = \mathbf{x}_i^\top \boldsymbol{\beta}$ is the linear risk score, and strict monotonicity of cutpoints $\boldsymbol{\tau}$ is enforced via smooth unconstrained softplus increments. Unlike naive numeric regression or binary classification, the exact censored log-likelihood incorporates all three observation types without discarding a single clinical isolate. However, when a hospital's commercial \gls{AST} panel leaves lower or upper bins completely unobserved, unregularized maximum likelihood drives the corresponding cutpoint gaps to zero or infinity---the precise failure mechanism resolved by our source-free \texttt{SelfTau} prior in Chapter~\ref{ch:method}.

\subsection{Distribution-Free Conformal Prediction Under Covariate Shift}
Conformal prediction \cite{vovk2005algorithmic, angelopoulos2023conformal} converts any point or probabilistic predictor into finite-sample prediction sets with guaranteed marginal coverage $\geq 1 - \alpha$ under exchangeability of calibration and test points, requiring zero parametric assumptions on the data distribution. Under real hospital deployment across serovars, continents, or species, exchangeability breaks due to \textit{covariate shift}: $P_{\text{test}}(X) \neq P_{\text{cal}}(X)$ while $P(Y \mid X)$ remains approximately invariant. Tibshirani et al.\ \cite{tibshirani2019conformal} established that weighting each calibration nonconformity score by the density ratio $w(x) = dP_{\text{test}}(x) / dP_{\text{cal}}(x)$ restores exact finite-sample coverage.

In high-dimensional genomics ($P \gg 100$ genes), direct density-ratio estimation collapses because a handful of calibration genomes receive nearly all probability mass, driving the Kish Effective Sample Size \cite{kish1965survey}
\begin{equation}
\label{eq:ch2_kish}
\text{ESS}(\mathbf{w}) = \frac{\left(\sum_{i=1}^{n_{\text{cal}}} w_i\right)^2}{\sum_{i=1}^{n_{\text{cal}}} w_i^2}
\end{equation}
toward 1 and inducing high-variance or degenerate infinite prediction intervals. Our \texttt{w\_prog\_ess} mechanism resolves this directly by estimating density ratios in a compact $(K+1)$-dimensional prognostic space $\boldsymbol{\phi}(x) = [\eta(x), \hat{P}(x)]$ and applying unsupervised bisection tempering $w_i^\beta$ to enforce $\text{ESS}(\mathbf{w}^\beta)/n_{\text{cal}} \geq \rho_{\min} = 0.15$.

\section{Data Leakage and Reproducibility Standards in Biomedical AI}
\label{sec:ch2_leakage}

Recent meta-analyses by Kapoor and Narayanan \cite{kapoor2023leakage}, along with community guidelines such as DOME-ML \cite{walsh2021dome}, TRIPOD+AI \cite{collins2024tripodai}, and practical anti-leakage engineering references \cite{ultralytics2024leakage}, highlight that data leakage is the single leading cause of unreproducible claims in machine-learning-based science. In bacterial genomics, leakage manifests in seven distinct forms:
\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Duplicate BioSample Leakage:} Identical bacterial isolates deposited under multiple assembly accessions appearing in both training and test splits.
    \item \textbf{Population-Structure / Clonal Leakage:} Random train/test splitting within a single serovar or hospital outbreak, allowing models to memorize clonal backgrounds rather than causal resistance determinants \cite{earle2016identifying}.
    \item \textbf{Global Preprocessing / Feature-Selection Leakage:} Running supervised feature selection (e.g., $\chi^2$, CMIM) or standardization statistics over the combined dataset before splitting.
    \item \textbf{Hyperparameter Selection on Test Sets:} Tuning regularization weights or transfer priors by inspecting held-out test metrics instead of strictly nested inner cross-validation.
    \item \textbf{Label Leakage in Domain Adaptation / Unsupervised Filtering:} Using target-domain phenotypic labels when estimating covariate-shift weights or intrinsic gene masks.
    \item \textbf{Temporal Leakage:} Training on future isolates to evaluate past outbreaks, reversing real-world epidemiological causality.
    \item \textbf{Conformal Calibration Leakage:} Computing conformal nonconformity scores in-sample on training points rather than on held-out calibration folds (\gls{OOF} conformal), causing severe under-coverage on unseen data.
\end{enumerate}

Every architectural and experimental decision in \texttt{UniMIC-ESM2} is engineered explicitly to seal all seven leakage vectors, as formally audited in Chapter~\ref{ch:theory}.

\end{document}
"""
    (CH / "2_Literature_review.tex").write_text(ch2, encoding="utf-8")

    ch3 = r"""\documentclass[../main.tex]{subfiles}
\begin{document}

\section{Overview of the Seven-Block \texttt{UniMIC-ESM2} Architecture}
\label{sec:ch3_overview}

The complete end-to-end architecture of \texttt{UniMIC-ESM2} is organized into seven modular, analytically tractable processing blocks, illustrated in Figure~\ref{fig:arch_overall}. Unlike black-box fine-tuned LLMs, every intermediate representation is an explicitly typed vector or matrix with deterministic dimensions, enabling full interpretability, sub-second CPU inference ($0.004$ seconds per antibiotic), and automated finite-difference gradient verification.

\begin{figure}[H]
    \centering
    \includegraphics[width=\textwidth]{arch_overall.png}
    \caption{End-to-end seven-block architecture of \texttt{UniMIC-ESM2}, annotating every intermediate vector/matrix dimension from raw \gls{BVBRC} whole-genome and broth-dilution \gls{MIC} tables to calibrated 90\% conformal prediction sets and blind anti-leakage evaluation.}
    \label{fig:arch_overall}
\end{figure}

Table~\ref{tab:io_contracts} summarizes the exact input--output tensor contract of all seven blocks so that the mathematical specification in this chapter maps one-to-one onto the Python implementation analyzed in Chapter~\ref{ch:results} and the accompanying 85+ slide Vietnamese code walkthrough.

\begin{table}[H]
\centering
\caption{Exact input--output tensor/matrix contracts across all seven blocks of \texttt{UniMIC-ESM2}.}
\label{tab:io_contracts}
\footnotesize
\resizebox{\textwidth}{!}{%
\begin{tabular}{p{1.2cm}p{2.9cm}p{3.6cm}p{3.6cm}p{3.2cm}}
\toprule
\textbf{Block} & \textbf{Module Name} & \textbf{Input Tensor / Format} & \textbf{Output Tensor / Format} & \textbf{Primary Code File} \\
\midrule
B1 & WGS/MIC Ingestion \& Hygiene & Raw BV-BRC JSON/CSV + RefSeq FASTA & $\mathbf{X}_{\text{raw}} \in \{0,1\}^{N \times 669}$, $\mathbf{j} \in \mathbb{Z}^N$, $\mathbf{k} \in \{0,1,2\}^N$ & \texttt{hax\_lay\_du\_lieu.py}, \texttt{hbe\_lay\_du\_lieu.py} \\
\addlinespace
B2 & \texttt{ESM-2 150M} HomGraph & FASTA sequences ($P=669$), train indices $\mathcal{I}_{\text{tr}}$ & $\mathbf{E} \in \mathbb{R}^{669 \times 640}$, $\mathbf{A}_{\text{hom}} \in \mathbb{R}^{669 \times P_{\text{tr}}}$, $\mathbf{d}^{-1/2} \in \mathbb{R}^{P_{\text{tr}}}$ & \texttt{haw\_trich\_scale.py}, \texttt{hav\_models.py} \\
\addlinespace
B3 & \texttt{SelfCoreDecouple} & $\mathbf{E} \in \mathbb{R}^{P \times 640}$, unlabeled $\mathbf{X}_{\text{unlab}} \in \{0,1\}^{N_{\text{u}} \times P}$ & $\mathbf{m}_{\text{core}} \in \{0,1\}^P$, $\mathbf{A}_{\text{dec}} \in \mathbb{R}^{P \times P_{\text{tr}}}$, $\tilde{\mathbf{X}} \in \mathbb{R}^{N \times P_{\text{ft}}}$ & \texttt{haz\_chay.py} \\
\addlinespace
B4 & Modular \texttt{QRDR/Porin} & 4 PGFam protein sequences (\textit{gyrA}, \textit{parC}, \textit{ompF}, \textit{ompC}) & $\mathbf{X}_{\text{qp}} \in \{0,1\}^{N \times 8}$ concatenated to $\mathbf{X}_{\text{ft}} \in \mathbb{R}^{N \times (P_{\text{ft}}+8)}$ & \texttt{hbe\_lay\_du\_lieu.py}, \texttt{hbe\_chay.py} \\
\addlinespace
B5 & Censored Ordinal + \texttt{AdaptiveTransfer} + \texttt{SelfTau} & $\mathbf{X}_{\text{tr}} \in \mathbb{R}^{N_{\text{tr}} \times P_{\text{ft}}}$, $(\mathbf{j},\mathbf{k},\mathbf{w})$, prior $\boldsymbol{\beta}_{\text{sal}}$ & $\hat{\boldsymbol{\beta}} \in \mathbb{R}^{P_{\text{ft}}}$, $\hat{\boldsymbol{\tau}} \in \mathbb{R}^{K-1}$, $\boldsymbol{\eta} \in \mathbb{R}^N$, $\hat{\mathbf{P}} \in [0,1]^{N \times K}$ & \texttt{hau\_cross\_attn.py}, \texttt{hba\_chay.py} \\
\addlinespace
B6 & Weighted Conformal (\texttt{w\_prog\_ess}) & Calibration scores $(s^{(1)}, s^{(2)})$, $\boldsymbol{\phi}_{\text{cal}}, \boldsymbol{\phi}_{\text{te}} \in \mathbb{R}^{N \times (K+1)}$ & Weights $\mathbf{w}^\beta$, upper bound $\mathbf{U} \in \mathbb{R}^N$, sets $\mathcal{C}_{0.90}$, confident S flag & \texttt{conformal\_trong\_so.py}, \texttt{haw\_conformal.py} \\
\addlinespace
B7 & Blind Evaluation \& Audit & Held-out ground truth $(\mathbf{j}_{\text{te}}, \mathbf{k}_{\text{te}}, y_{\text{R}})$ & VME, ME, EA, LL, AUROC, F1, Coverage, Width, Bootstrap/Wilcoxon & \texttt{hbd\_chay.py}, \texttt{hbe\_chay.py}, \texttt{soat\_ban\_thao\_3.py} \\
\bottomrule
\end{tabular}}
\end{table}

\section{Block 1: Multi-Order Dataset Curation and Strict Data Hygiene}
\label{sec:ch3_data}

All experimental cohorts were extracted from \gls{BVBRC} \cite{olson2023bvbrc} under strict automated laboratory-method filtering rules designed to eliminate computational pseudo-labels and heterogeneous assay artifacts:
\begin{itemize}[leftmargin=20pt]
    \item \textbf{Assay Purity:} Strictly \texttt{evidence == "Laboratory Method"} (100.0\%), \texttt{measurement\_unit == "mg/L"} (100.0\%), and \textbf{0\% disk-diffusion} records.
    \item \textbf{Deduplication:} Exactly one genome per unique NCBI \texttt{BioSample} accession across the entire 5-genus universe (\textbf{0 duplicate BioSamples}).
    \item \textbf{Censoring Encoding:} Every measurement sign is parsed into a three-class indicator $k_i \in \{0, 1, 2\}$ where $k_i = 0$ denotes an exact dilution ($=$), $k_i = 1$ denotes left-censoring ($\leq$ or $<$), and $k_i = 2$ denotes right-censoring ($>$ or $\geq$), mapped to integer ladder index $j_i \in \{0, \dots, K_d - 1\}$ on the drug-specific $\log_2$ two-fold dilution grid $\mathcal{M}_d$. Right-censored endpoints at the upper boundary are clamped to $j_i \leq K_d - 2$ so that $P(Y_i > j_i) = 1 - \sigma(\tau_{j_i} - \eta_i)$ remains strictly well-defined.
    \item \textbf{Protein Universe:} Standard automated \gls{NDARO} specialty-gene annotations link each genome to NCBI RefSeq protein accessions (\texttt{WP\_*}) without any manual gene-to-drug mapping table. Across all five genera and three bacterial orders, the deduplicated RefSeq protein universe comprises \textbf{669 unique proteins} (179 in \textit{Salmonella}, expanding to 362 with \textit{E.\ coli} and \textit{K.\ pneumoniae}, 492 with initial \textit{A.\ baumannii}, and 669 after adding 6-drug \gls{CRAB} \textit{A.\ baumannii} and \textit{P.\ aeruginosa}).
\end{itemize}

Table~\ref{tab:dataset_summary} provides the complete census of the training cohort and all blind external validation cohorts.

\begin{table}[H]
\centering
\caption{Complete deduplicated multi-order dataset census (100\% Laboratory Method, 100\% mg/L, 0\% Disk Diffusion, 0 BioSample duplicates).}
\label{tab:dataset_summary}
\footnotesize
\resizebox{\textwidth}{!}{%
\begin{tabular}{llrrrrl}
\toprule
\textbf{Cohort / Role} & \textbf{Bacterial Order} & \textbf{Genomes} & \textbf{Total MICs} & \textbf{Exact (`=')} & \textbf{Resistant (R)} & \textbf{Antibiotics \& Split Design} \\
\midrule
\textit{S.\ enterica} Source Train & \textit{Enterobacterales} & 1,677 & 16,650 & --- & --- & 10 drugs, source serovars (train + OOF cal) \\
\midrule
\textit{S.\ enterica} Blind External & \textit{Enterobacterales} & 1,663 & 14,683 & 9,854 & 2,172 & 10 unseen serovars $\times$ 10 drugs (0 serovar overlap) \\
\textit{E.\ coli} Cross-Genus & \textit{Enterobacterales} & 600 & 3,522 & 1,394 & 965 & 6 drugs (AMP, AUG, AXO, CIP, FOX, GEN, NAL); NA$\leftrightarrow$EU \\
\textit{K.\ pneumoniae} Cross-Genus & \textit{Enterobacterales} & 600 & 2,405 & 375 & 1,422 & 4 drugs (AXO, CIP, FOX, GEN); 97.3\% non-US (EU/Am$\leftrightarrow$SEA) \\
\textit{A.\ baumannii} CRAB (HBE) & \textit{Moraxellales} & 600 & 3,170 & 828 & 2,216 & 6 CRAB drugs (IMP, MEM, CAZ, TOB, AMK, GEN) \\
\textit{P.\ aeruginosa} Order 3 (HBE) & \textit{Pseudomonadales} & 500 & 3,000 & 1,490 & 1,660 & 6 anti-pseudomonal drugs (MEM, IMP, CAZ, FEP, AMK, CIP; 78.8\% non-US) \\
\midrule
\textbf{Total Blind External} & \textbf{3 Orders (5 Genera)} & \textbf{4,503*} & \textbf{26,780} & \textbf{13,941} & \textbf{8,435} & \textbf{669 unique RefSeq proteins embedded in \texttt{ESM-2 150M}} \\
\bottomrule
\multicolumn{7}{l}{\scriptsize *Includes additional deduplicated \textit{A.\ baumannii} gentamicin/ciprofloxacin genomes from Round \texttt{HBC} across the unified 4,503-BioSample external archive.}
\end{tabular}}
\end{table}

\section{Block 2: Frozen \texttt{ESM-2 150M} Protein Homology Graph}
\label{sec:ch3_esm2}

Each RefSeq protein sequence $s_u$ ($u \in \{1, \dots, P\}$, $P=669$) of amino-acid length $L_u$ is passed once through the frozen pretrained transformer \texttt{facebook/esm2\_t30\_150M\_UR50D} (30 layers, $d = 640$) under \texttt{torch.no\_grad()}. Excluding the special \texttt{<cls>} and \texttt{<eos>} tokens, residue representations $\mathbf{H}_u \in \mathbb{R}^{L_u \times 640}$ are mean-pooled to obtain the protein embedding $\mathbf{e}_u = \frac{1}{L_u} \sum_{\ell=1}^{L_u} \mathbf{H}_u[\ell, :] \in \mathbb{R}^{640}$, stacked into $\mathbf{E} \in \mathbb{R}^{P \times 640}$.

To eliminate transformer embedding anisotropy strictly without test leakage, centering is computed \textit{exclusively} over the training-protein index set $\mathcal{I}_{\text{tr}}$ ($|\mathcal{I}_{\text{tr}}| = P_{\text{tr}}$):
\begin{equation}
\label{eq:ch3_centered_cos}
\boldsymbol{\mu}_{\text{tr}} = \frac{1}{P_{\text{tr}}} \sum_{v \in \mathcal{I}_{\text{tr}}} \mathbf{e}_v, \qquad
\hat{\mathbf{e}}_u = \frac{\mathbf{e}_u - \boldsymbol{\mu}_{\text{tr}}}{\max(\|\mathbf{e}_u - \boldsymbol{\mu}_{\text{tr}}\|_2, 10^{-12})}, \qquad
C_{u,v} = \hat{\mathbf{e}}_u^\top \hat{\mathbf{e}}_v.
\end{equation}
Thresholding at $\tau_{\text{hom}} = 0.85$ (justified by unsupervised train-only null calibration where 99.5\% of amino-acid-shuffled pairs fall below 0.35) defines the homology propagation operator $\mathbf{A}_{\text{hom}} \in \mathbb{R}^{P \times P_{\text{tr}}}$ with exact unit self-loops on training nodes:
\begin{equation}
\label{eq:ch3_ahom}
[\mathbf{A}_{\text{hom}}]_{u, v} =
\begin{cases}
1.0 & \text{if } u = \mathcal{I}_{\text{tr}}[v], \\
C_{u, \mathcal{I}_{\text{tr}}[v]} & \text{if } C_{u, \mathcal{I}_{\text{tr}}[v]} \geq \tau_{\text{hom}}, \\
0 & \text{otherwise.}
\end{cases}
\end{equation}
Let $d_v = \max\left(\sum_{u \in \mathcal{I}_{\text{tr}}} [\mathbf{A}_{\text{hom}}]_{u,v},\, 1\right)$ be the training-node degree. For any genome $i$ carrying protein set $\mathcal{P}_i = \{u : X_{\text{raw}}[i, u] = 1\}$, Block 2 computes the degree-normalized \textbf{max-pooled} graph feature vector $\tilde{\mathbf{x}}_i \in \mathbb{R}^{P_{\text{tr}}}$:
\begin{equation}
\label{eq:ch3_maxpool}
\tilde{x}_{i,v} = d_v^{-1/2} \max_{u \in \mathcal{P}_i} [\mathbf{A}_{\text{hom}}]_{u,v}, \qquad v = 1, \dots, P_{\text{tr}}.
\end{equation}

\begin{remark}[Why Max-Pooling Instead of Mean-Pooling?]
In an allelic cluster containing 15 homologs, a resistant isolate typically carries only \textit{one} allele. Mean-pooling divides its activation by cluster size ($\approx 1/15$), diluting the resistance signal. Max-pooling preserves the full cosine activation of the closest present homolog (e.g., an unseen \texttt{cmlA1} protein activating the trained \texttt{floR} node at $0.950 \cdot d_v^{-1/2}$), enabling zero-shot transfer across unseen resistance gene families while $d_v^{-1/2}$ prevents large allelic clusters from dominating L2 regularization.
\end{remark}

\section{Block 3: Source-Free Unsupervised \texttt{SelfCoreDecouple}}
\label{sec:ch3_selfcore}

When projecting the \textit{Salmonella} homology graph onto a new genus such as \textit{E.\ coli}, an acute biological collision occurs: \textit{E.\ coli} carries chromosomal \texttt{blaEC} in 95.5\% of isolates (typically phenotypically silent in susceptible strains), yet \texttt{blaEC} shares centered cosine similarity $0.94$--$0.96 \geq \tau_{\text{hom}}$ with plasmid-borne \texttt{blaCMY-2}. Left uncorrected, every susceptible \textit{E.\ coli} isolate activates the \texttt{blaCMY-2} resistance weight, collapsing zero-shot cefoxitin confident calls to 5.2\% and amoxicillin/clavulanate calls to 0.3\%.

\texttt{SelfCoreDecouple} resolves this collision using \textbf{zero phenotypic labels}, \textbf{zero source-species reference}, and \textbf{zero gene-name string matching}. Given an unlabeled binary protein matrix $\mathbf{X}_{\text{unlab}} \in \{0,1\}^{N_u \times P}$ from the target species, let $\mathcal{U}_{\text{pres}}$ denote all proteins observed at least once. We compute centered cosine similarities $\mathbf{C}^{\text{unlab}}$ across $\mathcal{U}_{\text{pres}}$ and form tight near-identical allelic neighborhoods $\mathcal{N}_{\text{tight}}(u) = \{w \in \mathcal{U}_{\text{pres}} : C^{\text{unlab}}_{u,w} \geq \tau_{\text{tight}}\}$ with $\tau_{\text{tight}} = 0.97$. Protein $u$ is classified as an intrinsic chromosomal core locus if the union prevalence of its tight neighborhood meets $p_{\text{core}} = 0.80$:
\begin{equation}
\label{eq:ch3_selfcore}
m_{\text{core}}(u) = \mathbb{I}\!\left[\frac{1}{N_u} \sum_{i=1}^{N_u} \mathbb{I}\!\left(\exists\, w \in \mathcal{N}_{\text{tight}}(u) : X_{\text{unlab}}[i, w] = 1\right) \geq p_{\text{core}}\right].
\end{equation}
Finally, \texttt{SelfCoreDecouple} zeros all homology edges crossing between core and accessory classes while preserving self-loops and within-class edges:
\begin{equation}
\label{eq:ch3_decouple}
[\mathbf{A}_{\text{dec}}]_{u, v} = [\mathbf{A}_{\text{hom}}]_{u, v} \cdot \mathbb{I}\!\left[m_{\text{core}}(u) = m_{\text{core}}(\mathcal{I}_{\text{tr}}[v])\right].
\end{equation}
Crucially, core proteins are \textit{never deleted} from the model: during target-species adaptation, they retain their own decoupled feature columns so that genuinely active chromosomal variants can still acquire non-zero weights if supported by target \gls{MIC} labels.

\begin{algorithm}[H]
\caption{Source-Free Unsupervised \texttt{SelfCoreDecouple}}
\label{alg:selfcore}
\KwIn{Protein embeddings $\mathbf{E} \in \mathbb{R}^{P \times 640}$, unlabeled target genome matrix $\mathbf{X}_{\text{unlab}} \in \{0,1\}^{N_u \times P}$, operator $\mathbf{A}_{\text{hom}} \in \mathbb{R}^{P \times P_{\text{tr}}}$, train indices $\mathcal{I}_{\text{tr}}$, fixed defaults $\tau_{\text{tight}} = 0.97$, $p_{\text{core}} = 0.80$.}
\KwOut{Core mask $\mathbf{m}_{\text{core}} \in \{0,1\}^P$, decoupled operator $\mathbf{A}_{\text{dec}}$, degree scaling $\mathbf{d}_{\text{dec}}^{-1/2}$.}
$\mathcal{U}_{\text{pres}} \leftarrow \{u \in \{1,\dots,P\} : \sum_{i=1}^{N_u} X_{\text{unlab}}[i,u] > 0\}$\;
$\boldsymbol{\mu}_u \leftarrow \frac{1}{|\mathcal{U}_{\text{pres}}|} \sum_{u \in \mathcal{U}_{\text{pres}}} \mathbf{E}[u, :]$; \quad $\hat{\mathbf{E}} \leftarrow \text{row\_normalize}(\mathbf{E} - \boldsymbol{\mu}_u)$\;
$\mathbf{C} \leftarrow \hat{\mathbf{E}}\hat{\mathbf{E}}^\top$\;
Initialize $\mathbf{m}_{\text{core}} \leftarrow \mathbf{0}_P$\;
\ForEach{$u \in \mathcal{U}_{\text{pres}}$}{
    $\mathcal{N}_{\text{tight}}(u) \leftarrow \{w \in \mathcal{U}_{\text{pres}} : C_{u,w} \geq \tau_{\text{tight}}\}$\;
    $\text{prev}(u) \leftarrow \frac{1}{N_u} \sum_{i=1}^{N_u} \max_{w \in \mathcal{N}_{\text{tight}}(u)} X_{\text{unlab}}[i, w]$\;
    \If{$\text{prev}(u) \geq p_{\text{core}}$}{
        $m_{\text{core}}[u] \leftarrow 1$\;
    }
}
$\mathbf{M}_{\text{mismatch}}[u, v] \leftarrow \mathbb{I}(m_{\text{core}}[u] \neq m_{\text{core}}[\mathcal{I}_{\text{tr}}[v]])$\;
$\mathbf{A}_{\text{dec}} \leftarrow \mathbf{A}_{\text{hom}} \odot (1 - \mathbf{M}_{\text{mismatch}})$\;
Recompute $d_v \leftarrow \max(\sum_{u \in \mathcal{I}_{\text{tr}}} [\mathbf{A}_{\text{dec}}]_{u,v}, 1)$ if refitting; return $(\mathbf{m}_{\text{core}}, \mathbf{A}_{\text{dec}}, \mathbf{d}_{\text{dec}}^{-1/2})$\;
\end{algorithm}

\section{Block 4: Modular Unsupervised Chromosomal \texttt{QRDR/Porin} Extension}
\label{sec:ch3_qrdr}

Because single-residue substitutions in chromosomal housekeeping proteins (\textit{gyrA}, \textit{parC}) and outer-membrane channel truncations (\textit{ompF}/\textit{ompK35}, \textit{ompC}/\textit{ompK36}) operate outside acquired \gls{NDARO} protein presence, Round \texttt{HBE} introduces an orthogonal, 100\% label-blind 8-feature block $\mathbf{X}_{\text{qp}} \in \{0,1\}^{N \times 8}$ extracted directly from four universal \gls{BVBRC} global protein families (PGFams): \texttt{PGF\_03272313} (\textit{gyrA}), \texttt{PGF\_00057270} (\textit{parC}), \texttt{PGF\_00027887} (\textit{ompF}/\textit{ompK35}), and \texttt{PGF\_05544637} (\textit{ompC}/\textit{ompK36}).

\begin{itemize}[leftmargin=20pt]
    \item \textbf{Canonical \gls{QRDR} Motif Parsing (5 features):} Using the strictly conserved catalytic anchor motif \texttt{HPHGD[X1][A/V][V/I/C/S][Y/F][X2]}, residues at offset $+5$ and $+9$ yield binary mutation indicators for \texttt{gyrA\_S83} ($X_1 \neq \text{S}$), \texttt{gyrA\_D87} ($X_2 \neq \text{D}$), double mutation \texttt{gyrA\_dbl}, \texttt{parC\_S80} ($X_1 \neq \text{S}$), and \texttt{parC\_E84} ($X_2 \neq \text{E}$).
    \item \textbf{Unsupervised Porin Truncation / Loss (3 features):} For each species $s$ and porin locus $\ell \in \{\text{ompF}, \text{ompC}\}$, the unlabeled species median intact length $L^{\text{med}}_{s,\ell}$ is computed over full copies ($>100$ aa). An isolate is flagged as truncated/lost if its longest copy satisfies $L_{i,\ell} < 0.85 \cdot L^{\text{med}}_{s,\ell}$, producing \texttt{ompF\_loss}, \texttt{ompC\_loss}, and \texttt{porin\_dual\_loss}.
\end{itemize}
These 8 columns are concatenated directly onto the decoupled homology representation, $\mathbf{X}_{\text{ft}} = [\tilde{\mathbf{X}}_{\text{sal}}, \tilde{\mathbf{X}}_{\text{new}}, \mathbf{X}_{\text{qp}}]$, without modifying any core module.

\section{Block 5: Censored Cumulative-Logit Regression, \texttt{AdaptiveTransfer}, and \texttt{SelfTau}}
\label{sec:ch3_ordinal}

\subsection{Smooth Cutpoint Parameterization and Censored Likelihood}
For an antibiotic with $K$ ordered $\log_2$ \gls{MIC} levels, we parameterize the $K-1$ strictly increasing cutpoints $\boldsymbol{\tau} = (\tau_0, \dots, \tau_{K-2})$ via an unconstrained vector $\boldsymbol{\theta}_\tau = (\tau_0, r_1, \dots, r_{K-2}) \in \mathbb{R}^{K-1}$:
\begin{equation}
\label{eq:ch3_softplus}
\tau_k = \tau_0 + \sum_{m=1}^{k} \operatorname{softplus}(r_m), \qquad \operatorname{softplus}(r) = \ln(1 + e^r) > 0.
\end{equation}
Given linear predictor $\eta_i = \mathbf{x}_i^\top \boldsymbol{\beta}$ and cumulative probabilities $S_{i,k} = \sigma(\tau_k - \eta_i)$ (with boundary conventions $S_{i,-1} = 0$, $S_{i,K-1} = 1$), the exact observation probability $p_i$ for all three laboratory censoring modes is:
\begin{equation}
\label{eq:ch3_censor_prob}
p_i =
\begin{cases}
S_{i, j_i} - S_{i, j_i - 1} & \text{if } k_i = 0 \quad (\text{exact: } Y_i = j_i), \\
S_{i, j_i} & \text{if } k_i = 1 \quad (\text{left-censored: } Y_i \leq j_i), \\
1 - S_{i, j_i} & \text{if } k_i = 2 \quad (\text{right-censored: } Y_i > j_i).
\end{cases}
\end{equation}
To prevent resistant minority classes from being overwhelmed by susceptible majorities (which causes \gls{VME} explosion in unweighted trees), each sample receives inverse-prevalence class-balanced weight $w_i = \frac{N}{2 N_{y_i}}$ based on its clinical S/R class $y_i \in \{0,1\}$, defining the weighted censored negative log-likelihood:
\begin{equation}
\label{eq:ch3_nll}
\mathcal{L}_{\text{NLL}}(\boldsymbol{\beta}, \boldsymbol{\theta}_\tau) = -\sum_{i=1}^{N} w_i \ln \max(p_i, 10^{-15}).
\end{equation}

\subsection{Empirical-Bayes \texttt{AdaptiveTransfer} via Nested 3-Fold CV}
When adapting from \textit{Salmonella} source weights $\hat{\boldsymbol{\beta}}_{\text{sal}} \in \mathbb{R}^{P_{\text{sal}}}$ to a target cohort with $N_{\text{ad}}$ labeled isolates and newly encountered proteins $\tilde{\mathbf{X}}_{\text{new}} \in \mathbb{R}^{N_{\text{ad}} \times P_{\text{new}}}$, we form the joint design matrix $\mathbf{X}_{\text{ft}} = [\tilde{\mathbf{X}}_{\text{sal}}, \tilde{\mathbf{X}}_{\text{new}}]$ and impose an anisotropic empirical-Bayes Gaussian prior on $\boldsymbol{\beta} = [\boldsymbol{\beta}_{\text{sal}}; \boldsymbol{\beta}_{\text{new}}]$:
\begin{equation}
\label{eq:ch3_adapt}
\mathcal{R}_{\text{transfer}}(\boldsymbol{\beta}; \alpha_0, \lambda_0) = \frac{\lambda_0}{2} \|\boldsymbol{\beta}_{\text{sal}} - \alpha_0 \hat{\boldsymbol{\beta}}_{\text{sal}}\|_2^2 + \frac{1}{2} \|\boldsymbol{\beta}_{\text{new}}\|_2^2.
\end{equation}
The transfer pair $(\alpha_0, \lambda_0)$ is selected strictly inside $\mathbf{X}_{\text{ad}}$ via \textbf{nested 3-fold cross-validation} over the four-candidate grid $\mathcal{G} = \{(0.0, 1.0), (1.0, 0.5), (1.0, 2.0), (1.0, 8.0)\}$, maximizing inner-fold censored held-out log-likelihood. Selecting $(0.0, 1.0)$ automatically shuts off the \textit{Salmonella} prior whenever resistance mechanisms diverge (preventing negative transfer), whereas $(1.0, 8.0)$ strongly anchors shared mechanisms.

\subsection{Source-Free Threshold-Geometry Regularization (\texttt{SelfTau})}
To prevent unobserved panel bins from collapsing cutpoint spacings $\Delta_m = \operatorname{softplus}(r_m) \to 0$, \texttt{SelfTau} anchors every spacing parameter $r_m$ ($m \geq 1$) toward the universal unit two-fold dilution constant $\bar{r}_1 = \ln(e^1 - 1) \approx 0.54132$ (which satisfies $\operatorname{softplus}(\bar{r}_1) = 1.0$ logit per two-fold dilution), while leaving the baseline intercept $\tau_0$ almost completely free ($\lambda_{\tau_0} = 0.05$) so each species can shift its intrinsic baseline susceptibility freely:
\begin{equation}
\label{eq:ch3_selftau}
\mathcal{R}_{\text{SelfTau}}(\boldsymbol{\theta}_\tau) = \frac{0.05}{2} \tau_0^2 + \frac{\lambda_\delta}{2} \sum_{m=1}^{K-2} (r_m - \bar{r}_1)^2, \qquad \lambda_\delta = 2.0.
\end{equation}
The complete convex-like smooth objective $\mathcal{J}(\boldsymbol{\beta}, \boldsymbol{\theta}_\tau) = \mathcal{L}_{\text{NLL}} + \mathcal{R}_{\text{transfer}} + \mathcal{R}_{\text{SelfTau}}$ is minimized using L-BFGS-B \cite{byrd1995lbfgsb} with exact analytical gradients verified to relative error $<10^{-6}$ (Chapter~\ref{ch:theory}).

\section{Block 6: Prognostic-Score Weighted Conformal Calibration (\texttt{w\_prog\_ess})}
\label{sec:ch3_conformal}

Using strictly held-out calibration records (or 5-fold out-of-fold [\gls{OOF}] predictions inside $\mathbf{X}_{\text{ad}}$ during target adaptation), we compute two nonconformity scores on every exact calibration observation $(i, j_i)$:
\begin{align}
\label{eq:ch3_scores}
s^{(1)}_i &= \sum_{k > j_i} \hat{P}_{i,k} \quad \text{(one-sided upper-tail mass, bounding VME)}, \\
s^{(2)}_i &= 1 - \hat{P}_{i, j_i} \quad \text{(two-sided density nonconformity, yielding } \mathcal{C}_{1-\alpha}\text{)}.
\end{align}
To correct covariate shift without high-dimensional weight collapse and using \textbf{zero target labels}, Block 6 maps calibration and test samples into the compact $(K+1)$-dimensional \textit{prognostic feature space}:
\begin{equation}
\label{eq:ch3_prog}
\boldsymbol{\phi}_i = \left[\eta_i,\; \hat{P}_{i,0},\; \hat{P}_{i,1},\; \dots,\; \hat{P}_{i,K-1}\right] \in \mathbb{R}^{K+1}.
\end{equation}
After symmetric Z-score standardization over the pooled unlabeled matrix $[\boldsymbol{\Phi}_{\text{cal}}; \boldsymbol{\Phi}_{\text{te}}]$, a 5-fold stratified logistic domain classifier estimates out-of-fold membership probability $\hat{d}(\boldsymbol{\phi}) = \hat{\mathbb{P}}(\text{test} \mid \boldsymbol{\phi})$, giving raw density-ratio weights $w_i = \frac{\hat{d}(\boldsymbol{\phi}_i)}{1 - \hat{d}(\boldsymbol{\phi}_i)} \cdot \frac{n_{\text{cal}}}{n_{\text{te}}}$.

Next, Algorithm~\ref{alg:wprogess} applies \textbf{60-step bisection} to find the unique largest tempering exponent $\beta \in (0, 1]$ such that the Kish effective sample size ratio satisfies $\text{ESS}(\mathbf{w}_{\text{cal}}^\beta) / n_{\text{cal}} \geq \rho_{\min} = 0.15$. For each test isolate $t$, the weighted conformal quantile $q_{1-\alpha}(t)$ is the $(1-\alpha)$-quantile of the empirical distribution putting mass $\tilde{w}_i = w_i^\beta / (\sum_c w_c^\beta + w_t^\beta)$ on $s_i$ and mass $\tilde{w}_t = w_t^\beta / (\sum_c w_c^\beta + w_t^\beta)$ at $+\infty$.

\begin{algorithm}[H]
\caption{Unsupervised Kish \gls{ESS}-Floored Weighted Conformal Calibration (\texttt{w\_prog\_ess})}
\label{alg:wprogess}
\KwIn{Calibration scores $\{s^{(1)}_c, s^{(2)}_c\}_{c=1}^{n_{\text{cal}}}$, prognostic matrices $\boldsymbol{\Phi}_{\text{cal}}, \boldsymbol{\Phi}_{\text{te}}$, floor $\rho_{\min} = 0.15$, miscoverage $\alpha = 0.10$.}
\KwOut{One-sided safe upper bounds $\{U_t\}$, two-sided 90\% prediction sets $\{\mathcal{C}_{0.90}(t)\}$, confident S calls.}
Standardize $\mathbf{Z} = [\boldsymbol{\Phi}_{\text{cal}}; \boldsymbol{\Phi}_{\text{te}}]$ symmetrically; fit 5-fold OOF Logistic domain classifier $\hat{d}$\;
Compute raw density ratios $w_c, w_t \leftarrow \frac{\hat{d}}{1-\hat{d}} \cdot \frac{n_{\text{cal}}}{n_{\text{te}}}$\;
\eIf{$\text{ESS}(\mathbf{w}_{\text{cal}}) / n_{\text{cal}} \geq \rho_{\min}$}{
    $\beta \leftarrow 1.0$\;
}{
    Bisect $\beta \in [0, 1]$ for 60 steps until $\text{ESS}(\mathbf{w}_{\text{cal}}^\beta)/n_{\text{cal}} = \rho_{\min}$ (tolerance $< 10^{-6}$)\;
}
Shift log-weights by $c_0 = \beta \max_c \ln w_c$; set $w_c^{(\beta)} \leftarrow \exp(\beta \ln w_c - c_0)$, $w_t^{(\beta)} \leftarrow \exp(\beta \ln w_t - c_0)$\;
\ForEach{test isolate $t = 1, \dots, n_{\text{te}}$}{
    $q_1(t) \leftarrow \text{WeightedQuantile}(\{s^{(1)}_c\}, \mathbf{w}_{\text{cal}}^{(\beta)}, w_t^{(\beta)}, 1 - \alpha)$\;
    $U_t \leftarrow \min\{k : \sum_{m > k} \hat{P}_{t,m} \leq q_1(t)\}$; \quad $\text{Confident\_S}_t \leftarrow \mathbb{I}(\mathcal{M}[U_t] \leq \log_2 S_{\max})$\;
    $q_2(t) \leftarrow \text{WeightedQuantile}(\{s^{(2)}_c\}, \mathbf{w}_{\text{cal}}^{(\beta)}, w_t^{(\beta)}, 1 - \alpha)$\;
    $\mathcal{C}_{0.90}(t) \leftarrow \{k : \hat{P}_{t,k} \geq 1 - q_2(t)\}$\;
}
\end{algorithm}

\section{Concrete End-to-End Numerical Tensor Walkthrough}
\label{sec:ch3_walkthrough}

To make the data flow completely concrete, consider a real clinical isolate from our blind external \textit{E.\ coli} cohort (isolate \texttt{562.12961}, evaluated on cefoxitin with $\log_2$ \gls{MIC} grid $\mathcal{M}_{\text{FOX}} = \{0, 1, 2, 3, 4, 5, 6\}$ representing $1$ to $64$ mg/L, $K = 7$, \gls{CLSI} susceptible breakpoint $S_{\max} = 8$ mg/L $\Leftrightarrow \log_2 S_{\max} = 3$):
\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Block 1 Output:} Binary row vector $\mathbf{X}_{\text{raw}}[i, :] \in \{0,1\}^{669}$ has value $1$ at RefSeq \texttt{WP\_000246032.1} (\texttt{blaEC-15}, chromosomal AmpC) and $0$ at plasmid \texttt{WP\_000018329.1} (\texttt{blaCMY-2}).
    \item \textbf{Block 2 Output:} Frozen \texttt{ESM-2 150M} assigns centered cosine $0.954 \geq 0.85$ between \texttt{blaEC-15} and \texttt{blaCMY-2}; without decoupling, $[\mathbf{A}_{\text{hom}}]_{\text{blaEC-15}, \text{blaCMY-2}} = 0.954$, injecting a false high resistance signal into the \texttt{blaCMY-2} column.
    \item \textbf{Block 3 Output:} Over 600 unlabeled \textit{E.\ coli} genomes, the tight cluster ($\cos \geq 0.97$) around \texttt{blaEC-15} spans 10 alleles covering $95.5\% \geq 80\%$ of genomes, setting $m_{\text{core}}(\text{blaEC-15}) = 1$, whereas plasmid \texttt{blaCMY-2} has prevalence $8.2\% < 80\%$, giving $m_{\text{core}}(\text{blaCMY-2}) = 0$. \texttt{SelfCoreDecouple} sets $[\mathbf{A}_{\text{dec}}]_{\text{blaEC-15}, \text{blaCMY-2}} = 0.0$, cleanly blocking false propagation.
    \item \textbf{Block 4 Output:} Automated motif parsing of \texttt{PGF\_03272313} (\textit{gyrA}) finds wild-type \texttt{HPHGDSAVYD} $\Rightarrow (\texttt{gyrA\_S83}, \texttt{gyrA\_D87}) = (0, 0)$, and intact porins ($L_{\text{ompF}} = 362$ aa, $L_{\text{ompC}} = 367$ aa), yielding $\mathbf{X}_{\text{qp}}[i, :] = [0,0,0,0,0,0,0,0] \in \{0,1\}^8$.
    \item \textbf{Block 5 Output:} The linear predictor evaluates $\eta_i = \tilde{\mathbf{x}}_i^\top \hat{\boldsymbol{\beta}} \approx -0.18$, and with \texttt{SelfTau}-regularized cutpoints $\hat{\boldsymbol{\tau}} \in \mathbb{R}^6$, outputs $\hat{\mathbf{P}}_i = [0.04, 0.28, 0.49, 0.14, 0.03, 0.01, 0.01] \in \Delta^6$ (peaking at $4$ mg/L).
    \item \textbf{Block 6 Output:} With weighted conformal threshold $q_1(i) = 0.08$, the upper tail mass above index $3$ ($8$ mg/L) is $0.05 \leq 0.08$, yielding safe upper bound $U_i = 3$ ($8$ mg/L $\leq S_{\max}$ $\Rightarrow$ \textbf{Confident Susceptible call}) and 90\% two-sided set $\mathcal{C}_{0.90}(i) = \{2, 4, 8\}$ mg/L (width 3 dilutions), containing the true laboratory \gls{MIC} of $4$ mg/L.
\end{enumerate}

\end{document}
"""
    (CH / "3_Methodology.tex").write_text(ch3, encoding="utf-8")

    ch4 = r"""\documentclass[../main.tex]{subfiles}
\begin{document}

\section{Exact Analytical Gradient Derivations and Verification Gates}
\label{sec:ch4_grads}

Reliable numerical optimization of censored ordinal models with hundreds of correlated genomic features requires exact analytical gradients rather than noisy numerical approximations. Let $S_{i,k} = \sigma(\tau_k - \eta_i)$ and $S'_{i,k} = S_{i,k}(1 - S_{i,k})$ for $k \in \{0, \dots, K-2\}$. Because $\frac{\partial S_{i,k}}{\partial \eta_i} = -S'_{i,k}$ and $\frac{\partial S_{i,k}}{\partial \tau_k} = +S'_{i,k}$, the derivative of the weighted censored negative log-likelihood $\ell_i = -w_i \ln p_i$ with respect to $\eta_i$ takes the closed form:
\begin{equation}
\label{eq:ch4_deta}
\frac{\partial \ell_i}{\partial \eta_i} =
\begin{cases}
\dfrac{w_i}{p_i}\left(S'_{i, j_i} - S'_{i, j_i - 1}\right) & \text{if } k_i = 0 \text{ (exact)}, \\[8pt]
\dfrac{w_i}{p_i} S'_{i, j_i} & \text{if } k_i = 1 \text{ (left-censored)}, \\[8pt]
-\dfrac{w_i}{p_i} S'_{i, j_i} & \text{if } k_i = 2 \text{ (right-censored)},
\end{cases}
\end{equation}
with boundary conventions $S'_{i,-1} = S'_{i, K-1} = 0$. Similarly, the cutpoint gradient accumulates sparse contributions over each observation's active boundary indices:
\begin{equation}
\label{eq:ch4_dtau}
\frac{\partial \mathcal{L}_{\text{NLL}}}{\partial \tau_k} = \sum_{i : k_i=0, j_i=k} -\frac{w_i}{p_i} S'_{i,k} + \sum_{i : k_i=0, j_i-1=k} \frac{w_i}{p_i} S'_{i,k} + \sum_{i : k_i=1, j_i=k} -\frac{w_i}{p_i} S'_{i,k} + \sum_{i : k_i=2, j_i=k} \frac{w_i}{p_i} S'_{i,k}.
\end{equation}
Applying the chain rule through the cumulative softplus map $\tau_k = \tau_0 + \sum_{m=1}^{k} \operatorname{softplus}(r_m)$ yields the exact gradient with respect to unconstrained parameters $\boldsymbol{\theta}_\tau$:
\begin{equation}
\label{eq:ch4_chain}
\frac{\partial \mathcal{L}_{\text{NLL}}}{\partial \tau_0} = \sum_{k=0}^{K-2} \frac{\partial \mathcal{L}_{\text{NLL}}}{\partial \tau_k}, \qquad
\frac{\partial \mathcal{L}_{\text{NLL}}}{\partial r_m} = \sigma(r_m) \sum_{k=m}^{K-2} \frac{\partial \mathcal{L}_{\text{NLL}}}{\partial \tau_k} \quad (m = 1, \dots, K-2).
\end{equation}
Adding the exact quadratic regularization derivatives $\nabla_{\boldsymbol{\beta}} \mathcal{R}_{\text{transfer}} = \boldsymbol{\lambda}_\beta \odot (\boldsymbol{\beta} - \boldsymbol{\beta}_{\text{prior}})$ and $\nabla_{\boldsymbol{\theta}_\tau} \mathcal{R}_{\text{SelfTau}} = \boldsymbol{\lambda}_\tau \odot (\boldsymbol{\theta}_\tau - \boldsymbol{\theta}_{\tau,0})$ yields the full gradient vector passed to L-BFGS-B.

\begin{proposition}[Automated Finite-Difference Verification — Gates \texttt{G0a}/\texttt{G0b}]
Across every new objective implemented in Rounds \texttt{HAV}, \texttt{HAZ}, and \texttt{HBA} (\texttt{MultiDrugBilinearOrdinal}, \texttt{MultiDrugResCrossAttnOrdinal}, \texttt{NodeGateDualEmbGraphOrdinal}, \texttt{AdaptiveTransfer}, \texttt{SelfTau}, and \texttt{SalTau}), central finite differences with step $\varepsilon = 10^{-6}$ satisfy
\begin{equation}
\max_q \frac{\left|g^{\text{analytic}}_q - g^{\text{numeric}}_q\right|}{\max\left(1,\; |g^{\text{analytic}}_q| + |g^{\text{numeric}}_q|\right)} < 10^{-6},
\end{equation}
enforced automatically as a mandatory pre-execution gate before any scientific experiment is permitted to run.
\end{proposition}

\section{Cutpoint Degeneracy Under Asymmetric Commercial Panels and \texttt{SelfTau} Identifiability}
\label{sec:ch4_selftau}

Why do standard ordinal models suffer catastrophic $-13.85$ nats log-likelihood collapse when transferred from a narrow commercial \gls{AST} panel (e.g., European nalidixic acid left-censored at $\leq 4$ mg/L) to a wide target panel (North American panels resolving $1, 2, 4, 8, \dots$ mg/L)?

\begin{theorem}[Cutpoint Boundary Collapse Under Unobserved Interior Bins]
Suppose that in a training panel, no exact observation falls into bin $j^* \in \{1, \dots, K-2\}$ and no censoring boundary terminates at $j^* - 1$, while positive mass falls at $j^*$ via left-censoring ($\leq j^*$) or at higher bins. Then the unregularized censored negative log-likelihood $\mathcal{L}_{\text{NLL}}$ is strictly non-increasing as the spacing $\Delta_{j^*} = \tau_{j^*} - \tau_{j^*-1} = \operatorname{softplus}(r_{j^*}) \to 0^+$. Consequently, any L-BFGS-B trajectory drives $r_{j^*} \to -\infty$, forcing $\hat{P}(Y = j^* \mid \mathbf{x}) = \sigma(\tau_{j^*} - \eta) - \sigma(\tau_{j^*-1} - \eta) \to 0$ uniformly for all $\mathbf{x}$. On any target hospital whose panel resolves bin $j^*$, each exact observation at $j^*$ incurs $\ln \hat{P}(Y = j^*) \to -\infty$.
\end{theorem}

\begin{proof}[Proof Sketch]
Inspecting Eq.~\eqref{eq:ch4_dtau}, if no observation has exact index $j^*$ or boundary index $j^*-1$, then $\tau_{j^*-1}$ appears in $\mathcal{L}_{\text{NLL}}$ only through observations with $j_i < j^*-1$ (pushing $\tau_{j^*-1}$ upward to maximize $S_{i, j_i}$ or minimize $1 - S_{i, j_i}$ only via monotonicity coupling) or not at all; meanwhile any exact mass in bin $j^*+1$ maximizes $S_{i, j^*+1} - S_{i, j^*}$ by shrinking $\tau_{j^*}$ downward toward $\tau_{j^*-1}$. Because $\operatorname{softplus}(r_{j^*})$ has zero penalty as $r_{j^*} \to -\infty$, the infimum is achieved on the degenerate boundary $\Delta_{j^*} = 0$.
\end{proof}

\begin{proposition}[Strict Positive Spacing Guarantee Under \texttt{SelfTau}]
Under the \texttt{SelfTau} penalty $\frac{\lambda_\delta}{2}(r_m - \bar{r}_1)^2$ with $\lambda_\delta > 0$, any unobserved spacing parameter $r_m$ receives zero data gradient $\frac{\partial \mathcal{L}_{\text{NLL}}}{\partial r_m} = 0$ and therefore achieves its exact unique minimizer at $r_m^* = \bar{r}_1 = \ln(e-1)$, yielding strictly positive spacing $\Delta_m^* = \operatorname{softplus}(\bar{r}_1) = 1.0$ logit per unobserved two-fold dilution bin. Thus every interior bin retains well-calibrated non-zero probability mass across arbitrary commercial \gls{AST} cards without requiring any source-species cutpoint template.
\end{proposition}

\section{Finite-Sample Coverage Guarantee and Kish \gls{ESS} Bisection Invariance}
\label{sec:ch4_conformal}

Let $\{(X_i, Y_i)\}_{i=1}^{n_{\text{cal}}} \stackrel{\text{i.i.d.}}{\sim} P_{\text{cal}}$ and let a test point $(X_{n+1}, Y_{n+1}) \sim P_{\text{test}}$ satisfy the covariate-shift assumption $P_{\text{test}}(Y \mid X) = P_{\text{cal}}(Y \mid X)$ with Radon--Nikodym derivative $w(x) = dP_{\text{test}}(x) / dP_{\text{cal}}(x)$. By Tibshirani et al.\ \cite{tibshirani2019conformal}, the weighted conformal prediction set $\mathcal{C}_{1-\alpha}(X_{n+1})$ using exact weights $w(X_i)$ guarantees:
\begin{equation}
\label{eq:ch4_tib}
\mathbb{P}\!\left(Y_{n+1} \in \mathcal{C}_{1-\alpha}(X_{n+1})\right) \geq 1 - \alpha.
\end{equation}
When $w(x)$ is estimated empirically on a high-dimensional genomic matrix $\mathbf{X} \in \{0,1\}^{N \times 669}$, finite-sample estimation variance inflates $\max_i \hat{w}_i / \sum_c \hat{w}_c$, causing two pathologies: (i) the test point's own weight $\tilde{w}_{n+1} > \alpha$ forces $q_{1-\alpha} = +\infty$ (trivially useless full-ladder intervals), or (ii) $\text{ESS}(\hat{\mathbf{w}}_{\text{cal}}) \ll 10$ causes wild quantile variance and under-coverage.

\begin{proposition}[Monotonicity and Exact Ratio Invariance of \texttt{dieu\_tiet\_ess}]
For any non-constant positive calibration weight vector $\mathbf{w}_{\text{cal}} \in \mathbb{R}_+^{n_{\text{cal}}}$, define the tempered effective sample size ratio
\begin{equation}
g(\beta) = \frac{1}{n_{\text{cal}}} \frac{\left(\sum_{i=1}^{n_{\text{cal}}} w_i^\beta\right)^2}{\sum_{i=1}^{n_{\text{cal}}} w_i^{2\beta}}, \qquad \beta \in [0, 1].
\end{equation}
Then: (1) $g(0) = 1$, $g(1) = \text{ESS}(\mathbf{w}_{\text{cal}})/n_{\text{cal}}$, and $g(\beta)$ is continuous and strictly decreasing on $[0, 1]$; (2) whenever $g(1) < \rho_{\min} < 1$, there exists a unique root $\beta^* \in (0, 1)$ such that $g(\beta^*) = \rho_{\min}$, found to precision $2^{-60} < 10^{-18}$ by 60 bisection steps; and (3) shifting both calibration and test log-weights by the identical constant $c_0 = \beta^* \max_i \ln w_i$ prevents floating-point overflow while preserving exact relative weights:
\begin{equation}
\frac{\exp(\beta^* \ln w_c - c_0)}{\exp(\beta^* \ln w_t - c_0)} = \left(\frac{w_c}{w_t}\right)^{\beta^*}.
\end{equation}
\end{proposition}
Moreover, because $\beta^*$ depends \textit{solely} on the unlabeled covariate distributions $(\boldsymbol{\Phi}_{\text{cal}}, \boldsymbol{\Phi}_{\text{te}})$ and never on any test label $Y_{n+1}$, tempering preserves zero test-label leakage while interpolating smoothly between full covariate-shift correction ($\beta = 1$) and uniform weighting ($\beta = 0$) whenever shift is extreme.

\section{Formal Seven-Vector Anti-Data-Leakage Architecture}
\label{sec:ch4_antileakage}

Following the data-leakage framework of Ultralytics \cite{ultralytics2024leakage} and Kapoor \& Narayanan \cite{kapoor2023leakage}, Table~\ref{tab:antileakage} audits all seven potential leakage pathways in genomic \gls{AST} pipelines and documents the exact programmatic barrier enforcing zero leakage inside \texttt{UniMIC-ESM2}.

\begin{table}[H]
\centering
\caption{Formal seven-vector anti-data-leakage audit of \texttt{UniMIC-ESM2} compared against typical genomic ML pitfalls.}
\label{tab:antileakage}
\footnotesize
\resizebox{\textwidth}{!}{%
\begin{tabular}{p{2.8cm}p{4.0cm}p{4.6cm}p{3.0cm}}
\toprule
\textbf{Leakage Vector} & \textbf{How Typical Pipelines Leak} & \textbf{Exact Barrier in \texttt{UniMIC-ESM2}} & \textbf{Automated Audit Check} \\
\midrule
1. Duplicate BioSamples & Same isolate sequenced twice appears in train \& test & Global BioSample deduplication prior to splitting across all 4,503 external genomes & \texttt{soat\_ban\_thao\_3.py}: 0 BioSample overlap \\
\addlinespace
2. Phylogenetic / Clonal Split & Random split within 1 serovar (e.g., You et al.\ 2025) & Strictly serovar-disjoint (10 unseen serovars), genus-disjoint, order-disjoint, and continent-disjoint splits & Explicit disjoint set assertions in \texttt{hav/hax/haz/hbe\_chay.py} \\
\addlinespace
3. Preprocessing / Graph Centering & Computing embedding mean $\boldsymbol{\mu}$ or $\chi^2$/CMIM over train+test & $\boldsymbol{\mu}_{\text{tr}}$ and $\mathbf{A}_{\text{hom}}$ fitted exclusively on \texttt{tr\_prot\_idx}; zero supervised feature filtering & Code audit in \texttt{hav\_models.py} lines 386--400 \\
\addlinespace
4. Hyperparameter / Transfer Tuning & Selecting $(\alpha_0, \lambda_0)$ or $(\lambda_\delta, \rho_{\min})$ on test set & $(\alpha_0, \lambda_0)$ tuned strictly inside nested 3-fold CV of $\mathbf{X}_{\text{ad}}$; fixed defaults locked in preregistrations & \texttt{select\_and\_fit\_adaptive\_tau} + Tables S1--S3 plateaus \\
\addlinespace
5. Unsupervised Target Leakage & Using target labels to prune genes or weight calibration & \texttt{SelfCoreDecouple} and \texttt{w\_prog\_ess} consume unlabeled target features only (0\% target MIC labels) & Function signatures accept \texttt{X\_unlab}/\texttt{phi\_te} only \\
\addlinespace
6. Conformal Calibration Leakage & Computing conformal scores in-sample on training points & Strictly held-out calibration split (source) or 5-fold out-of-fold (\texttt{oof\_conformal\_bundle\_safe}) inside $\mathbf{X}_{\text{ad}}$ & Verified in \texttt{hba\_chay.py} lines 164--192 \\
\addlinespace
7. Temporal Causality Leakage & Randomly mixing 2001--2022 isolates across splits & Strict chronological cutoffs: \textit{S.\ enterica} $\leq 2016 \rightarrow 2017$--2022; \textit{E.\ coli} $\leq 2012 \rightarrow 2013$--2022; \textit{K.\ pn.} $\leq 2010 \rightarrow 2011$--2016 & Temporal scripts in \texttt{hbc\_chay.py} \& \texttt{hbe\_chay.py} \\
\bottomrule
\end{tabular}}
\end{table}

\section{Computational Complexity Analysis}
\label{sec:ch4_complexity}

Let $P = 669$ be the RefSeq protein universe, $d = 640$ the frozen \texttt{ESM-2 150M} embedding width, $U \leq N$ the number of unique binary protein profiles in a cohort, and $P_{\text{ft}}$ the active feature dimension.
\begin{itemize}[leftmargin=20pt]
    \item \textbf{One-time Embedding Extraction:} Encoding 669 unique RefSeq proteins with frozen \texttt{ESM-2 150M} runs once offline on CPU ($\sim 3$ minutes total) and is cached with SHA-256 provenance; new genomes carrying already-cached RefSeq proteins require \textbf{zero} transformer forward passes.
    \item \textbf{Graph Construction and \texttt{SelfCoreDecouple}:} Matrix multiplication $\hat{\mathbf{E}}\hat{\mathbf{E}}^\top$ costs $\mathcal{O}(P^2 d) \approx 2.8 \times 10^8$ FLOPs ($< 15$ ms on laptop CPU). Deduplicated max-pooling via \texttt{np.unique} costs $\mathcal{O}(U \bar{p} P_{\text{tr}})$ where average protein count per isolate $\bar{p} \approx 6$--$12$.
    \item \textbf{L-BFGS-B Ordinal Training and Inference:} Each gradient evaluation costs $\mathcal{O}(N_{\text{tr}}(P_{\text{ft}} + K))$, converging in 20--55 iterations ($\sim 0.004$ seconds per antibiotic on CPU). By contrast, fine-tuning Qwen2-7B via LoRA requires multi-GPU VRAM and orders of magnitude greater energy and latency.
\end{itemize}

\end{document}
"""
    (CH / "4_Theoretical_analysis.tex").write_text(ch4, encoding="utf-8")

    code_selfcore = extract_lines("code/gr1_mic/haz_chay.py", 38, 79)
    code_selftau = extract_lines("code/gr1_mic/hba_chay.py", 36, 83)
    code_ess = extract_lines("code/gr1_mic/haw_conformal.py", 12, 56)

    ch5 = r"""\documentclass[../main.tex]{subfiles}
\begin{document}

\section{Software Implementation of Core \texttt{UniMIC-ESM2} Modules}
\label{sec:ch5_impl}

All experiments, data curation pipelines, model training routines, conformal calibrators, and verification suites are implemented in modular Python 3.13 using \texttt{NumPy}, \texttt{SciPy}, \texttt{pandas}, \texttt{scikit-learn}, and \texttt{PyTorch}/\texttt{transformers} (used once offline for frozen \texttt{ESM-2 150M} encoding) under \texttt{code/gr1\_mic/} at \url{https://github.com/bennyy117/adaptive_salmonella}. Full line-by-line walkthroughs of every block are provided in the companion Vietnamese Code Walkthrough presentation; below we highlight the three foundational production routines implementing \texttt{SelfCoreDecouple}, \texttt{SelfTau} L-BFGS-B optimization, and Kish \gls{ESS} bisection tempering.

\begin{lstlisting}[caption={Source-free unsupervised core--accessory decoupling (\texttt{code/gr1\_mic/haz\_chay.py}).},label=lst:selfcore]
""" + code_selfcore + r"""
\end{lstlisting}

\begin{lstlisting}[caption={\texttt{SelfTau} threshold-geometry prior and L-BFGS-B optimizer (\texttt{code/gr1\_mic/hba\_chay.py}).},label=lst:selftau]
""" + code_selftau + r"""
\end{lstlisting}

\begin{lstlisting}[caption={Unsupervised Kish \gls{ESS} bisection tempering and prognostic weighting (\texttt{code/gr1\_mic/haw\_conformal.py}).},label=lst:ess]
""" + code_ess + r"""
\end{lstlisting}

\section{Training Optimization Dynamics and Hyperparameter Sensitivity Plateaus}
\label{sec:ch5_optim}

Figure~\ref{fig:loss_lbfgs} plots the true L-BFGS-B training objective, held-out validation censored \gls{NLL}, and $\ell_2$ gradient norm $\|\nabla \mathcal{J}(\boldsymbol{\theta})\|_2$ recorded directly on the real \texttt{HBE} \textit{A.\ baumannii} imipenem cohort. Because the objective is smooth and strongly regularized by \texttt{SelfTau} and L2 anchoring, L-BFGS-B achieves superlinear convergence within 15--35 iterations with zero train/validation divergence.

\begin{figure}[H]
    \centering
    \includegraphics[width=\textwidth]{plot_loss_lbfgs.png}
    \caption{Real L-BFGS-B optimization traces on \textit{A.\ baumannii} imipenem (\texttt{HBE} cohort): (left) training total loss and held-out validation censored \gls{NLL}; (right) superlinear decay of analytical gradient norm $\|\nabla \mathcal{J}(\boldsymbol{\theta})\|_2$.}
    \label{fig:loss_lbfgs}
\end{figure}

To prove that our preregistered default hyperparameters ($\tau_{\text{tight}} = 0.97$, $p_{\text{core}} = 0.80$, $\lambda_\delta = 2.0$, $\rho_{\min} = 0.15$) were not overfitted to any evaluation set, Round \texttt{HBD} swept each parameter over wide grids (Tables~\ref{tab:s1}--\ref{tab:s3} and Figure~\ref{fig:plateaus}). All five \texttt{SelfCoreDecouple} grid points produce \textbf{identical results to four decimal places}; \texttt{SelfTau} maintains four-continent \gls{LL} within $[-1.381, -1.342]$ across a \textbf{16-fold span} $\lambda_\delta \in [0.5, 8.0]$; and \texttt{w\_prog\_ess} maintains four-continent coverage within $90.27\%$--$90.58\%$ across a \textbf{7-fold span} $\rho_{\min} \in [0.05, 0.35]$.

\begin{figure}[H]
    \centering
    \includegraphics[width=\textwidth]{plot_sensitivity_plateaus.png}
    \caption{Hyperparameter sensitivity plateaus (Round \texttt{HBD}, Tables~\ref{tab:s2}--\ref{tab:s3}): locked defaults sit comfortably in the interior of wide, flat stability regimes rather than fragile optima.}
    \label{fig:plateaus}
\end{figure}

\begin{table}[H]
\centering
\caption{Hyperparameter sensitivity of \texttt{SelfCoreDecouple} across $(\tau_{\text{tight}}, p_{\text{core}})$ (Table S1): all 5 grid points match to 4 decimal places.}
\label{tab:s1}
\footnotesize
\resizebox{\textwidth}{!}{%
\begin{tabular}{ccccccccc}
\toprule
$\tau_{\text{tight}}$ & $p_{\text{core}}$ & Sal Core & EC Core & Sal Misses & Sal Cov (62) & EC FOX Calls & EC AUG Calls & EC LL \\
\midrule
""" + T["tbl_s1"] + r"""
\bottomrule
\end{tabular}}
\end{table}

\begin{table}[H]
\centering
\begin{minipage}{0.48\textwidth}
\centering
\caption{Sensitivity of \texttt{SelfTau} $\lambda_\delta$ across 4 continents (Table S2).}
\label{tab:s2}
\footnotesize
\begin{tabular}{ccccc}
\toprule
$\lambda_\delta$ & 4-Cont LL & EA & Cov & VME \\
\midrule
""" + T["tbl_s2"] + r"""
\bottomrule
\end{tabular}
\end{minipage}\hfill
\begin{minipage}{0.49\textwidth}
\centering
\caption{Sensitivity of \texttt{w\_prog\_ess} $\rho_{\min}$ (Table S3).}
\label{tab:s3}
\footnotesize
\begin{tabular}{cccccc}
\toprule
$\rho_{\min}$ & 4C Cov & 4C VME & Width & Sal Miss & Sal Cov \\
\midrule
""" + T["tbl_s3"] + r"""
\bottomrule
\end{tabular}
\end{minipage}
\end{table}

\section{Experiment 1: Drug-Catalog-Free \textit{Salmonella} Validation, \texttt{LOFO} Transfer, and Fair ML Decomposition}
\label{sec:ch5_exp1}

Across 10 strictly unseen \textit{Salmonella} serovars ($1,663$ genomes, $14,683$ blind external MICs, $2,172$ resistant isolates; Table~\ref{tab:exp1_sal} and Figure~\ref{fig:hinh1}), \texttt{UniMIC-ESM2} (\texttt{ESM-2 150M HomGraph}) eliminates manual gene-to-drug mapping tables while outperforming the manual catalog benchmark on every clinical safety and probabilistic metric: \gls{VME} drops from $3.22\%$ ($70$ misses) to \textbf{2.12\% (46/2,172 misses; 97.88\% resistant sensitivity)}, held-out \gls{LL} improves from $-1.0314$ to \textbf{$-0.9606$ nats}, and two-sided coverage across all 62 cells with $\geq 20$ exact reads achieves \textbf{91.51\%} (mean width $2.70$ dilutions). Simultaneously, \texttt{UniMIC-ESM2} confidently clears \textbf{83.05\%} ($10,390/12,511$) of susceptible isolates, proving that low \gls{VME} reflects genuine clinical stratification rather than trivial over-calling of resistance.

In the strict Leave-One-Family-Out (\texttt{LOFO}) stress test---removing entire resistance gene families from training---\texttt{ESM-2 150M} transfers \textbf{4/5 unseen families} (\texttt{cmlA} $\leftrightarrow$ \texttt{floR}, \texttt{blaFOX} $\leftrightarrow$ \texttt{blaCMY}, \texttt{aac(3)-II} $\leftrightarrow$ \texttt{aac(3)-VI}, \texttt{tet(B)} $\leftrightarrow$ \texttt{tet(A)}), whereas 3-mer TF-IDF, amino-acid-shuffled \texttt{ESM-2} negative controls, and discrete linear models transfer \textbf{0/5}.

\begin{figure}[H]
    \centering
    \includegraphics[width=\textwidth]{hinh_1_lo_trinh_hieu_nang.png}
    \caption{Ten-round preregistered progression (\texttt{HAV}--\texttt{HBE}) and drug-catalog-free performance across 10 unseen \textit{Salmonella} serovars and \texttt{LOFO} unseen gene-family transfer.}
    \label{fig:hinh1}
\end{figure}

\begin{table}[H]
\centering
\caption{Blind external evaluation on 10 unseen \textit{Salmonella} serovars (14,683 MICs) and 5 held-out \texttt{LOFO} resistance gene families.}
\label{tab:exp1_sal}
\footnotesize
\resizebox{\textwidth}{!}{%
\begin{tabular}{llcccccc}
\toprule
\textbf{Pipeline} & \textbf{Catalog} & \textbf{Calls} & \textbf{Misses (VME)} & \textbf{Cov (62)} & \textbf{Width} & \textbf{LL (nats)} & \textbf{LOFO} \\
\midrule
""" + T["tbl1"] + r"""
\bottomrule
\end{tabular}}
\end{table}

Crucially, Round \texttt{HBD} tested a stringent Reviewer \#2 hypothesis: \textit{what happens if we remove \texttt{class\_weight="balanced"} from \gls{GBDT}, Random Forest, and \gls{MLP} so their probabilities are fairly calibrated, and even feed \gls{GBDT} the exact same \texttt{ESM-2 150M HomGraph} features (\texttt{GBDT\_on\_ESM2\_HomGraph})?} Table~\ref{tab:exp1_fair}, Table~\ref{tab:exp1_fair_wilc}, and Figure~\ref{fig:hinh6} resolve this decisively:
\begin{itemize}[leftmargin=20pt]
    \item Feeding \texttt{ESM-2 HomGraph} features to fair \gls{GBDT} boosts its S/R AUROC by $+7.1$ percentage points ($0.912 \rightarrow 0.982$), proving the independent representation gain of our homology graph.
    \item However, without censored ordinal likelihood + \texttt{SelfTau} + conformal upper bounds, fair unweighted tree ensembles suffer catastrophic \textbf{41.7\%--49.4\% \gls{VME}} ($906$--$1,073$ missed resistant isolates!) on \textit{Salmonella}, whereas \texttt{UniMIC-ESM2} achieves \textbf{2.12\% \gls{VME}} (20$\times$--23$\times$ reduction) AND still statistically defeats all five fair ML competitors on held-out \gls{LL} across \textit{Salmonella} ($p = 2.94 \times 10^{-8}$ to $0.0213$), cross-genus adaptation (16/16 wins vs.\ \texttt{GBDT\_on\_ESM2}, $p = 2.41 \times 10^{-17}$), and \textit{A.\ baumannii} ($p = 0.0020$).
\end{itemize}

\begin{figure}[H]
    \centering
    \includegraphics[width=\textwidth]{hinh_6_fair_ml_sensitivity.png}
    \caption{Fair unweighted ML decomposition (\texttt{class\_weight=None} and \texttt{GBDT\_on\_ESM2\_HomGraph}) and flat sensitivity plateaus (Round \texttt{HBD}).}
    \label{fig:hinh6}
\end{figure}

\begin{table}[H]
\centering
\caption{Fair unweighted ML comparison across \textit{Salmonella}, cross-genus few-shot, and \textit{A.\ baumannii} (Round \texttt{HBD}).}
\label{tab:exp1_fair}
\footnotesize
\resizebox{\textwidth}{!}{%
\begin{tabular}{llccccc}
\toprule
\textbf{Regime} & \textbf{Method} & \textbf{LL (nats)} & \textbf{VME} & \textbf{Coverage} & \textbf{AUROC} & \textbf{F1} \\
\midrule
""" + T["tbl5"] + r"""
\bottomrule
\end{tabular}}
\end{table}

\begin{table}[H]
\centering
\caption{Paired Bootstrap 95\% CI ($B=2,000$) and two-sided Wilcoxon signed-rank tests for \texttt{UniMIC-ESM2} vs.\ fair unweighted ML baselines.}
\label{tab:exp1_fair_wilc}
\footnotesize
\resizebox{\textwidth}{!}{%
\begin{tabular}{llccc}
\toprule
\textbf{Benchmark} & \textbf{Baseline} & \textbf{Mean $\Delta$LL} & \textbf{95\% Bootstrap CI} & \textbf{Wilcoxon $p$} \\
\midrule
""" + T["tbl5w"] + r"""
\bottomrule
\end{tabular}}
\end{table}

\section{Experiment 2: Source-Free \texttt{SelfCoreDecouple} Across Four Target Genera and Three Orders}
\label{sec:ch5_exp2}

Figure~\ref{fig:hinh2} illustrates the dramatic rescue achieved by source-free \texttt{SelfCoreDecouple}. On blind zero-shot transfer from \textit{Salmonella} to \textit{E.\ coli} (0 target labels), raw \texttt{ESM-2} homology propagation collapses cefoxitin confident susceptible calls to $5.2\%$ and amoxicillin/clavulanate calls to $0.3\%$ due to the \texttt{blaEC}--\texttt{blaCMY-2} collision. Applying unsupervised \texttt{SelfCoreDecouple} rescues cefoxitin calls \textbf{15-fold} ($5.2\% \rightarrow 77.5\%$) and amoxicillin/clavulanate calls \textbf{195-fold} ($0.3\% \rightarrow 50.8\%$), raising 6-drug zero-shot coverage from $66.8\%$ to $80.8\%$.

Across all four target genera spanning three bacterial orders, \texttt{SelfCoreDecouple} identifies \textbf{225 / 225 (100.0\%)} true intrinsic chromosomal core loci with \textbf{zero acquired plasmid or carbapenemase false positives}:
\begin{itemize}[leftmargin=20pt]
    \item \textit{E.\ coli} (\textit{Enterobacterales}): \textbf{10/10} chromosomal \texttt{blaEC} alleles (95.5\% union prevalence); 0 plasmid false positives.
    \item \textit{K.\ pneumoniae} (\textit{Enterobacterales}): \textbf{57/57} chromosomal \texttt{blaSHV}/\texttt{blaOKP}/\texttt{blaLEN}/\texttt{fosA}/\texttt{oqx} loci; 0 false positives on epidemic \texttt{blaKPC} (72\% prevalence), \texttt{blaNDM-1}, or \texttt{blaOXA-48}.
    \item \textit{A.\ baumannii} \gls{CRAB} (\textit{Moraxellales}): \textbf{70/70} chromosomal \texttt{blaADC} (37) and \texttt{blaOXA-51}-like (33) alleles; 0/131 false positives on acquired \texttt{blaOXA-23}/\texttt{blaOXA-24}/\texttt{blaNDM}.
    \item \textit{P.\ aeruginosa} (\textit{Pseudomonadales}): \textbf{88/88} chromosomal loci (49 \texttt{blaPDC}, 35 \texttt{blaOXA-50}, 2 \texttt{APH(3')-IIb}, 1 \texttt{FosA}, 1 \texttt{CatB7}); 0 acquired carbapenemase false positives.
\end{itemize}

\begin{figure}[H]
    \centering
    \includegraphics[width=\textwidth]{hinh_2_selfcore_decouple.png}
    \caption{Impact of source-free \texttt{SelfCoreDecouple} on blind zero-shot \textit{E.\ coli} transfer and from-scratch adaptation, achieving 225/225 (100.0\%) chromosomal core precision across 4 target genera and 3 bacterial orders.}
    \label{fig:hinh2}
\end{figure}

\section{Experiment 3: Cross-Genus Few-Shot Learning Curves (\textit{E.\ coli} and \textit{K.\ pneumoniae})}
\label{sec:ch5_exp3}

Table~\ref{tab:exp3_fewshot} and Figure~\ref{fig:hinh3} trace adaptation curves across $n_{\text{lab}} \in \{0, 20, 50, 100, 200\}$ labeled target isolates (5 stratified splits). At the scarce-label extreme ($n_{\text{lab}} = 20$), \texttt{AdaptiveTransfer\_SelfTau} reduces \textit{E.\ coli} \gls{VME} from $11.06\%$ (\texttt{Scratch\_LinRaw}) and $6.37\%$ (\texttt{Scratch\_ESM2\_SelfTau}) down to \textbf{4.41\%} while achieving best \gls{LL} ($-1.2644$). On multidrug-resistant hospital \textit{K.\ pneumoniae} (97.3\% non-US, including Vietnam and Thailand), \texttt{AdaptiveTransfer\_SelfTau} cuts \gls{VME} ten-fold from $33.81\%$ (zero-shot) to \textbf{3.30\%} at $n=20$ and \textbf{1.39\%} at $n=50$. Inspection of inner-CV selections confirms mechanistic intelligence: on \textit{K.\ pneumoniae} gentamicin (shared \texttt{aac}/\texttt{aad} mechanisms), \texttt{AdaptiveTransfer} maintains strong prior anchoring (mean $\lambda_0 = 5.60$), whereas on cefoxitin it automatically turns off the \textit{Salmonella} prior \textbf{90\% of the time} to assign top positive weights to hospital carbapenemases \texttt{blaKPC} ($+2.23$), \texttt{blaNDM-1} ($+1.50$), and \texttt{blaOXA-48} ($+2.05$).

\begin{figure}[H]
    \centering
    \includegraphics[width=\textwidth]{hinh_3_fewshot_curves.png}
    \caption{Cross-genus few-shot learning curves ($n_{\text{lab}} \in \{0, 20, 50, 100, 200\}$) on \textit{E.\ coli} and \textit{K.\ pneumoniae}, illustrating zero negative transfer and smooth \texttt{SelfTau} stability.}
    \label{fig:hinh3}
\end{figure}

\begin{table}[H]
\centering
\caption{Cross-genus few-shot adaptation results on \textit{E.\ coli} (6 drugs) and \textit{K.\ pneumoniae} (4 drugs).}
\label{tab:exp3_fewshot}
\footnotesize
\resizebox{\textwidth}{!}{%
\begin{tabular}{lclccccc}
\toprule
\textbf{Species} & $n_{\text{lab}}$ & \textbf{Method} & \textbf{LL (nats)} & \textbf{EA ($\pm 1$)} & \textbf{VME} & \textbf{Coverage} & \textbf{Width} \\
\midrule
""" + T["tbl2"] + r"""
\bottomrule
\end{tabular}}
\end{table}

\section{Experiment 4: Four Real Cross-Continent Deployments and Vitek Causal Ablation}
\label{sec:ch5_exp4}

Table~\ref{tab:exp4_cc} and Figure~\ref{fig:hinh4} evaluate real geographic deployment across four directional continental shifts: \textit{E.\ coli} North America $\leftrightarrow$ Europe and \textit{K.\ pneumoniae} Europe/Americas $\leftrightarrow$ Southeast Asia (Vietnam/Thailand). Without threshold regularization (\texttt{NoTau}), narrow European panels cause cutpoint collapse on EU$\rightarrow$NA nalidixic acid (\gls{LL} $= -13.85$ nats; 4-continent mean $-2.289$ nats), and unweighted conformal calibration drops to \textbf{76.48\%} coverage (nalidixic acid $16.3\%$). Combining \texttt{SelfTau} with \texttt{w\_prog\_ess} cures both failures simultaneously:
\begin{itemize}[leftmargin=20pt]
    \item \texttt{SelfTau} improves EU$\rightarrow$NA nalidixic acid by \textbf{$+11.85$ nats} ($-13.85 \rightarrow -1.995$) and lifts 4-continent mean \gls{LL} from $-2.289$ to \textbf{$-1.355$ nats}, outperforming even \textit{Salmonella}-anchored \texttt{SalTau} ($-1.465$ nats, $87.6\%$ coverage) by eliminating source-species bimodal cutpoint bias.
    \item \texttt{w\_prog\_ess} restores 4-continent two-sided conformal coverage from \textbf{76.48\% to 90.50\%} (nalidixic acid $16.3\% \rightarrow 99.9\%$).
    \item In Round \texttt{HBA}'s synthetic Vitek-card causal ablation (artificially narrowing wide North American panels to commercial Vitek censoring limits while keeping genomes and labels identical), \texttt{SelfTau} wins \textbf{6/6 antibiotics} and boosts Essential Agreement by \textbf{$+8.6$ percentage points}, proving a direct causal mechanism.
\end{itemize}

\begin{figure}[H]
    \centering
    \includegraphics[width=\textwidth]{hinh_4_cross_continent_selftau.png}
    \caption{Four real cross-continent deployments and synthetic Vitek panel-narrowing causal ablation, demonstrating \texttt{SelfTau} cutpoint stabilization and \texttt{w\_prog\_ess} coverage restoration.}
    \label{fig:hinh4}
\end{figure}

\begin{table}[H]
\centering
\caption{Real cross-continent deployment performance across four geographic transfer directions.}
\label{tab:exp4_cc}
\footnotesize
\resizebox{\textwidth}{!}{%
\begin{tabular}{lllccccc}
\toprule
\textbf{Species} & \textbf{Direction} & \textbf{Method} & \textbf{LL (nats)} & \textbf{EA ($\pm 1$)} & \textbf{VME} & \textbf{Coverage} & \textbf{Width} \\
\midrule
""" + T["tbl3"] + r"""
\bottomrule
\end{tabular}}
\end{table}

\section{Experiment 5: Multi-Order Generalization (\textit{A.\ baumannii} CRAB \& \textit{P.\ aeruginosa}), Temporal Shift, and Modular \texttt{QRDR/Porin}}
\label{sec:ch5_exp5}

To demonstrate that \texttt{UniMIC-ESM2} generalizes far beyond \textit{Enterobacterales} and remains robust under prospective temporal evolution and chromosomal point mutations, Rounds \texttt{HBC} and \texttt{HBE} executed three definitive extensions (Tables~\ref{tab:exp5_hbe}--\ref{tab:exp5_wilc}, Figures~\ref{fig:hinh5} and~\ref{fig:hinh7}):

\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Modular Unsupervised \texttt{QRDR/Porin} Extension:} Biological verification confirms that a single \texttt{gyrA\_S83} mutation enriches ciprofloxacin resistance \textbf{149-fold} in \textit{E.\ coli} ($0.5\% \rightarrow 74.5\%$) and reaches \textbf{99.8\%} ($452/453$) in \textit{K.\ pneumoniae}. Appending the 8 unsupervised \gls{QRDR}/\textit{Porin} columns significantly improves few-shot \gls{LL} on both \textit{E.\ coli} ($-0.9983 \rightarrow -0.9621$, 26/30 wins, $p=1.40\times 10^{-5}$; ciprofloxacin \gls{VME} $= \mathbf{0.00\%}$, AUROC $= \mathbf{0.9922}$) and \textit{K.\ pneumoniae} ($-0.8275 \rightarrow -0.7814$, 15/20 wins, $p=7.30\times 10^{-3}$). On prospective \textbf{temporal shift} (\textit{E.\ coli} $\leq 2012 \rightarrow 2013$--2022), \texttt{QRDR/Porin} improves \textit{every} metric simultaneously: \textbf{$+0.404$ nats \gls{LL}} ($-1.467 \rightarrow -1.063$), \textbf{$+4.34$ pp \gls{EA}} ($80.0\% \rightarrow 84.3\%$), \textbf{$+3.70$ pp AUROC} ($0.894 \rightarrow 0.931$), and lower \gls{VME} ($12.6\% \rightarrow 11.1\%$); on future \textit{K.\ pneumoniae} (2011--2016), \gls{LL} improves $+0.102$ nats and \gls{EA} rises $69.5\% \rightarrow 73.2\%$.
    \item \textbf{Expanded 6-Drug \gls{WHO} Priority-1 \gls{CRAB} \textit{A.\ baumannii} (Order 2, \textit{Moraxellales}):} Purely \textit{Salmonella}-trained \texttt{UniMIC-ESM2} achieves \textbf{0.9197 zero-shot S/R AUROC} on \textit{A.\ baumannii} gentamicin. Across the expanded 6-drug \gls{CRAB} cohort ($600$ BioSamples, $3,170$ MICs, $828$ exact---$9.2\times$ Round \texttt{HBC}), \texttt{UniMIC\_SelfTau} ranks \textbf{\#1 in held-out \gls{LL}} ($-0.9061$), beating \texttt{GBDT\_Fair} (26/30, $p=4.71\times 10^{-7}$), \texttt{GBDT\_on\_ESM2\_HomGraph} (29/30, $p=1.64\times 10^{-7}$), and \texttt{NoTau} (21/30, $p=2.02\times 10^{-3}$), with \textbf{89.86\% coverage}, \textbf{2.00\% \gls{VME}}, \textbf{0.9018 overall AUROC}, and \textbf{0.9045 carbapenem (IMP+MEM) AUROC} ($3.37\%$ \gls{VME}).
    \item \textbf{Third Bacterial Order --- \textit{Pseudomonas aeruginosa} (Order 3, \textit{Pseudomonadales}):} Across $500$ BioSamples ($3,000$ MICs, $1,490$ exact, $78.8\%$ non-US) spanning 6 anti-pseudomonal drugs, \texttt{UniMIC\_SelfTau} ranks \textbf{\#1 in held-out \gls{LL}} ($-1.4327$, beating \texttt{GBDT\_Fair} \textbf{30/30} at $p=1.86\times 10^{-9}$, \texttt{GBDT\_on\_ESM2} \textbf{30/30} at $p=1.86\times 10^{-9}$, \texttt{NoTau} 6/6 drugs at $p=6.91\times 10^{-7}$, and \texttt{Scratch\_LinRaw} 25/30 at $p=4.42\times 10^{-6}$) AND \textbf{\#1 in AUROC} ($0.7548$), while preserving \textbf{91.12\% conformal coverage} ($4.54\%$ \gls{VME}). As prospectively hypothesized in \texttt{HBE10}, \textit{P.\ aeruginosa} AUROC ($0.755$) is lower than \textit{A.\ baumannii} ($0.902$) because carbapenem/cephalosporin resistance in \textit{P.\ aeruginosa} depends heavily on non-\gls{NDARO} regulatory mechanisms (\texttt{oprD} loss and \texttt{Mex} efflux derepression).
\end{enumerate}

\begin{figure}[H]
    \centering
    \includegraphics[width=\textwidth]{hinh_5_ml_crossorder_temporal.png}
    \caption{Cross-order transfer to \textit{A.\ baumannii}, ML baseline comparison, and prospective temporal shift across \textit{S.\ enterica}, \textit{E.\ coli}, and \textit{K.\ pneumoniae} (Round \texttt{HBC}).}
    \label{fig:hinh5}
\end{figure}

\begin{figure}[H]
    \centering
    \includegraphics[width=\textwidth]{hinh_7_hbe_extensions.png}
    \caption{Round \texttt{HBE} breakthroughs: modular \gls{QRDR}/\textit{Porin} gains on few-shot and temporal shifts, 6-drug \gls{CRAB} \textit{A.\ baumannii}, and 3rd-order \textit{P.\ aeruginosa} benchmarks.}
    \label{fig:hinh7}
\end{figure}

\begin{table}[H]
\centering
\caption{Round \texttt{HBE} benchmarks: modular \gls{QRDR}/\textit{Porin} extension, 6-drug \gls{CRAB} \textit{A.\ baumannii}, and 3rd-order \textit{P.\ aeruginosa}.}
\label{tab:exp5_hbe}
\footnotesize
\resizebox{\textwidth}{!}{%
\begin{tabular}{llcccccc}
\toprule
\textbf{Regime} & \textbf{Method} & \textbf{LL} & \textbf{EA} & \textbf{VME} & \textbf{Cov} & \textbf{AUROC} & \textbf{F1} \\
\midrule
""" + T["tbl6"] + r"""
\bottomrule
\end{tabular}}
\end{table}

\begin{table}[H]
\centering
\caption{Round \texttt{HBE} paired Bootstrap 95\% CI ($B=2,000$) and two-sided Wilcoxon signed-rank significance tests.}
\label{tab:exp5_wilc}
\footnotesize
\resizebox{\textwidth}{!}{%
\begin{tabular}{llcccc}
\toprule
\textbf{Benchmark} & \textbf{Baseline} & \textbf{Wins} & \textbf{Mean $\Delta$LL} & \textbf{95\% Bootstrap CI} & \textbf{Wilcoxon $p$} \\
\midrule
""" + T["tbl6w"] + r"""
\bottomrule
\end{tabular}}
\end{table}

\section{Honest Negative Results and Boundary Analysis}
\label{sec:ch5_negative}

Consistent with our preregistered methodology (64 passed, 32 failed out of 96 hypotheses), we explicitly report four genuine negative or boundary findings rather than concealing them:
\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Residue-Level Attention Instability:} In Round \texttt{HAV}, catalytic active-site enrichment of \texttt{MultiDrugResCrossAttnOrdinal} on \texttt{blaCMY-2} varied widely across three random seeds ($3.17\times$, $0.32\times$, $0.93\times$), confirming that attention maps should not be over-interpreted as mechanistic binding proofs.
    \item \textbf{Active Learning Tail Distortion:} Unlabeled hybrid active sampling (\texttt{Active\_Hybrid}, Rounds \texttt{HAZ}/\texttt{HBA}) degraded tail log-likelihood relative to stratified random sampling by skewing calibration representativeness.
    \item \textbf{Extreme Homology Cutoff (\texttt{sul3}) and Statistical Tie with \texttt{RF\_Fair} on \texttt{Abau6}:} The highly diverged sulfonamide family \texttt{sul3} ($\cos < 0.85$ to \texttt{sul1}/\texttt{sul2}) did not transfer zero-shot. On \texttt{Abau6} (where 5/6 drugs have no \textit{Salmonella} prior), \texttt{UniMIC\_SelfTau} tied \texttt{RF\_Fair} statistically on \gls{LL} ($-0.9061$ vs.\ $-0.9151$, $p = 0.792$) and showed lower point \gls{EA} ($59.9\%$ vs.\ $73.1\%$) because class-balanced weighting prioritizes calibrated tails and low \gls{VME} over majority-mode \gls{EA}.
    \item \textbf{Non-CDS Biological Ceiling and Multi-Year Temporal Drift:} Unmodeled promoter mutations (e.g., \texttt{ampC} promoter hyper-expression in \textit{E.\ coli}) and complex efflux/porin regulation in \textit{P.\ aeruginosa} cap \gls{CDS}-only predictability, while multi-year lineage turnover lowers unadapted \textit{K.\ pneumoniae} 2011--2016 coverage to $83.1\%$, motivating periodic 50-isolate local recalibration.
\end{enumerate}

\end{document}
"""
    (CH / "5_Numerical_results.tex").write_text(ch5, encoding="utf-8")

    ch6 = r"""\documentclass[../main.tex]{subfiles}
\begin{document}

\section{Summary of Achievements}
\label{sec:ch6_summary}

This thesis designed, formalized, implemented, and validated \textbf{\texttt{UniMIC-ESM2}}, a drug-mapping catalog-free censored ordinal \gls{MIC} prediction system that systematically closes the gap between near-clonal binary benchmarks (You et al., \textit{Engineering} 2025 \cite{you2025sarpllm}) and real-world multi-hospital genomic surveillance. Through ten consecutive preregistered, falsifiable experimental rounds (\texttt{HAV}--\texttt{HBE}; 96 hypotheses, 64 passed, 32 failed) audited automatically across 12 independent verification suites (\texttt{soat\_ban\_thao\_3.py}: \textbf{104/104 exact matches}), the project established five enduring findings:

\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Frozen Protein Language Model Graphs Eliminate Manual Gene--Drug Catalogs:} \texttt{ESM-2 150M HomGraph} achieves \textbf{2.12\% \gls{VME}} (97.88\% resistant sensitivity, 83.05\% confident susceptible clearance), \textbf{0.9847 AUROC}, \textbf{91.51\% coverage}, and \textbf{$-0.9606$ nats \gls{LL}} on 10 unseen \textit{Salmonella} serovars while transferring \textbf{4/5} unseen gene families (\texttt{LOFO}) and cutting \gls{VME} 20--23$\times$ relative to fair unweighted tree ensembles.
    \item \textbf{Unsupervised Core--Accessory Decoupling Scales Across Bacterial Orders:} \texttt{SelfCoreDecouple} achieves \textbf{225/225 (100.0\%)} chromosomal core precision across four target genera and three bacterial orders (\textit{E.\ coli}, \textit{K.\ pneumoniae}, \textit{A.\ baumannii}, \textit{P.\ aeruginosa}) with zero carbapenemase false positives, using zero labels.
    \item \textbf{Source-Free Regularization Solves Geographic Panel Asymmetry:} \texttt{SelfTau} cures narrow-panel cutpoint explosion ($+11.85$ nats on EU$\rightarrow$NA nalidixic acid; 6/6 drugs under Vitek causal ablation), and \texttt{w\_prog\_ess} restores four-continent conformal coverage from \textbf{76.48\% to 90.50\%} on wide flat hyperparameter plateaus.
    \item \textbf{Multi-Order and Chromosomal Point-Mutation Extensibility:} Evaluated blindly on \textbf{26,780 external broth-dilution MICs} across \textbf{4,503 genomes, 5 genera, 3 orders, and 669 RefSeq proteins}, \texttt{UniMIC-ESM2} ranks \textbf{\#1 in held-out \gls{LL}} on both 6-drug \gls{CRAB} \textit{A.\ baumannii} and 3rd-order \textit{P.\ aeruginosa}, while 8 label-blind \gls{QRDR}/\textit{Porin} features gain \textbf{$+0.404$ nats} on future 2013--2022 \textit{E.\ coli} shift and achieve \textbf{0.00\%} ciprofloxacin \gls{VME}.
    \item \textbf{Accessible CPU Engineering and Zero-Leakage Reproducibility:} The entire training, calibration, and audit pipeline executes on standard laptop CPU hardware ($0.004$ seconds per antibiotic) without GPU fine-tuning.
\end{enumerate}

\section{Clinical Positioning and Recommended Deployment Protocol}
\label{sec:ch6_clinical}

In alignment with \gls{FDA} Class II guidance for standalone phenotypic \gls{AST} systems ($\text{VME} \leq 1.5\%$ and $\text{EA} \geq 90\%$ across all antimicrobials \cite{fda2009ast}), we transparently position \texttt{UniMIC-ESM2} as a \textbf{genomic surveillance and uncertainty-quantified clinical risk-triage decision support tool}, rather than a standalone replacement for hospital broth-dilution culture. For prospective hospital deployment, we recommend a three-step standard operating procedure:
\begin{enumerate}[leftmargin=20pt]
    \item Run unlabeled \texttt{SelfCoreDecouple} on local surveillance assemblies to decouple species-core loci automatically;
    \item Perform periodic local recalibration whenever 50 newly phenotyped local isolates accumulate (restoring conformal coverage and adapting to emerging clones via \texttt{AdaptiveTransfer} + \texttt{SelfTau});
    \item Route isolates with safe upper bound $U_{i,d} \leq S_{\max,d}$ to rapid risk-stratified reporting while automatically deferring isolates whose 90\% conformal set spans the clinical breakpoint to confirmatory phenotypic \gls{AST}.
\end{enumerate}

\section{Future Research Directions}
\label{sec:ch6_future}

Four promising directions naturally extend this research:
\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Non-Coding Regulatory and Promoter Sequence Modeling:} Integrating upstream promoter sequence motifs (e.g., \textit{E.\ coli} \texttt{ampC} promoter, \texttt{ISAba1} upstream of \texttt{blaADC}/\texttt{blaOXA-51}, and \textit{P.\ aeruginosa} \texttt{oprD}/\texttt{mexR} regulatory lesions) to raise the biological predictability ceiling on non-fermenters.
    \item \textbf{True Zero-Shot Novel Antibiotic Transfer:} Coupling the decoupled \texttt{ESM-2 150M} protein representation with chemical foundation models (\texttt{ChemBERTa-2}) on larger multi-drug panels (25--40 antibiotics) to predict \gls{MIC} distributions for newly approved $\beta$-lactam/$\beta$-lactamase inhibitor combinations.
    \item \textbf{Long-Read Metagenomic Direct-from-Specimen Inference:} Evaluating \texttt{UniMIC-ESM2} under partial assembly fragmentation from rapid Oxford Nanopore clinical metagenomics to shorten time-to-triage below 6 hours.
    \item \textbf{Prospective Multi-Center Hospital Validation:} Conducting a prospective paired clinical evaluation across Vietnamese and international tertiary hospitals under TRIPOD+AI reporting standards \cite{collins2024tripodai}.
\end{enumerate}

\end{document}
"""
    (CH / "6_Conclusions.tex").write_text(ch6, encoding="utf-8")

    app_a = r"""\documentclass[../main.tex]{subfiles}
\begin{document}

\section{Summary of the Ten Preregistered Experimental Rounds (\texttt{HAV}--\texttt{HBE})}
\label{sec:app_rounds}

Every major hypothesis across the entire research lifecycle was locked in an immutable \texttt{PREREGISTRATION\_*.md} protocol prior to executing code and scored automatically by dedicated round evaluators (\texttt{hav\_cham.py} through \texttt{hbe\_cham.py}). Table~\ref{tab:app_rounds} summarizes the complete 96-test scientific ledger.

\begin{table}[H]
\centering
\caption{Complete ten-round preregistered hypothesis ledger (\texttt{HAV}--\texttt{HBE}: 96 falsifiable tests, 64 passed, 32 failed vs.\ 23.55 expected misses).}
\label{tab:app_rounds}
\footnotesize
\resizebox{\textwidth}{!}{%
\begin{tabular}{llccp{6.8cm}}
\toprule
\textbf{Round} & \textbf{Core Scientific Focus} & \textbf{Passed / Total} & \textbf{Verifier Script} & \textbf{Key Verified Discovery / Negative Finding} \\
\midrule
\texttt{HAV} & \texttt{ESM-2} HomGraph, LOFO, ResCrossAttn & 8 / 12 & \texttt{hav\_cham.py} & 4/5 unseen gene-family transfer (0/5 baselines); residue attention unstable across seeds \\
\texttt{HAW} & \texttt{ESM-2 150M} scaling + \texttt{w\_prog\_ess} & 7 / 10 & \texttt{haw\_cham.py} & 2.12\% VME on 10 \textit{Salmonella} serovars; \texttt{w\_prog\_ess} fixes Kish ESS collapse \\
\texttt{HAX} & Blind external \textit{E.\ coli} \& \textit{K.\ pn.} & 6 / 10 & \texttt{hax\_cham.py} & Discovered \texttt{blaEC}--\texttt{blaCMY-2} chromosomal core collision \\
\texttt{HAY} & Core masking + few-shot adaptation & 6 / 9 & \texttt{hay\_cham.py} & Rescued \textit{E.\ coli} FOX 15$\times$ \& AUG 195$\times$; exposed negative transfer on \textit{K.\ pn.} \\
\texttt{HAZ} & \texttt{SelfCoreDecouple} + \texttt{AdaptiveTransfer} & 7 / 10 & \texttt{haz\_cham.py} & 100\% unsupervised core separation; nested CV shuts off prior 90\% on \textit{K.\ pn.} FOX \\
\texttt{HBA} & \texttt{SelfTau} + 4 continents + Vitek ablation & 6 / 10 & \texttt{hba\_cham.py} & $+11.85$ nats EU$\rightarrow$NA NAL; 6/6 Vitek ablation; \texttt{SelfTau} beats \texttt{SalTau} \\
\texttt{HBB} & Full \texttt{SelfTau} + \texttt{w\_prog\_ess} unification & 4 / 6 & \texttt{hbb\_cham.py} & 4-continent coverage $76.5\% \rightarrow 90.5\%$; $\geq 90.5\%$ across all 6 core regimes \\
\texttt{HBC} & Cross-order \textit{A.\ baumannii} + temporal + ML & 6 / 9 & \texttt{hbc\_cham.py} & 0.9197 zero-shot cross-order AUROC; \#1 on 3-genus temporal splits \\
\texttt{HBD} & Fair unweighted ML + sensitivity plateaus & 6 / 10 & \texttt{hbd\_cham.py} & 20--23$\times$ lower VME vs.\ fair trees; flat 16$\times$/7$\times$ sensitivity plateaus \\
\texttt{HBE} & \texttt{QRDR/Porin} + 6-drug CRAB + \textit{P.\ aeruginosa} & 8 / 10 & \texttt{hbe\_cham.py} & $+0.404$ nats temporal \textit{E.\ coli}; 225/225 core precision across 3 orders; \#1 LL on Order 2 \& 3 \\
\midrule
\textbf{Total} & \textbf{10 Consecutive Preregistered Rounds} & \textbf{64 / 96} & \textbf{12 Suites} & \textbf{32 failed vs.\ 23.55 expected misses; 104/104 \texttt{soat\_ban\_thao\_3.py} PASS} \\
\bottomrule
\end{tabular}}
\end{table}

\section{One-Command Automated Reproducibility Audit}
\label{sec:app_audit}

Any reviewer or instructor can independently re-verify every dataset integrity rule (zero BioSample duplicates, 100\% Laboratory Method, 100\% mg/L, 0\% Disk diffusion), every statistical table, every figure CSV, all 96 preregistered ledger rows, and all 12 independent verification scripts in approximately 20 seconds on a standard CPU laptop by executing:
\begin{lstlisting}[language=bash, caption={Single-command automated verification of all 104 manuscript and repository checks.}]
git clone https://github.com/bennyy117/adaptive_salmonella.git
cd adaptive_salmonella
python code/gr1_mic/soat_ban_thao_3.py
# Expected output:
#   so cai tu chu HAV..HBE: 96 phep thu that, 64 dat, 32 truot (du bao truot 23.55)
#   so phep kiem ban thao 3: 104 (dat 104, lech 0)
#   TAT CA KHOP
\end{lstlisting}

\end{document}
"""
    (CH / "Appendix_A.tex").write_text(app_a, encoding="utf-8")
    print(f"Wrote full HUST LaTeX report project to {OUT}")


if __name__ == "__main__":
    write_all_files()
