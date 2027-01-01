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
    s = s.replace("—", ", ").replace("–", " to ")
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
        (ARCH / "01_arch_overview_en.png", "01_arch_overview_en.png"),
        (ARCH / "02_arch_stage1_en.png", "02_arch_stage1_en.png"),
        (ARCH / "03_arch_stage2_en.png", "03_arch_stage2_en.png"),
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
                .replace("—", "-").replace("–", "-").replace("đ", "d").replace("Đ", "D"))
        ln = unicodedata.normalize("NFKD", ln).encode("ascii", "ignore").decode("ascii")
        clean.append(ln)
    return "\n".join(clean)


# tạo các bảng số liệu latex từ tệp kết quả csv
def build_latex_tables():
    # xử lý và định dạng dữ liệu cho phần fmt num
    def fmt_num(v, fmt="{:.2f}", suffix=""):
        if pd.isna(v):
            return "N/A"
        return fmt.format(float(v)) + suffix

    t1 = pd.read_csv(B3 / "bang_1_salmonella_catalog_free.csv")
    rows1 = []
    for _, r in t1.iterrows():
        bold = "ESM-2 150M" in str(r["pipeline"])
        lofo_str = "N/A" if pd.isna(r["lofo_5"]) else tex_esc(r["lofo_5"])
        vals = [
            tex_esc(r["pipeline"]),
            tex_esc(r["catalog"]),
            fmt_num(r["calls"] * 100 if pd.notna(r["calls"]) else r["calls"], "{:.1f}", "\\%"),
            f"{int(r['misses'])} ({r['vme']*100:.2f}\\%)",
            fmt_num(r["cov62"] * 100 if pd.notna(r["cov62"]) else r["cov62"], "{:.2f}", "\\%"),
            fmt_num(r["width"], "{:.2f}"),
            fmt_num(r["ll"], "{:.4f}"),
            lofo_str,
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
            fmt_num(r["ll"], "{:.4f}"),
            fmt_num(r["vme"] * 100 if pd.notna(r["vme"]) else r["vme"], "{:.2f}", "\\%"),
            fmt_num(r["cov"] * 100 if pd.notna(r["cov"]) else r["cov"], "{:.2f}", "\\%"),
            fmt_num(r["auroc"], "{:.4f}"),
            fmt_num(r["f1"], "{:.4f}"),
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
            fmt_num(r["ll"], "{:.4f}"),
            fmt_num(r["ea"] * 100 if pd.notna(r["ea"]) else r["ea"], "{:.2f}", "\\%"),
            fmt_num(r["vme"] * 100 if pd.notna(r["vme"]) else r["vme"], "{:.2f}", "\\%"),
            fmt_num(r["cov"] * 100 if pd.notna(r["cov"]) else r["cov"], "{:.2f}", "\\%"),
            fmt_num(r["auroc"], "{:.4f}"),
            fmt_num(r["f1"], "{:.4f}"),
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
\usepackage{array}
\usepackage{booktabs}
\usepackage{longtable}
\usepackage{etoolbox}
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

\newcolumntype{L}[1]{>{\raggedright\arraybackslash}p{#1}}
\let\OldUnderscore\_
\renewcommand{\_}{\OldUnderscore\penalty0\hspace{0pt}}
\raggedbottom
\AtBeginEnvironment{table}{\singlespacing}
\AtBeginEnvironment{longtable}{\singlespacing}
\setlength{\LTpre}{8pt}
\setlength{\LTpost}{8pt}
\setlength{\textfloatsep}{10pt plus 2pt minus 2pt}
\setlength{\intextsep}{10pt plus 2pt minus 2pt}
\setlength{\floatsep}{8pt plus 2pt minus 2pt}
\renewcommand{\topfraction}{0.88}
\renewcommand{\bottomfraction}{0.88}
\renewcommand{\textfraction}{0.10}
\renewcommand{\floatpagefraction}{0.75}
\emergencystretch=3.5em
\tolerance=2000
\hbadness=10000
\makeatletter
\renewcommand*\l@figure{\@dottedtocline{1}{0em}{5.4em}}
\renewcommand*\l@table{\@dottedtocline{1}{0em}{5.0em}}
\makeatother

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
\clearpage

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
\chapter{THEORETICAL ANALYSIS AND LEAKAGE PREVENTION}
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
{\sloppy\printbibliography}
\phantomsection\addcontentsline{toc}{chapter}{REFERENCES}

\appendixpage
\appendix
\addappheadtotoc
\titleformat{\chapter}[hang]{\centering\bfseries}{APPENDIX \thechapter.\ }{0pt}{}[]
\titlespacing*{\chapter}{0pt}{-20pt}{20pt}

\chapter[PREREGISTERED LEDGER AND AUDIT]{PREREGISTERED TEST LEDGER AND REPRODUCIBILITY AUDIT}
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
\newacronym{CRAB}{CRAB}{Carbapenem Resistant \textit{Acinetobacter baumannii}}
\newacronym{CV}{CV}{Cross Validation}
\newacronym{EA}{EA}{Essential Agreement (within $\pm 1$ twofold dilution)}
\newacronym{ESM2}{ESM-2}{Evolutionary Scale Modeling 2 (Protein Language Model)}
\newacronym{ESS}{ESS}{Kish Effective Sample Size}
\newacronym{EUCAST}{EUCAST}{European Committee on Antimicrobial Susceptibility Testing}
\newacronym{FDA}{FDA}{U.S. Food and Drug Administration}
\newacronym{GBDT}{GBDT}{Gradient Boosted Decision Trees}
\newacronym{LL}{LL}{Censored Held Out Log Likelihood (nats)}
\newacronym{LOFO}{LOFO}{Leave One Family Out Evaluation}
\newacronym{ME}{ME}{Major Error (Susceptible isolate predicted as Resistant)}
\newacronym{MIC}{MIC}{Minimum Inhibitory Concentration (mg/L)}
\newacronym{MLP}{MLP}{Multi Layer Perceptron}
\newacronym{NDARO}{NDARO}{National Database of Antibiotic Resistant Organisms (NCBI)}
\newacronym{NLL}{NLL}{Negative Log Likelihood}
\newacronym{OOF}{OOF}{Out of Fold}
\newacronym{ORF}{ORF}{Open Reading Frame}
\newacronym{PLM}{PLM}{Protein Language Model}
\newacronym{QRDR}{QRDR}{Quinolone Resistance Determining Region (\textit{gyrA}, \textit{parC})}
\newacronym{RF}{RF}{Random Forest}
\newacronym{SARPLLM}{SARPLLM}{\textit{Salmonella} AMR Predictive Large Language Model (You et al., 2025)}
\newacronym{VME}{VME}{Very Major Error (Resistant isolate predicted as Susceptible)}
\newacronym{WGS}{WGS}{Whole Genome Sequencing}
\newacronym{WHO}{WHO}{World Health Organization}
"""
    (OUT / "glossary.tex").write_text(glossary_tex, encoding="utf-8")

    ref_bib = r"""@article{you2025sarpllm,
  author  = {You, Yujie and Tan, Kan and Jiang, Zekun and Zhang, Le},
  title   = {Developing a predictive platform for {Salmonella} antimicrobial resistance based on a large language model and quantum computing},
  journal = {Engineering},
  year    = {2025},
  volume  = {48},
  number  = {5},
  pages   = {174-184},
  doi     = {10.1016/j.eng.2025.01.013}
}
@article{murray2022global,
  author  = {Murray, Christopher J. L. and Ikuta, Kevin S. and Sharara, Fablina and others},
  title   = {Global burden of bacterial antimicrobial resistance in 2019: a systematic analysis},
  journal = {The Lancet},
  year    = {2022},
  volume  = {399},
  number  = {10325},
  pages   = {629-655},
  doi     = {10.1016/S0140-6736(21)02724-0}
}
@article{lin2023esm2,
  author  = {Lin, Zeming and Akin, Halil and Rao, Roshan and Hie, Brian and Zhu, Zhongkai and Lu, Wenting and Smetanin, Nikita and Verkuil, Robert and Kabeli, Ori and Shmueli, Yaniv and Dos Santos Costa, Allan and Fazel-Zarandi, Maryam and Sercu, Tom and Candido, Salvatore and Rives, Alexander},
  title   = {Evolutionary-scale prediction of atomic-level protein structure with a language model},
  journal = {Science},
  year    = {2023},
  volume  = {379},
  number  = {6637},
  pages   = {1123-1130},
  doi     = {10.1126/science.ade2574}
}
@article{nguyen2019using,
  author  = {Nguyen, Marcus and Long, S. Wesley and McDermott, Patrick F. and Olsen, Randall J. and Olson, Robert and Stevens, Rick L. and Tyson, Gregory H. and Zhao, Shaohua and Davis, James J.},
  title   = {Using machine learning to predict antimicrobial {MICs} and associated genomic features for nontyphoidal {Salmonella}},
  journal = {Journal of Clinical Microbiology},
  year    = {2019},
  volume  = {57},
  number  = {2},
  pages   = {e01260-18},
  doi     = {10.1128/JCM.01260-18}
}
@article{olson2023bvbrc,
  author  = {Olson, Robert D. and Assaf, Rida and Brettin, Thomas and Conrad, Neal and Cucinell, Clark and Davis, James J. and others},
  title   = {Introducing the {Bacterial and Viral Bioinformatics Resource Center (BV-BRC)}: a resource combining {PATRIC}, {IRD} and {ViPR}},
  journal = {Nucleic Acids Research},
  year    = {2023},
  volume  = {51},
  number  = {D1},
  pages   = {D678-D689},
  doi     = {10.1093/nar/gkac1003}
}
@article{feldgarden2021amrfinderplus,
  author  = {Feldgarden, Michael and Brover, Vyacheslav and Gonzalez-Escalona, Narjol and Frye, Jonathan G. and Haendiges, Julie and Haft, Daniel H. and Hoffmann, Maria and Pettengill, James B. and Prasad, Arjun B. and Tillman, Glenn E. and Tyson, Gregory H. and Klimke, William},
  title   = {{AMRFinderPlus} and the {Reference Gene Catalog} facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence},
  journal = {Scientific Reports},
  year    = {2021},
  volume  = {11},
  pages   = {12728},
  doi     = {10.1038/s41598-021-91456-0}
}
@article{earle2016identifying,
  author  = {Earle, Sarah G. and Wu, Chieh-Hsi and Charlesworth, Jane and Stoesser, Nicole and Gordon, N. Claire and Walker, Timothy M. and others},
  title   = {Identifying lineage effects when controlling for population structure improves power in bacterial association studies},
  journal = {Nature Microbiology},
  year    = {2016},
  volume  = {1},
  pages   = {16041}
}
@inproceedings{tibshirani2019conformal,
  author    = {Tibshirani, Ryan J. and Foygel Barber, Rina and Cand{\`e}s, Emmanuel J. and Ramdas, Aaditya},
  title     = {Conformal prediction under covariate shift},
  booktitle = {Advances in Neural Information Processing Systems (NeurIPS)},
  year      = {2019},
  volume    = {32},
  pages     = {2526-2536}
}
@article{angelopoulos2023conformal,
  author  = {Angelopoulos, Anastasios N. and Bates, Stephen},
  title   = {Conformal prediction: a gentle introduction},
  journal = {Foundations and Trends in Machine Learning},
  year    = {2023},
  volume  = {16},
  number  = {4},
  pages   = {494-591},
  doi     = {10.1561/2200000101}
}
@article{mccullagh1980regression,
  author  = {McCullagh, Peter},
  title   = {Regression models for ordinal data},
  journal = {Journal of the Royal Statistical Society: Series B (Methodological)},
  year    = {1980},
  volume  = {42},
  number  = {2},
  pages   = {109-127}
}
@article{hooper2015mechanisms,
  author  = {Hooper, David C. and Jacoby, George A.},
  title   = {Mechanisms of drug resistance: quinolone resistance},
  journal = {Annals of the New York Academy of Sciences},
  year    = {2015},
  volume  = {1354},
  number  = {1},
  pages   = {12-31}
}
@article{jacoby2009ampc,
  author  = {Jacoby, George A.},
  title   = {{AmpC} $\beta$-lactamases},
  journal = {Clinical Microbiology Reviews},
  year    = {2009},
  volume  = {22},
  number  = {1},
  pages   = {161-182},
  doi     = {10.1128/CMR.00036-08}
}
@article{pages2008porins,
  author  = {Pag{\`e}s, Jean-Marie and James, Chlo{\"e} E. and Winterhalter, Mathias},
  title   = {The porin and the permeating antibiotic: a selective diffusion barrier in {Gram}-negative bacteria},
  journal = {Nature Reviews Microbiology},
  year    = {2008},
  volume  = {6},
  number  = {12},
  pages   = {893-903},
  doi     = {10.1038/nrmicro1994}
}
@article{lister2009paeruginosa,
  author  = {Lister, Philip D. and Wolter, Daniel J. and Hanson, Nancy D.},
  title   = {Antibacterial-resistant \textit{Pseudomonas aeruginosa}: clinical impact and complex regulation of chromosomally encoded resistance mechanisms},
  journal = {Clinical Microbiology Reviews},
  year    = {2009},
  volume  = {22},
  number  = {4},
  pages   = {582-610},
  doi     = {10.1128/CMR.00040-09}
}
@article{kapoor2023leakage,
  author  = {Kapoor, Sayash and Narayanan, Arvind},
  title   = {Leakage and the reproducibility crisis in machine-learning-based science},
  journal = {Patterns},
  year    = {2023},
  volume  = {4},
  number  = {9},
  pages   = {100804},
  doi     = {10.1016/j.patter.2023.100804}
}
@article{walsh2021dome,
  author  = {Walsh, Ian and Fishman, Dmytro and Garcia-Gasulla, Dario and Titma, Tiina and Pollastri, Gianluca and Harrow, Jennifer and Psomopoulos, Fotis E. and Tosatto, Silvio C. E.},
  title   = {{DOME}: recommendations for supervised machine learning validation in biology},
  journal = {Nature Methods},
  year    = {2021},
  volume  = {18},
  number  = {10},
  pages   = {1122-1127},
  doi     = {10.1038/s41592-021-01205-4}
}
@article{collins2024tripodai,
  author  = {Collins, Gary S. and Moons, Karel G. M. and Dhiman, Paula and others},
  title   = {{TRIPOD+AI} statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods},
  journal = {BMJ},
  year    = {2024},
  volume  = {385},
  pages   = {e078378},
  doi     = {10.1136/bmj-2023-078378}
}
@article{byrd1995lbfgsb,
  author  = {Byrd, Richard H. and Lu, Peihuang and Nocedal, Jorge and Zhu, Ciyou},
  title   = {A limited memory algorithm for bound constrained optimization},
  journal = {SIAM Journal on Scientific Computing},
  year    = {1995},
  volume  = {16},
  number  = {5},
  pages   = {1190-1208},
  doi     = {10.1137/0916069}
}
@article{alcock2023card,
  author  = {Alcock, Brian P. and Huynh, William and Chalil, Romeo and Smith, Keaton W. and Raphenya, Amogelang R. and others},
  title   = {{CARD 2023}: expanded curation, support for machine learning, and resistome prediction at the {Comprehensive Antibiotic Resistance Database}},
  journal = {Nucleic Acids Research},
  year    = {2023},
  volume  = {51},
  number  = {D1},
  pages   = {D690-D699},
  doi     = {10.1093/nar/gkac920}
}
@article{bortolaia2020resfinder,
  author  = {Bortolaia, Valeria and Kaas, Rolf S. and Ruppe, Etienne and Roberts, Marilyn C. and Schwarz, Stefan and others},
  title   = {{ResFinder 4.0} for predictions of phenotypes from genotypes},
  journal = {Journal of Antimicrobial Chemotherapy},
  year    = {2020},
  volume  = {75},
  number  = {12},
  pages   = {3491-3500},
  doi     = {10.1093/jac/dkaa345}
}
@article{drouin2019interpretable,
  author  = {Drouin, Alexandre and Letarte, Ga{\"e}l and Raymond, Fr{\'e}d{\'e}ric and Marchand, Mario and Corbeil, Jacques and Laviolette, Fran{\c{c}}ois},
  title   = {Interpretable genotype-to-phenotype classifiers with performance guarantees},
  journal = {Scientific Reports},
  year    = {2019},
  volume  = {9},
  pages   = {4071},
  doi     = {10.1038/s41598-019-40561-2}
}
@article{moradigaravand2018prediction,
  author  = {Moradigaravand, Danesh and Palm, Martin and Farewell, Anne and Mustonen, Ville and Warringer, Jonas and Parts, Leopold},
  title   = {Prediction of antibiotic resistance in \textit{Escherichia coli} from large-scale pan-genome data},
  journal = {PLOS Computational Biology},
  year    = {2018},
  volume  = {14},
  number  = {12},
  pages   = {e1006258},
  doi     = {10.1371/journal.pcbi.1006258}
}
@article{hicks2019evaluation,
  author  = {Hicks, Allison L. and Wheeler, Nicole and S{\'a}nchez-Bus{\'o}, Leonor and Rakeman, Jennifer L. and Harris, Simon R. and Grad, Yonatan H.},
  title   = {Evaluation of parameters affecting performance and reliability of machine learning-based antibiotic susceptibility testing from whole genome sequencing data},
  journal = {PLOS Computational Biology},
  year    = {2019},
  volume  = {15},
  number  = {9},
  pages   = {e1007349},
  doi     = {10.1371/journal.pcbi.1007349}
}
"""
    (OUT / "reference.bib").write_text(ref_bib, encoding="utf-8")

    ack_tex = r"""\documentclass[../main.tex]{subfiles}
\begin{document}
\begin{center}
\Large{\textbf{ACKNOWLEDGMENT}}
\end{center}
\vspace{1.0cm}

I would like to express my sincere thanks to my supervisor, Dr.\ Nguyen Hong Quang from the Department of Computer Engineering, School of Information and Communications Technology (SoICT), Hanoi University of Science and Technology (HUST). His guidance, detailed feedback, and constant encouragement helped me stay focused throughout Graduation Research II. In particular, his emphasis on preventing data leakage, checking tensor shapes carefully, and verifying every experimental claim shaped the entire methodology and testing pipeline in this report.

I am also grateful to the lecturers in the Global ICT program at SoICT, HUST for teaching the fundamentals of machine learning, statistics, and software engineering that made this project possible. In addition, I thank the maintainers of the open scientific databases and models used in this work: the Bacterial and Viral Bioinformatics Resource Center (BV-BRC) for public broth dilution susceptibility data, the National Center for Biotechnology Information (NCBI) for RefSeq and NDARO protein annotations, and Meta AI for releasing the open source ESM-2 protein language models.

Finally, I thank my family and friends for their steady support during my studies and while I prepared this thesis.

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

Predicting antibiotic susceptibility directly from bacterial genome sequences can help hospitals choose effective treatments much faster than standard culture tests. However, many existing machine learning pipelines are built for narrow settings. For example, the baseline study by You et al.\ (\textit{Engineering}, 2025) trained a large language model on 1,167 isolates of a single \textit{Salmonella} serovar to predict only binary Susceptible or Resistant labels. When such pipelines move to real hospitals, they run into five main problems. First, binary labels lose the quantitative Minimum Inhibitory Concentration (\gls{MIC}) scale and ignore censored laboratory measurements. Second, manual gene to drug tables fail when a new resistance gene family appears. Third, protein similarity models confuse harmless native chromosomal genes (such as \texttt{blaEC} in \textit{E.\ coli}) with dangerous plasmid genes. Fourth, different hospitals use commercial test cards with different concentration ranges, which causes standard ordinal models to collapse across continents. Fifth, population shifts across bacterial lineages, species, and years break prediction coverage.

To solve these five problems in a clear and reproducible way, this project develops and evaluates \texttt{UniMIC-ESM2} across ten consecutive preregistered experimental rounds (from \texttt{HAV} to \texttt{HBE}). In total, 96 prospective hypotheses were locked before running code, with 64 passed and 32 failed compared to 23.55 expected misses. The system combines five core modules and one optional extension: (1) a frozen \texttt{ESM-2 150M} protein homology graph with degree normalized max pooling that uses no manual gene to drug catalog; (2) an unsupervised core and accessory decoupling filter (\texttt{SelfCoreDecouple}) that needs zero target labels; (3) an empirical Bayes transfer module (\texttt{AdaptiveTransfer}) tuned with nested 3 fold cross validation; (4) a source free spacing prior (\texttt{SelfTau}) for censored ordinal cutpoints; (5) prognostic weighted conformal calibration with a Kish effective sample size floor (\texttt{w\_prog\_ess}); and (6) an optional eight feature unsupervised chromosomal \gls{QRDR} and porin extension.

We tested \texttt{UniMIC-ESM2} blindly on 26,780 external laboratory broth dilution MIC records covering 4,503 deduplicated genomes, five bacterial genera, three bacterial orders (\textit{Enterobacterales}, \textit{Moraxellales}, and \textit{Pseudomonadales}), and 669 RefSeq proteins. On 10 unseen \textit{Salmonella} serovars, the model reaches 2.12\% Very Major Error (46 misses out of 2,172 resistant cases, or 97.88\% resistant sensitivity while clearing 83.05\% of susceptible cases), 0.9847 AUROC, 91.51\% conformal coverage, and $-0.9606$ nats log likelihood. It reduces Very Major Error by 20 to 23 times compared to unweighted tree models, outperforms all five fair machine learning baselines on log likelihood ($p = 2.94\times 10^{-8}$ to $0.0213$), and transfers 4 out of 5 held out resistance gene families where baseline models score 0 out of 5. Across four target genera and three bacterial orders, \texttt{SelfCoreDecouple} reaches 225 out of 225 (100.0\%) core precision with zero carbapenemase false positives. Across four real continental shifts, \texttt{SelfTau} lifts mean log likelihood from $-2.289$ to $-1.355$ nats (gaining $+11.85$ nats on nalidixic acid), and \texttt{w\_prog\_ess} restores coverage from 76.48\% to 90.50\%. Adding the eight \gls{QRDR} and porin features adds $+0.404$ nats on future \textit{E.\ coli} isolates from 2013 to 2022 and reaches 0.00\% ciprofloxacin Very Major Error. Every number in this report is checked automatically by a single CPU script (\texttt{soat\_ban\_thao\_3.py}, 104 out of 104 exact matches) in about 20 seconds.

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

In recent years, \gls{AMR} has become one of the most urgent problems in clinical medicine. A global study published in \textit{The Lancet} estimated that drug resistant bacterial infections directly caused 1.27 million deaths and were associated with 4.95 million deaths in a single year \cite{murray2022global}. Among Gram negative bacteria, enteric species in the order \textit{Enterobacterales} (\textit{Salmonella enterica}, \textit{Escherichia coli}, and \textit{Klebsiella pneumoniae}) and hospital pathogens in the orders \textit{Moraxellales} (\textit{Acinetobacter baumannii}) and \textit{Pseudomonadales} (\textit{Pseudomonas aeruginosa}) account for a large share of severe infections. All of these organisms appear in the highest priority tiers of the \gls{WHO} Bacterial Priority Pathogens List and drive the majority of global \gls{AMR} mortality \cite{murray2022global}.

To choose the right antibiotic for a patient, hospital laboratories perform \gls{AST}. The standard laboratory reference method is broth microdilution. In this test, bacteria grow in tubes or wells containing twofold serial dilutions of an antibiotic, such as $0.25, 0.5, 1, 2, 4, 8, 16, 32,$ and $64$ mg/L. The lowest concentration that stops visible bacterial growth is recorded as the \gls{MIC}. Clinicians then compare this \gls{MIC} against standard clinical breakpoints from \gls{CLSI} M100 or \gls{EUCAST} to label the isolate as Susceptible (S), Intermediate (I), or Resistant (R). Although culture based \gls{AST} is accurate, it usually takes 24 to 72 hours after sample collection. While waiting for laboratory results, doctors often have to guess a broad spectrum antibiotic, which can fail if the bacterium is resistant or promote further resistance if the drug is unnecessarily strong.

\gls{WGS} offers a faster alternative. By reading the complete DNA sequence of an isolate in a few hours, computational models can predict its \gls{MIC} directly from its genes and protein sequences \cite{nguyen2019using}. Formally, the computational task studied in this project is defined below.

\begin{definition}[Censored Quantitative MIC Prediction with Uncertainty]
Given the assembled genome $G_i$ of bacterial isolate $i$ and an antibiotic $d$ measured on an ordered twofold dilution ladder $\mathcal{M}_d = \{m_0 < m_1 < \dots < m_{K_d-1}\}$ in $\log_2$ mg/L units, the model outputs three linked quantities:
\begin{enumerate}[leftmargin=22pt]
    \item A calibrated probability distribution $\hat{P}_{i,d} = (\hat{p}_{i,d,0}, \dots, \hat{p}_{i,d,K_d-1}) \in \Delta^{K_d-1}$ over all $K_d$ dilution bins, trained cleanly on a mixture of exact ($=$), left censored ($\leq$), and right censored ($>$) laboratory observations;
    \item A distribution free two sided conformal prediction interval $\mathcal{C}_{1-\alpha}(G_i, d) \subseteq \mathcal{M}_d$ that targets marginal coverage $\mathbb{P}(Y_{i,d} \in \mathcal{C}_{1-\alpha}(G_i, d)) \geq 1 - \alpha$ (at $1 - \alpha = 0.90$) even when the test population shifts; and
    \item A conservative one sided upper bound $U_{i,d} \in \mathcal{M}_d$ that allows confident susceptible calls ($U_{i,d} \leq S_{\max,d}$) while keeping \gls{VME} (predicting a truly resistant isolate as susceptible) low.
\end{enumerate}
\end{definition}

In real clinical care, not all prediction mistakes carry the same cost. A \gls{VME} is the most dangerous error because the patient may receive an antibiotic that does not kill the infection. For standalone phenotypic \gls{AST} devices, \gls{FDA} Class II guidelines specify $\text{VME} \leq 1.5\%$ and Essential Agreement $\text{EA} \geq 90\%$ \cite{hicks2019evaluation}. On the other hand, a \gls{ME} (predicting a susceptible isolate as resistant) pushes clinicians toward expensive last resort drugs. Because no genomic model is perfect on every strain, a safe prediction system should output uncertainty bounds. That way, clear susceptible cases can be flagged quickly, while uncertain cases near the breakpoint are automatically sent to standard laboratory culture testing.

\section{Research Questions and Hypotheses}
\label{sec:ch1_rq}

To keep the investigation structured and easy to follow, this project focuses on five concrete research questions and matching hypotheses.

\noindent\textbf{RQ1:} Can a frozen protein language model replace manual gene to drug lookup tables while generalizing to unseen resistance gene families?\\
\textit{H1:} A homology graph built from frozen \texttt{ESM-2 150M} embeddings with max pooling can match or beat manual catalogs on unseen \textit{Salmonella} serovars and transfer across held out gene families where discrete features and 3-mer baselines fail.

\noindent\textbf{RQ2:} Why does protein similarity transfer fail when moving from \textit{Salmonella} to another species like \textit{E.\ coli}, and can it be fixed without target labels?\\
\textit{H2:} Harmless native chromosomal genes (such as \texttt{blaEC} in \textit{E.\ coli}) closely resemble plasmid resistance genes in embedding space. Clustering near identical proteins ($\cos \geq 0.97$) that appear in at least 80\% of unlabeled target genomes isolates native core genes and stops false transfer without touching any \gls{MIC} labels.

\noindent\textbf{RQ3:} How should a model adapt to new hospitals or species when some drugs share resistance genes and other drugs rely on completely new mechanisms?\\
\textit{H3:} Selecting the transfer prior strength through nested 3 fold cross validation inside the training split (\texttt{AdaptiveTransfer}) keeps helpful prior knowledge on shared drugs while turning off the prior automatically when mechanisms diverge.

\noindent\textbf{RQ4:} Why do ordinal \gls{MIC} models lose accuracy and conformal coverage across continents, and how can this be prevented without target labels?\\
\textit{H4:} Different commercial test panels censor different concentration ranges, which collapses unobserved ordinal cutpoints. Adding a simple source free spacing prior (\texttt{SelfTau}) fixes cutpoint collapse, and prognostic weighted conformal calibration with a Kish effective sample size floor (\texttt{w\_prog\_ess}) restores 90\% coverage under shift.

\noindent\textbf{RQ5:} Does the framework scale beyond \textit{Enterobacterales} to distant bacterial orders and chromosomal point mutations over time?\\
\textit{H5:} Appending eight unsupervised \gls{QRDR} and porin features improves fluoroquinolone and temporal accuracy without modifying the core model, and the full pipeline maintains strong log likelihood and coverage on \textit{Acinetobacter baumannii} (Order 2) and \textit{Pseudomonas aeruginosa} (Order 3).

\section{Critical Analysis of the Baseline Paper (You et al., 2025)}
\label{sec:ch1_baseline}

This study starts from a recent published benchmark: the \gls{SARPLLM} platform by You, Tan, Jiang, and Zhang in \textit{Engineering} (2025, Vol.\ 48, pp.\ 174 to 184) \cite{you2025sarpllm}. You et al.\ combined Chi square ($\chi^2$) and Conditional Mutual Information Maximization (CMIM) feature selection, quantum inspired synthetic oversampling (QSMOTEN), and LoRA fine tuning of the Qwen2 large language model to predict binary resistance labels across five antibiotics in \textit{Salmonella}. While their work showed that language models can process tabular genomic inputs, deploying such a pipeline in real hospitals exposes five clear limitations:

\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Binary labels only and no uncertainty bounds:} By collapsing every test into binary Resistant or Susceptible labels, \gls{SARPLLM} throws away quantitative \gls{MIC} concentrations and cannot learn properly from censored laboratory values ($\leq c$ or $> c$), which make up as much as 91\% of records in hospital datasets like \textit{A.\ baumannii}. It also provides no calibrated uncertainty set to control \gls{VME}.
    \item \textbf{Single serovar scope and feature selection leakage risk:} You et al.\ evaluated 1,167 genomes from one closely related serovar (\textit{Salmonella} Typhimurium) using random splits after global $\chi^2$ and CMIM selection. In bacterial genomics, sibling isolates from the same outbreak share nearly identical backgrounds, so random splits often overestimate real accuracy on unseen lineages \cite{earle2016identifying, kapoor2023leakage}.
    \item \textbf{No transfer to unseen resistance gene families:} Representing genes as plain text tokens or relying on curated gene to drug tables like ResFinder \cite{bortolaia2020resfinder} and CARD \cite{alcock2023card} means the model cannot recognize a newly emerged enzyme family (for example, \texttt{cmlA} instead of \texttt{floR}, or \texttt{blaFOX} instead of \texttt{blaCMY}).
    \item \textbf{No cross species, cross order, or cross continent testing:} Real clinical networks deal with multiple genera and orders (\textit{E.\ coli}, \textit{K.\ pneumoniae}, \textit{A.\ baumannii}, and \textit{P.\ aeruginosa}), native chromosomal genes, hospital carbapenemases, and different commercial test cards (such as Vitek versus Sensititre) across regions.
    \item \textbf{High GPU cost and lack of preregistered auditing:} Fine tuning a multi billion parameter LLM with LoRA requires dedicated GPUs, offers limited biological transparency, and was not evaluated with locked preregistered hypotheses or an automated audit script.
\end{enumerate}

\section{Preregistered Ten Round Research Workflow}
\label{sec:ch1_objectives}

To avoid cherry picking results or overfitting hyperparameters after seeing test scores, all experiments in this project followed a strict preregistered workflow across ten consecutive rounds (from \texttt{HAV} to \texttt{HBE}). Before running any code in a round, we wrote and locked a \texttt{PREREGISTRATION\_*.md} file stating the exact hypotheses, automated gradient checks (\texttt{G0a} and \texttt{G0b}), prior confidence probabilities, and pass or fail thresholds.

Across all ten rounds, 96 falsifiable predictions were scored prospectively. Out of those 96 tests, 64 passed and 32 failed, compared to an expected miss count of 23.55 calculated from our prior probabilities. Rather than hiding failed tests, every failure revealed a concrete technical issue that guided the next round:
\begin{itemize}[leftmargin=20pt]
    \item Round \texttt{HAV} showed that a frozen \texttt{ESM-2} homology graph transfers 4 out of 5 unseen resistance families (versus 0 out of 5 for 3-mer and discrete baselines), whereas residue level cross attention was unstable across random seeds on \texttt{blaCMY-2}.
    \item Round \texttt{HAW} introduced prognostic weighted conformal calibration with a Kish \gls{ESS} floor (\texttt{w\_prog\_ess}) and scaled the frozen encoder to \texttt{ESM-2 150M}.
    \item Round \texttt{HAX} tested blind transfer to \textit{E.\ coli} and \textit{K.\ pneumoniae} and discovered that native chromosomal \texttt{blaEC} in \textit{E.\ coli} collided with plasmid \texttt{blaCMY-2}.
    \item Rounds \texttt{HAY} and \texttt{HAZ} solved this collision with source free unsupervised \texttt{SelfCoreDecouple} and solved negative transfer on \textit{K.\ pneumoniae} with nested cross validated \texttt{AdaptiveTransfer}.
    \item Rounds \texttt{HBA} and \texttt{HBB} diagnosed cutpoint collapse on narrow commercial test cards across four continents and proved that source free \texttt{SelfTau} beats both \texttt{NoTau} and \textit{Salmonella} anchored \texttt{SalTau}, verified directly with a synthetic Vitek censoring test.
    \item Rounds \texttt{HBC} and \texttt{HBD} validated transfer to \textit{A.\ baumannii}, temporal splits from 2001 to 2022, fair unweighted machine learning baselines (\texttt{class\_weight=None} and \texttt{GBDT\_on\_ESM2\_HomGraph}), and wide flat hyperparameter plateaus.
    \item Round \texttt{HBE} added the optional eight feature unsupervised \gls{QRDR} and porin extension, expanded \textit{A.\ baumannii} \gls{CRAB} to 6 drugs (828 exact MICs), and added a third bacterial order (\textit{Pseudomonas aeruginosa}, 1,490 exact MICs).
\end{itemize}

\section{Summary of Core Contributions}
\label{sec:ch1_contrib}

Overall, this project delivers six verified improvements over You et al.\ (2025) \cite{you2025sarpllm} and prior genomic \gls{MIC} pipelines:

\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Catalog free \texttt{ESM-2 150M} Homology Graph:} Replaces manual gene to drug lookup tables with a frozen \texttt{ESM-2 150M} ($d=640$) centered cosine graph ($\tau_{\text{hom}}=0.85$) and degree normalized max pooling. On 10 unseen \textit{Salmonella} serovars, it achieves 2.12\% \gls{VME} (46 out of 2,172 misses), 0.9847 AUROC, 91.51\% coverage, and $-0.9606$ nats \gls{LL}, while transferring 4 out of 5 held out gene families (\texttt{LOFO}).
    \item \textbf{Unsupervised \texttt{SelfCoreDecouple}:} Separates native chromosomal core genes from acquired accessory genes using zero labels and zero source species rules. It reaches 225 out of 225 (100.0\%) core precision across four target genera and three bacterial orders with zero carbapenemase false positives, improving zero shot \textit{E.\ coli} cefoxitin calls 15 times (from 5.2\% to 77.5\%) and amoxicillin/clavulanate calls 195 times (from 0.3\% to 50.8\%).
    \item \textbf{\texttt{AdaptiveTransfer} and \texttt{SelfTau}:} Prevents negative transfer using nested 3 fold \gls{CV} inside training splits (turning off the \textit{Salmonella} prior 90\% of the time on \textit{K.\ pneumoniae} cefoxitin so the model learns \texttt{blaKPC}, \texttt{blaNDM-1}, and \texttt{blaOXA-48}) and fixes narrow panel cutpoint collapse across four continents (from $-2.289$ to $-1.355$ nats, including $+11.85$ nats on EU to NA nalidixic acid and 6 out of 6 wins in the Vitek causal test).
    \item \textbf{Prognostic Weighted Conformal Calibration (\texttt{w\_prog\_ess}):} Restores collapsed unweighted conformal coverage across four continents from 76.48\% to 90.50\% (nalidixic acid from 16.3\% to 99.9\%) without using any target labels and without high dimensional weight collapse.
    \item \textbf{Chromosomal \gls{QRDR} and Porin Extension plus Multi Order Validation:} Tested blindly on 26,780 external laboratory broth dilution MICs (4,503 genomes, 5 genera, 3 bacterial orders, 669 RefSeq proteins). The model ranks first in held out \gls{LL} on both 6 drug \gls{CRAB} \textit{A.\ baumannii} ($-0.9061$, 89.86\% coverage, 0.9045 carbapenem AUROC) and 3rd order \textit{P.\ aeruginosa} ($-1.4327$, 91.12\% coverage, 30 out of 30 wins against \texttt{GBDT\_Fair} at $p=1.86\times 10^{-9}$). The eight unsupervised \gls{QRDR} and porin features add $+0.404$ nats on future \textit{E.\ coli} isolates from 2013 to 2022 and achieve 0.00\% ciprofloxacin \gls{VME}.
    \item \textbf{Leakage Free CPU Pipeline and Automated Audit:} Every split, analytical gradient check ($<10^{-6}$), sensitivity plateau, and table value is verified in about 20 seconds on a laptop CPU by \texttt{code/gr1\_mic/soat\_ban\_thao\_3.py} (104 out of 104 exact matches), with full code and logs published at \url{https://github.com/bennyy117/adaptive_salmonella}.
\end{enumerate}

\section{Organization of the Report}
\label{sec:ch1_org}

The rest of this report is organized as follows. Chapter~\ref{ch:lit} reviews bacterial resistance biology, previous genomic \gls{AST} methods, protein language models, censored ordinal regression, weighted conformal prediction, and data leakage risks. Chapter~\ref{ch:method} presents the seven block \texttt{UniMIC-ESM2} architecture, dataset structure, vector and matrix dimensions, mathematical definitions, and a step by step numerical example. Chapter~\ref{ch:theory} explains the theoretical properties, including exact analytical gradients, cutpoint collapse proofs, weighted conformal guarantees, Kish \gls{ESS} bisection invariance, and a seven layer leakage audit. Chapter~\ref{ch:results} describes the Python implementation, real L-BFGS-B training curves, hyperparameter plateaus, experimental results across all benchmarks, and honest negative findings. Chapter~\ref{ch:concl} summarizes conclusions, clinical deployment guidelines, and future work. Appendix~\ref{app:ledger} lists the full 96 test preregistration ledger and reproduction command.

\end{document}
"""
    (CH / "1_Introduction.tex").write_text(ch1, encoding="utf-8")

    ch2 = r"""\documentclass[../main.tex]{subfiles}
\begin{document}

\section{Biological Mechanisms of Resistance in Gram Negative Bacteria}
\label{sec:ch2_bio}

Building an effective genomic \gls{MIC} predictor starts with understanding how bacteria become resistant to antibiotics. Across the five Gram negative genera studied in this project (\textit{S.\ enterica}, \textit{E.\ coli}, \textit{K.\ pneumoniae}, \textit{A.\ baumannii}, and \textit{P.\ aeruginosa}), resistance arises from four main biological mechanisms. Each mechanism behaves differently when a model moves from one bacterial species to another:

\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Acquired mobile resistance genes (plasmid resistome):} Many multidrug resistant infections are driven by enzymes and efflux pumps carried on mobile plasmids or transposons. Common examples include AmpC and extended spectrum beta lactamases (\texttt{blaCMY-2}, \texttt{blaCTX-M}, \texttt{blaTEM}), carbapenemases (\texttt{blaKPC}, \texttt{blaNDM-1}, \texttt{blaOXA-48}, \texttt{blaOXA-23}), aminoglycoside modifying enzymes (\texttt{aac(3)-IV}, \texttt{aph(3')-Ia}, \texttt{aadA}), phenicol exporters (\texttt{floR}, \texttt{cmlA}), tetracycline pumps (\texttt{tet(A)}, \texttt{tet(B)}), and sulfonamide genes (\texttt{sul1}, \texttt{sul2}). Because plasmids jump across bacterial species and even orders, protein sequence similarity allows a model to recognize both known alleles and newly diverged relatives.
    \item \textbf{Native chromosomal core genes:} Almost every Gram negative species carries built in chromosomal beta lactamase or efflux genes present in 90\% to 99\% of isolates, even when the bacterium is fully susceptible to treatment \cite{jacoby2009ampc}. Important examples include \texttt{blaEC} in \textit{E.\ coli} (found in 95.5\% of isolates and sharing 94\% to 96\% \texttt{ESM-2} cosine similarity with plasmid \texttt{blaCMY-2}), \texttt{blaSHV}, \texttt{blaOKP}, \texttt{blaLEN}, and \texttt{oqxAB} in \textit{K.\ pneumoniae}, \texttt{blaADC} and \texttt{blaOXA-51} in \textit{A.\ baumannii}, and \texttt{blaPDC} and \texttt{blaOXA-50} in \textit{P.\ aeruginosa}. Normally these genes stay quiet unless activated by a promoter change, so naive protein similarity transfer mistakes them for active plasmid resistance genes.
    \item \textbf{Chromosomal point mutations (\gls{QRDR}):} High level resistance to fluoroquinolones like ciprofloxacin and nalidixic acid often comes from single amino acid changes inside the Quinolone Resistance Determining Region (\gls{QRDR}) of DNA gyrase (\textit{gyrA}, positions S83 and D87) and topoisomerase IV (\textit{parC}, positions S80 and E84) \cite{hooper2015mechanisms}. Since one residue change affects less than 0.2\% of an 875 residue protein, whole protein mean embeddings barely move. Extracting explicit \gls{QRDR} features is therefore essential for quinolones.
    \item \textbf{Outer membrane porin loss and non coding regulation:} Losing or truncating outer membrane channels such as \texttt{OmpF}/\texttt{OmpK35} and \texttt{OmpC}/\texttt{OmpK36} in \textit{Enterobacterales}, or \texttt{OprD} in \textit{P.\ aeruginosa}, blocks beta lactams and carbapenems from entering the cell \cite{pages2008porins}. In \textit{P.\ aeruginosa}, complex promoter and regulator changes controlling chromosomal \texttt{AmpC} and efflux pumps (\texttt{MexAB-OprM}, \texttt{MexXY}) also play a large role \cite{lister2009paeruginosa}, which naturally creates a predictability ceiling for coding sequence models alone.
\end{enumerate}

This four part biological picture directly explains our architecture design: \texttt{SelfCoreDecouple} handles native core genes, the \gls{QRDR} and porin branch handles point mutations and channel loss, and our evaluation explicitly acknowledges non coding biological ceilings.

\section{Prior Approaches to Genomic Susceptibility Prediction}
\label{sec:ch2_ast_review}

Computational methods for predicting \gls{AST} from \gls{WGS} data have developed through four main stages, compared in Table~\ref{tab:lit_comparison}.

\begin{table}[!htbp]
\centering
\caption{Comparison of major genomic \gls{AST} modeling approaches and \texttt{UniMIC-ESM2}.}
\label{tab:lit_comparison}
\footnotesize
\setlength{\tabcolsep}{2.8pt}
\begin{tabular}{@{}L{2.3cm}L{3.2cm}L{1.95cm}L{1.95cm}L{2.35cm}L{2.15cm}@{}}
\toprule
\textbf{Approach / Study} & \textbf{Input Features} & \textbf{Output Target} & \textbf{Unseen Gene Transfer} & \textbf{Uncertainty / Shift Control} & \textbf{Main Limitation} \\
\midrule
Rule Catalogs (ResFinder 4.0 \cite{bortolaia2020resfinder}, CARD \cite{alcock2023card}) & Curated gene to drug tables & Binary S/R rules & Fails on novel families & None & Manual curation delay; ignores MIC ladder \\
\addlinespace
$k$-mer / Tree Models (Nguyen et al.\ \cite{nguyen2019using}, Drouin et al.\ \cite{drouin2019interpretable}) & DNA $k$-mers or gene matrix + XGBoost/RF & Point MIC or binary S/R & 0/5 unseen families (\texttt{LOFO}) & Point prediction only & Lineage bias; high VME if unweighted \\
\addlinespace
Pan Genome ML (Moradigaravand et al.\ \cite{moradigaravand2018prediction}, Hicks et al.\ \cite{hicks2019evaluation}) & Accessory genes + population structure & Binary S/R & Limited to seen clusters & Rarely calibrated under shift & Fragile under new hospitals or rare classes \\
\addlinespace
LLM + QSMOTEN (\gls{SARPLLM}, You et al.\ 2025 \cite{you2025sarpllm}) & $\chi^2$+CMIM genes + QSMOTEN + Qwen2/LoRA & Binary S/R (5 drugs, 1 serovar) & Not tested & None & Heavy GPU cost; selection leakage risk; no MIC \\
\addlinespace
\textbf{\texttt{UniMIC-ESM2} (This Study)} & \textbf{Frozen \texttt{ESM-2 150M} HomGraph + \texttt{SelfCoreDecouple} + \texttt{QRDR/Porin}} & \textbf{Censored MIC distribution + 90\% Conformal set + Safe Upper Bound} & \textbf{4/5 unseen families; 0.920 cross order AUROC} & \textbf{\texttt{SelfTau} + \texttt{w\_prog\_ess} (90.5\% 4 continent cov)} & \textbf{Non CDS promoter\slash efflux ceiling (clearly bounded)} \\
\bottomrule
\end{tabular}
\end{table}

\subsection{Rule Based Catalogs}
Tools such as \texttt{AMRFinderPlus} \cite{feldgarden2021amrfinderplus}, \texttt{ResFinder 4.0} \cite{bortolaia2020resfinder}, and \texttt{CARD} \cite{alcock2023card} achieve high specificity by matching known resistance genes against expert curated databases. However, rule catalogs have two clear weaknesses. First, they produce binary rules that ignore quantitative \gls{MIC} levels. Second, experts must manually update the rules whenever new resistance gene families appear. In \texttt{UniMIC-ESM2}, we draw a clear line between automated protein extraction (listing which RefSeq proteins exist in a genome) and manual gene to drug lookup tables (which tell the model which gene causes resistance to which drug). Our method removes 100\% of manual gene to drug tables.

\subsection{Machine Learning on $k$-mers and Accessory Genomes}
Nguyen et al.\ \cite{nguyen2019using} showed that XGBoost trained on 10-mer DNA counts from 5,278 \textit{Salmonella} genomes can predict \gls{MIC} within $\pm 1$ twofold dilution. Later studies by Moradigaravand et al.\ \cite{moradigaravand2018prediction}, Drouin et al.\ \cite{drouin2019interpretable}, and Hicks et al.\ \cite{hicks2019evaluation} confirmed that accessory genes carry strong resistance signals, while also uncovering three practical issues:
\begin{itemize}[leftmargin=20pt]
    \item Treating censored lab results ($\leq 0.25$ or $> 32$ mg/L) as exact numbers introduces bias whenever hospitals use different test cards.
    \item Standard binary tree ensembles (\gls{GBDT}, Random Forest, and \gls{MLP}) face a tough tradeoff between calibration and safety. Using \texttt{class\_weight=\allowbreak"balanced"} distorts probabilities and harms log likelihood, while leaving weights off (\texttt{class\_weight=\allowbreak None}) leads to 41.7\% to 49.4\% \gls{VME} on imbalanced cohorts.
    \item Discrete gene indicators and DNA $k$-mers cannot connect a new resistance family to a known one, resulting in 0 out of 5 unseen family transfers in \texttt{LOFO} tests.
\end{itemize}

\subsection{Large Language Model Benchmark (You et al., 2025)}
In 2025, You et al.\ \cite{you2025sarpllm} published \gls{SARPLLM} in \textit{Engineering}, formatting gene tables from 1,167 \textit{Salmonella} Typhimurium genomes as text prompts for LoRA fine tuning of Qwen2, combined with $\chi^2$ and CMIM filtering and QSMOTEN oversampling. Although this work explored LLM prompts for tabular biology, general text LLMs do not encode 3D protein evolution, cannot naturally optimize censored ordinal likelihoods, require heavy GPU training, and were only validated on random splits of one serovar.

\section{Protein Language Models and Embedding Geometry}
\label{sec:ch2_plm}

Protein Language Models (\gls{PLM}s) trained on millions of natural protein sequences (UniRef50) learn rich numerical vectors that reflect protein folds, active sites, and biochemical families without needing manual labels. Meta AI's \texttt{ESM-2} family \cite{lin2023esm2} includes models of 8M parameters ($d=320$), 35M ($d=480$), and 150M parameters (30 layers, $d=640$, \texttt{facebook\slash esm2\_t30\_150M\_UR50D}). Because \texttt{ESM-2} uses Rotary Position Embeddings (RoPE), it processes bacterial proteins of arbitrary length cleanly.

A known property of pretrained transformer vectors is anisotropy: raw embeddings point in a narrow cone, making unrelated proteins look artificially similar under plain cosine similarity. Subtracting the training set mean vector $\boldsymbol{\mu}_{\text{tr}}$ before $\ell_2$ normalization (centered cosine similarity) fixes this geometry. After centering, true homologous resistance enzymes cleanly score $\cos \geq 0.85$, while shuffled amino acid controls fall below 0.35 (99.5th percentile). Pretrained chemical language models such as \texttt{ChemBERTa-2} can also supply SMILES vectors ($d=384$) for antibiotics in exploratory cross attention studies and future drug transfer.

\section{Censored Ordinal Regression and Weighted Conformal Prediction}
\label{sec:ch2_stats}

\subsection{Cumulative Logit Models for Censored MIC Ladders}
Because \gls{MIC} values lie on an ordered discrete grid $\mathcal{M}_d = \{0, 1, \dots, K-1\}$ (representing $\log_2$ twofold dilutions) and laboratory readouts include exact ($=$), left censored ($\leq$), and right censored ($>$) records, the proportional odds cumulative logit model of McCullagh \cite{mccullagh1980regression} fits the problem naturally:
\begin{equation}
\label{eq:ch2_cumlogit}
\mathbb{P}(Y_i \leq k \mid \mathbf{x}_i) = \sigma(\tau_k - \eta_i), \qquad \tau_0 < \tau_1 < \dots < \tau_{K-2},
\end{equation}
where $\sigma(z) = (1 + e^{-z})^{-1}$ is the logistic sigmoid and $\eta_i = \mathbf{x}_i^\top \boldsymbol{\beta}$ is the linear score. Using smooth softplus increments keeps the cutpoints $\boldsymbol{\tau}$ strictly ordered while letting us keep every censored sample during training. However, when a hospital card leaves some dilution bins unobserved, standard maximum likelihood collapses those cutpoint gaps to zero. Our \texttt{SelfTau} penalty in Chapter~\ref{ch:method} directly fixes this issue.

\subsection{Conformal Prediction Under Covariate Shift}
Conformal prediction \cite{angelopoulos2023conformal} wraps any statistical predictor to produce prediction sets with finite sample coverage $\geq 1 - \alpha$ under exchangeability, without assuming Gaussian errors. In hospital deployment across serovars or continents, exchangeability fails because of covariate shift: $P_{\text{test}}(X) \neq P_{\text{cal}}(X)$ while $P(Y \mid X)$ stays similar. Tibshirani et al.\ \cite{tibshirani2019conformal} showed that weighting each calibration score by the density ratio $w(x) = dP_{\text{test}}(x) / dP_{\text{cal}}(x)$ restores exact coverage.

In high dimensional genomic data ($P > 100$ genes), direct density ratios often become extreme, giving almost all weight to a few isolates and shrinking the Kish Effective Sample Size:
\begin{equation}
\label{eq:ch2_kish}
\text{ESS}(\mathbf{w}) = \frac{\left(\sum_{i=1}^{n_{\text{cal}}} w_i\right)^2}{\sum_{i=1}^{n_{\text{cal}}} w_i^2}
\end{equation}
toward 1, which causes noisy or infinite intervals. Our \texttt{w\_prog\_ess} method avoids this collapse by estimating weights in a compact $(K+1)$ dimensional prognostic space $\boldsymbol{\phi}(x) = [\eta(x), \hat{P}(x)]$ and using unsupervised bisection tempering $w_i^\beta$ to enforce $\text{ESS}(\mathbf{w}^\beta)/n_{\text{cal}} \geq \rho_{\min} = 0.15$.

\section{Data Leakage and Reproducibility in Biomedical Machine Learning}
\label{sec:ch2_leakage}

Recent reviews by Kapoor and Narayanan \cite{kapoor2023leakage}, along with DOME-ML \cite{walsh2021dome} and TRIPOD+AI \cite{collins2024tripodai}, emphasize that data leakage is a major reason published models fail in real life. In bacterial genomics, seven leakage paths must be guarded against:
\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Duplicate BioSamples:} The same bacterial isolate uploaded under two assembly IDs ends up in both training and test sets.
    \item \textbf{Clonal split leakage:} Randomly splitting one serovar or outbreak lets models memorize clonal backgrounds instead of true resistance genes \cite{earle2016identifying}.
    \item \textbf{Global preprocessing leakage:} Running feature selection ($\chi^2$, CMIM) or computing centering means over the combined dataset before splitting.
    \item \textbf{Tuning hyperparameters on the test set:} Picking regularization or transfer weights using held out test metrics rather than nested inner cross validation.
    \item \textbf{Target label leakage during adaptation:} Using target \gls{MIC} labels inside unsupervised gene filters or covariate shift weighting.
    \item \textbf{Temporal leakage:} Mixing future isolates into training sets when evaluating past years.
    \item \textbf{In sample conformal calibration:} Computing conformal scores on training points instead of held out or out of fold (\gls{OOF}) calibration splits.
\end{enumerate}

Every module in \texttt{UniMIC-ESM2} was designed from the start to block all seven leakage vectors, as verified in Chapter~\ref{ch:theory}.

\end{document}
"""
    (CH / "2_Literature_review.tex").write_text(ch2, encoding="utf-8")

    ch3 = r"""\documentclass[../main.tex]{subfiles}
\begin{document}

\section{Overview of the Seven Block \texttt{UniMIC-ESM2} Architecture}
\label{sec:ch3_overview}

The \texttt{UniMIC-ESM2} pipeline is organized into seven clear processing blocks. To keep the architecture easy to read at a glance, we present it across three progressive diagrams created in draw.io format. First, Figure~\ref{fig:arch_overview} gives the high level flow from raw genomic and laboratory tables to calibrated 90\% conformal intervals and blind testing. Next, Figure~\ref{fig:arch_stage1} breaks down Stage 1 (feature representation across Blocks 1 to 4) into individual atomic steps. Finally, Figure~\ref{fig:arch_stage2} breaks down Stage 2 (censored ordinal modeling, transfer learning, conformal weighting, and clinical calling across Blocks 5 to 7).

Unlike fine tuned large language models, every block in \texttt{UniMIC-ESM2} passes explicit vectors and matrices with known shapes. This design makes the model transparent, fast on a standard laptop CPU (about $0.004$ seconds per antibiotic), and easy to verify with automated gradient tests.

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=\textwidth]{01_arch_overview_en.png}
    \caption[High level seven block architecture of UniMIC-ESM2]{High level seven block architecture of \texttt{UniMIC-ESM2} showing the flow from raw \gls{BVBRC} genome and \gls{MIC} tables through protein homology graphs, unsupervised core decoupling, censored ordinal modeling, weighted conformal calibration, and blind evaluation.}
    \label{fig:arch_overview}
\end{figure}

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=\textwidth]{02_arch_stage1_en.png}
    \caption[Stage 1 atomic block diagram (Blocks 1 to 4)]{Stage 1 atomic block diagram (Blocks 1 to 4): frozen \texttt{ESM-2 150M} protein embedding, train only centering, cosine graph construction, unsupervised \texttt{SelfCoreDecouple}, max pooling, and the optional eight feature \gls{QRDR} and porin branch.}
    \label{fig:arch_stage1}
\end{figure}

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=\textwidth]{03_arch_stage2_en.png}
    \caption[Stage 2 atomic block diagram (Blocks 5 to 7)]{Stage 2 atomic block diagram (Blocks 5 to 7): nested 3 fold \texttt{AdaptiveTransfer}, censored ordinal likelihood with \texttt{SelfTau}, L-BFGS-B optimization, 5 fold OOF prognostic density ratio estimation, Kish \gls{ESS} bisection, and 90\% conformal clinical calling.}
    \label{fig:arch_stage2}
\end{figure}

Table~\ref{tab:io_contracts} summarizes the exact input and output tensor formats for all seven blocks so that the mathematical description in this chapter matches the Python codebase in Chapter~\ref{ch:results} and the companion Vietnamese code walkthrough slides.

\begin{table}[!htbp]
\centering
\caption{Exact input and output tensor formats across all seven blocks of \texttt{UniMIC-ESM2}.}
\label{tab:io_contracts}
\footnotesize
\setlength{\tabcolsep}{3pt}
\begin{tabular}{@{}L{1.15cm}L{3.25cm}L{3.0cm}L{3.55cm}L{3.15cm}@{}}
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
B7 & Blind Evaluation \& Audit & Held out ground truth $(\mathbf{j}_{\text{te}}, \mathbf{k}_{\text{te}}, y_{\text{R}})$ & VME, ME, EA, LL, AUROC, F1, Coverage, Width, Bootstrap/Wilcoxon & \texttt{hbd\_chay.py}, \texttt{hbe\_chay.py}, \texttt{soat\_ban\_thao\_3.py} \\
\bottomrule
\end{tabular}
\end{table}

\section{Block 1: Dataset Collection and Data Cleaning}
\label{sec:ch3_data}

All experimental datasets were collected from the public \gls{BVBRC} database \cite{olson2023bvbrc}. Before running any model, we apply four strict data cleaning rules to make sure every record reflects real laboratory broth dilution testing:
\begin{itemize}[leftmargin=20pt]
    \item \textbf{Laboratory method only:} Every record must satisfy \texttt{evidence == "Laboratory Method"} (100.0\%), \texttt{measurement\_unit == "mg/L"} (100.0\%), and 0\% disk diffusion assays. Computational predictions stored in public databases are completely removed.
    \item \textbf{Strict BioSample deduplication:} We keep at most one genome per unique NCBI \texttt{BioSample} ID across all five genera, guaranteeing 0 duplicate BioSamples between training and testing splits.
    \item \textbf{Censoring encoding:} Each measurement sign is mapped to an integer indicator $k_i \in \{0, 1, 2\}$, where $k_i = 0$ means exact ($=$), $k_i = 1$ means left censored ($\leq$ or $<$), and $k_i = 2$ means right censored ($>$ or $\geq$). The numeric value is mapped to an integer bin index $j_i \in \{0, \dots, K_d - 1\}$ on the drug specific $\log_2$ twofold dilution grid $\mathcal{M}_d$. For right censored endpoints at the top of the grid, we clamp $j_i \leq K_d - 2$ so that $P(Y_i > j_i) = 1 - \sigma(\tau_{j_i} - \eta_i)$ stays strictly positive.
    \item \textbf{Protein universe:} Automated \gls{NDARO} specialty gene annotations link each genome to NCBI RefSeq protein IDs (\texttt{WP\_*}) without using any manual gene to drug lookup table. Across all five genera and three bacterial orders, the deduplicated protein universe contains 669 unique RefSeq proteins (179 in \textit{Salmonella}, growing to 362 with \textit{E.\ coli} and \textit{K.\ pneumoniae}, 492 with initial \textit{A.\ baumannii}, and 669 after adding 6 drug \gls{CRAB} \textit{A.\ baumannii} and \textit{P.\ aeruginosa}).
\end{itemize}

Table~\ref{tab:dataset_summary} lists the complete sample counts across the source training cohort and all blind external cohorts.

\begin{table}[!htbp]
\centering
\caption{Complete deduplicated multi order dataset summary (100\% Laboratory Method, 100\% mg/L, 0\% Disk Diffusion, 0 BioSample duplicates).}
\label{tab:dataset_summary}
\footnotesize
\setlength{\tabcolsep}{3.2pt}
\begin{tabular}{@{}L{2.5cm}L{2.05cm}rrrrL{4.15cm}@{}}
\toprule
\textbf{Cohort / Role} & \textbf{Order} & \textbf{\shortstack[r]{Gen.}} & \textbf{\shortstack[r]{Total\\MICs}} & \textbf{\shortstack[r]{Exact\\(`=')}} & \textbf{\shortstack[r]{Res.\\(R)}} & \textbf{Antibiotics \& Split Design} \\
\midrule
\textit{S.\ enterica} Source Train & \textit{Entero\-bacterales} & 1,677 & 16,650 & N/A & N/A & 10 drugs, source serovars (train + OOF cal) \\
\midrule
\textit{S.\ enterica} Blind External & \textit{Entero\-bacterales} & 1,663 & 14,683 & 9,854 & 2,172 & 10 unseen serovars $\times$ 10 drugs (0 overlap) \\
\textit{E.\ coli} Cross Genus & \textit{Entero\-bacterales} & 600 & 3,522 & 1,394 & 965 & 6 drugs (AMP, AUG, AXO, CIP, FOX, GEN, NAL); NA$\leftrightarrow$EU \\
\textit{K.\ pneumoniae} Cross Genus & \textit{Entero\-bacterales} & 600 & 2,405 & 375 & 1,422 & 4 drugs (AXO, CIP, FOX, GEN); 97.3\% non US (EU/Am$\leftrightarrow$SEA) \\
\textit{A.\ baumannii} CRAB (HBE) & \textit{Morax\-ellales} & 600 & 3,170 & 828 & 2,216 & 6 CRAB drugs (IMP, MEM, CAZ, TOB, AMK, GEN) \\
\textit{P.\ aeruginosa} Order 3 (HBE) & \textit{Pseudo\-monadales} & 500 & 3,000 & 1,490 & 1,660 & 6 anti pseudomonal drugs (MEM, IMP, CAZ, FEP, AMK, CIP; 78.8\% non US) \\
\midrule
\textbf{Total Blind External} & \textbf{3 Orders (5 Genera)} & \textbf{4,503*} & \textbf{26,780} & \textbf{13,941} & \textbf{8,435} & \textbf{669 RefSeq proteins in \texttt{ESM-2 150M}} \\
\bottomrule
\multicolumn{7}{@{}L{14.8cm}@{}}{\scriptsize *Includes additional deduplicated \textit{A.\ baumannii} gentamicin and ciprofloxacin genomes from Round \texttt{HBC} in the unified 4,503 BioSample archive.}
\end{tabular}
\end{table}

\section{Block 2: Frozen \texttt{ESM-2 150M} Protein Homology Graph}
\label{sec:ch3_esm2}

Each of the $P = 669$ RefSeq protein sequences $s_u$ (length $L_u$) is passed once through the frozen pretrained model \texttt{facebook/esm2\_t30\_150M\_UR50D} (30 layers, $d = 640$) with \texttt{torch.no\_grad()}. Dropping the start and end tokens (\texttt{<cls>} and \texttt{<eos>}), we average the residue vectors $\mathbf{H}_u \in \mathbb{R}^{L_u \times 640}$ to get one protein vector $\mathbf{e}_u = \frac{1}{L_u} \sum_{\ell=1}^{L_u} \mathbf{H}_u[\ell, :] \in \mathbb{R}^{640}$, forming the embedding matrix $\mathbf{E} \in \mathbb{R}^{669 \times 640}$.

To remove transformer anisotropy without any test leakage, we compute the mean vector $\boldsymbol{\mu}_{\text{tr}}$ using only the training proteins $\mathcal{I}_{\text{tr}}$ ($|\mathcal{I}_{\text{tr}}| = P_{\text{tr}}$):
\begin{equation}
\label{eq:ch3_centered_cos}
\boldsymbol{\mu}_{\text{tr}} = \frac{1}{P_{\text{tr}}} \sum_{v \in \mathcal{I}_{\text{tr}}} \mathbf{e}_v, \qquad
\hat{\mathbf{e}}_u = \frac{\mathbf{e}_u - \boldsymbol{\mu}_{\text{tr}}}{\max(\|\mathbf{e}_u - \boldsymbol{\mu}_{\text{tr}}\|_2, 10^{-12})}, \qquad
C_{u,v} = \hat{\mathbf{e}}_u^\top \hat{\mathbf{e}}_v.
\end{equation}
Keeping edges with similarity at least $\tau_{\text{hom}} = 0.85$ (far above the shuffled sequence null 99.5th percentile of 0.35) defines the sparse homology matrix $\mathbf{A}_{\text{hom}} \in \mathbb{R}^{P \times P_{\text{tr}}}$ with unit self loops on training nodes:
\begin{equation}
\label{eq:ch3_ahom}
[\mathbf{A}_{\text{hom}}]_{u, v} =
\begin{cases}
1.0 & \text{if } u = \mathcal{I}_{\text{tr}}[v], \\
C_{u, \mathcal{I}_{\text{tr}}[v]} & \text{if } C_{u, \mathcal{I}_{\text{tr}}[v]} \geq \tau_{\text{hom}}, \\
0 & \text{otherwise.}
\end{cases}
\end{equation}
Let $d_v = \max\left(\sum_{u \in \mathcal{I}_{\text{tr}}} [\mathbf{A}_{\text{hom}}]_{u,v},\, 1\right)$ be the degree of training node $v$. For a genome $i$ carrying protein set $\mathcal{P}_i = \{u : X_{\text{raw}}[i, u] = 1\}$, Block 2 computes the degree normalized max pooled feature vector $\tilde{\mathbf{x}}_i \in \mathbb{R}^{P_{\text{tr}}}$:
\begin{equation}
\label{eq:ch3_maxpool}
\tilde{x}_{i,v} = d_v^{-1/2} \max_{u \in \mathcal{P}_i} [\mathbf{A}_{\text{hom}}]_{u,v}, \qquad v = 1, \dots, P_{\text{tr}}.
\end{equation}

\begin{remark}[Why max pooling works better than mean pooling]
Suppose a resistance family contains 15 closely related alleles, and a resistant isolate carries just one of them. Mean pooling divides that single gene's signal by 15, weakening it sharply. Max pooling keeps the full cosine similarity of the closest matching protein (for example, an unseen \texttt{cmlA1} protein activating the trained \texttt{floR} column at $0.950 \cdot d_v^{-1/2}$), which allows zero shot transfer across unseen families, while $d_v^{-1/2}$ keeps large gene clusters from dominating L2 regularization.
\end{remark}

\section{Block 3: Unsupervised \texttt{SelfCoreDecouple}}
\label{sec:ch3_selfcore}

When a \textit{Salmonella} homology graph is applied directly to \textit{E.\ coli}, an important biological collision appears. Almost every \textit{E.\ coli} genome (95.5\%) carries a native chromosomal \texttt{blaEC} gene that normally does not cause clinical resistance. However, \texttt{blaEC} has centered cosine similarity 0.94 to 0.96 with plasmid \texttt{blaCMY-2}. As a result, every susceptible \textit{E.\ coli} isolate triggers the \texttt{blaCMY-2} resistance weight, dropping zero shot cefoxitin confident calls to 5.2\% and amoxicillin/clavulanate calls to 0.3\%.

\texttt{SelfCoreDecouple} fixes this collision using zero phenotypic labels, zero source species information, and zero gene name text rules. Given an unlabeled binary protein matrix $\mathbf{X}_{\text{unlab}} \in \{0,1\}^{N_u \times P}$ from the target species, let $\mathcal{U}_{\text{pres}}$ be the proteins seen at least once. We compute centered cosine similarities $\mathbf{C}^{\text{unlab}}$ across $\mathcal{U}_{\text{pres}}$ and group near identical alleles into tight neighborhoods $\mathcal{N}_{\text{tight}}(u) = \{w \in \mathcal{U}_{\text{pres}} : C^{\text{unlab}}_{u,w} \geq \tau_{\text{tight}}\}$ using $\tau_{\text{tight}} = 0.97$. If the union of proteins in $\mathcal{N}_{\text{tight}}(u)$ appears in at least $p_{\text{core}} = 80\%$ of unlabeled target genomes, protein $u$ is flagged as a native core gene:
\begin{equation}
\label{eq:ch3_selfcore}
m_{\text{core}}(u) = \mathbb{I}\!\left[\frac{1}{N_u} \sum_{i=1}^{N_u} \mathbb{I}\!\left(\exists\, w \in \mathcal{N}_{\text{tight}}(u) : X_{\text{unlab}}[i, w] = 1\right) \geq p_{\text{core}}\right].
\end{equation}
Then \texttt{SelfCoreDecouple} removes every homology edge connecting a core gene to an accessory gene, while keeping self loops and same class edges intact:
\begin{equation}
\label{eq:ch3_decouple}
[\mathbf{A}_{\text{dec}}]_{u, v} = [\mathbf{A}_{\text{hom}}]_{u, v} \cdot \mathbb{I}\!\left[m_{\text{core}}(u) = m_{\text{core}}(\mathcal{I}_{\text{tr}}[v])\right].
\end{equation}
Importantly, core genes are never deleted from the feature matrix. They keep their own columns during target species adaptation so that active chromosomal variants can still learn non zero weights when supported by target data.

\begin{algorithm}[H]
\caption{Source Free Unsupervised \texttt{SelfCoreDecouple}}
\label{alg:selfcore}
\KwIn{Protein embeddings $\mathbf{E} \in \mathbb{R}^{P \times 640}$, unlabeled target genome matrix $\mathbf{X}_{\text{unlab}} \in \{0,1\}^{N_u \times P}$, operator $\mathbf{A}_{\text{hom}} \in \mathbb{R}^{P \times P_{\text{tr}}}$, train indices $\mathcal{I}_{\text{tr}}$, defaults $\tau_{\text{tight}} = 0.97$, $p_{\text{core}} = 0.80$.}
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

\section{Block 4: Optional Unsupervised \texttt{QRDR/Porin} Extension}
\label{sec:ch3_qrdr}

Single amino acid point mutations in \textit{gyrA} and \textit{parC}, together with truncations of outer membrane porins (\textit{ompF}/\textit{ompK35} and \textit{ompC}/\textit{ompK36}), are not captured by acquired \gls{NDARO} gene presence. Round \texttt{HBE} therefore adds an optional, fully unsupervised eight feature matrix $\mathbf{X}_{\text{qp}} \in \{0,1\}^{N \times 8}$ extracted from four standard \gls{BVBRC} protein families (PGFams): \texttt{PGF\_03272313} (\textit{gyrA}), \texttt{PGF\_00057270} (\textit{parC}), \texttt{PGF\_00027887} (\textit{ompF}/\textit{ompK35}), and \texttt{PGF\_05544637} (\textit{ompC}/\textit{ompK36}).

\begin{itemize}[leftmargin=20pt]
    \item \textbf{QRDR motif parsing (5 binary features):} We locate the conserved catalytic motif \texttt{HPHGD[X1][A/V][V/I/C/S][Y/F][X2]} and check the residues at offsets $+5$ and $+9$. Any change away from the wild type residue sets binary indicators for \texttt{gyrA\_S83} ($X_1 \neq \text{S}$), \texttt{gyrA\_D87} ($X_2 \neq \text{D}$), double mutation \texttt{gyrA\_dbl}, \texttt{parC\_S80} ($X_1 \neq \text{S}$), and \texttt{parC\_E84} ($X_2 \neq \text{E}$).
    \item \textbf{Unsupervised porin truncation and loss (3 binary features):} For each species $s$ and porin gene $\ell \in \{\text{ompF}, \text{ompC}\}$, we compute the median intact length $L^{\text{med}}_{s,\ell}$ across unlabeled genomes (copies longer than 100 amino acids). An isolate is marked as lost or truncated when its longest copy has length $L_{i,\ell} < 0.85 \cdot L^{\text{med}}_{s,\ell}$, creating \texttt{ompF\_loss}, \texttt{ompC\_loss}, and \texttt{porin\_dual\_loss}.
\end{itemize}
These eight columns are appended directly to the decoupled homology matrix, $\mathbf{X}_{\text{ft}} = [\tilde{\mathbf{X}}_{\text{sal}}, \tilde{\mathbf{X}}_{\text{new}}, \mathbf{X}_{\text{qp}}]$, without changing any other module.

\section[Block 5: Censored Ordinal Regression and SelfTau]{Block 5: Censored Ordinal Regression, \texttt{AdaptiveTransfer}, and \texttt{SelfTau}}
\label{sec:ch3_ordinal}

\subsection{Smooth Cutpoints and Censored Likelihood}
For an antibiotic with $K$ ordered $\log_2$ \gls{MIC} bins, we parameterize the $K-1$ strictly increasing cutpoints $\boldsymbol{\tau} = (\tau_0, \dots, \tau_{K-2})$ using an unconstrained vector $\boldsymbol{\theta}_\tau = (\tau_0, r_1, \dots, r_{K-2}) \in \mathbb{R}^{K-1}$:
\begin{equation}
\label{eq:ch3_softplus}
\tau_k = \tau_0 + \sum_{m=1}^{k} \operatorname{softplus}(r_m), \qquad \operatorname{softplus}(r) = \ln(1 + e^r) > 0.
\end{equation}
With linear predictor $\eta_i = \mathbf{x}_i^\top \boldsymbol{\beta}$ and cumulative probabilities $S_{i,k} = \sigma(\tau_k - \eta_i)$ (setting $S_{i,-1} = 0$ and $S_{i,K-1} = 1$), the exact likelihood probability $p_i$ handles all three laboratory readout types cleanly:
\begin{equation}
\label{eq:ch3_censor_prob}
p_i =
\begin{cases}
S_{i, j_i} - S_{i, j_i - 1} & \text{if } k_i = 0 \quad (\text{exact: } Y_i = j_i), \\
S_{i, j_i} & \text{if } k_i = 1 \quad (\text{left censored: } Y_i \leq j_i), \\
1 - S_{i, j_i} & \text{if } k_i = 2 \quad (\text{right censored: } Y_i > j_i).
\end{cases}
\end{equation}
To keep rare resistant isolates from being ignored by a susceptible majority, each sample gets inverse prevalence class weight $w_i = \frac{N}{2 N_{y_i}}$ based on its clinical S/R label $y_i \in \{0,1\}$, giving the weighted censored negative log likelihood:
\begin{equation}
\label{eq:ch3_nll}
\mathcal{L}_{\text{NLL}}(\boldsymbol{\beta}, \boldsymbol{\theta}_\tau) = -\sum_{i=1}^{N} w_i \ln \max(p_i, 10^{-15}).
\end{equation}

\subsection{Empirical Bayes \texttt{AdaptiveTransfer} via Nested 3 Fold CV}
When adapting from \textit{Salmonella} weights $\hat{\boldsymbol{\beta}}_{\text{sal}} \in \mathbb{R}^{P_{\text{sal}}}$ to a new target dataset with $N_{\text{ad}}$ labeled isolates and newly observed proteins $\tilde{\mathbf{X}}_{\text{new}} \in \mathbb{R}^{N_{\text{ad}} \times P_{\text{new}}}$, we build $\mathbf{X}_{\text{ft}} = [\tilde{\mathbf{X}}_{\text{sal}}, \tilde{\mathbf{X}}_{\text{new}}]$ and add a Gaussian transfer prior on $\boldsymbol{\beta} = [\boldsymbol{\beta}_{\text{sal}}; \boldsymbol{\beta}_{\text{new}}]$:
\begin{equation}
\label{eq:ch3_adapt}
\mathcal{R}_{\text{transfer}}(\boldsymbol{\beta}; \alpha_0, \lambda_0) = \frac{\lambda_0}{2} \|\boldsymbol{\beta}_{\text{sal}} - \alpha_0 \hat{\boldsymbol{\beta}}_{\text{sal}}\|_2^2 + \frac{1}{2} \|\boldsymbol{\beta}_{\text{new}}\|_2^2.
\end{equation}
The pair $(\alpha_0, \lambda_0)$ is chosen strictly inside $\mathbf{X}_{\text{ad}}$ via nested 3 fold cross validation over four candidates $\mathcal{G} = \{(0.0, 1.0), (1.0, 0.5), (1.0, 2.0), (1.0, 8.0)\}$, picking the pair with the highest inner fold censored log likelihood. Choosing $(0.0, 1.0)$ turns off the \textit{Salmonella} prior whenever resistance genes differ, preventing negative transfer, while $(1.0, 8.0)$ anchors shared mechanisms tightly.

\subsection{Source Free Spacing Regularization (\texttt{SelfTau})}
To stop unobserved panel bins from shrinking cutpoint gaps $\Delta_m = \operatorname{softplus}(r_m)$ toward zero, \texttt{SelfTau} pulls each spacing parameter $r_m$ ($m \geq 1$) toward $\bar{r}_1 = \ln(e^1 - 1) \approx 0.54132$ (which corresponds to $\operatorname{softplus}(\bar{r}_1) = 1.0$ logit per twofold dilution), while leaving the intercept $\tau_0$ nearly free ($\lambda_{\tau_0} = 0.05$) so every species can shift its baseline freely:
\begin{equation}
\label{eq:ch3_selftau}
\mathcal{R}_{\text{SelfTau}}(\boldsymbol{\theta}_\tau) = \frac{0.05}{2} \tau_0^2 + \frac{\lambda_\delta}{2} \sum_{m=1}^{K-2} (r_m - \bar{r}_1)^2, \qquad \lambda_\delta = 2.0.
\end{equation}
The combined objective $\mathcal{J}(\boldsymbol{\beta}, \boldsymbol{\theta}_\tau) = \mathcal{L}_{\text{NLL}} + \mathcal{R}_{\text{transfer}} + \mathcal{R}_{\text{SelfTau}}$ is smooth and minimized quickly using L-BFGS-B \cite{byrd1995lbfgsb} with exact analytical gradients verified below $10^{-6}$ relative error.

\section{Block 6: Prognostic Weighted Conformal Calibration (\texttt{w\_prog\_ess})}
\label{sec:ch3_conformal}

Using strictly held out calibration data (or 5 fold out of fold predictions inside $\mathbf{X}_{\text{ad}}$), we compute two nonconformity scores on each exact calibration record $(i, j_i)$:
\begin{align}
\label{eq:ch3_scores}
s^{(1)}_i &= \sum_{k > j_i} \hat{P}_{i,k} \quad \text{(one sided upper tail mass, controlling VME)}, \\
s^{(2)}_i &= 1 - \hat{P}_{i, j_i} \quad \text{(two sided nonconformity score, giving } \mathcal{C}_{1-\alpha}\text{)}.
\end{align}
To adjust for covariate shift without high dimensional weight collapse and using zero target labels, Block 6 maps both calibration and test isolates into a compact $(K+1)$ dimensional prognostic vector:
\begin{equation}
\label{eq:ch3_prog}
\boldsymbol{\phi}_i = \left[\eta_i,\; \hat{P}_{i,0},\; \hat{P}_{i,1},\; \dots,\; \hat{P}_{i,K-1}\right] \in \mathbb{R}^{K+1}.
\end{equation}
After standardizing the pooled unlabeled matrix $[\boldsymbol{\Phi}_{\text{cal}}; \boldsymbol{\Phi}_{\text{te}}]$, a 5 fold stratified logistic domain classifier estimates out of fold probability $\hat{d}(\boldsymbol{\phi}) = \hat{\mathbb{P}}(\text{test} \mid \boldsymbol{\phi})$, producing raw density ratio weights $w_i = \frac{\hat{d}(\boldsymbol{\phi}_i)}{1 - \hat{d}(\boldsymbol{\phi}_i)} \cdot \frac{n_{\text{cal}}}{n_{\text{te}}}$.

Next, Algorithm~\ref{alg:wprogess} runs 60 steps of bisection to find the largest exponent $\beta \in (0, 1]$ such that the Kish effective sample size ratio stays at least $\rho_{\min} = 0.15$. For each test isolate $t$, the weighted conformal quantile $q_{1-\alpha}(t)$ places mass $\tilde{w}_i = w_i^\beta / (\sum_c w_c^\beta + w_t^\beta)$ on each calibration score $s_i$ and mass $\tilde{w}_t = w_t^\beta / (\sum_c w_c^\beta + w_t^\beta)$ at $+\infty$.

\begin{algorithm}[H]
\caption{Unsupervised Kish \gls{ESS} Floored Weighted Conformal Calibration (\texttt{w\_prog\_ess})}
\label{alg:wprogess}
\KwIn{Calibration scores $\{s^{(1)}_c, s^{(2)}_c\}_{c=1}^{n_{\text{cal}}}$, prognostic matrices $\boldsymbol{\Phi}_{\text{cal}}, \boldsymbol{\Phi}_{\text{te}}$, floor $\rho_{\min} = 0.15$, miscoverage $\alpha = 0.10$.}
\KwOut{One sided safe upper bounds $\{U_t\}$, two sided 90\% prediction sets $\{\mathcal{C}_{0.90}(t)\}$, confident S calls.}
Standardize $\mathbf{Z} = [\boldsymbol{\Phi}_{\text{cal}}; \boldsymbol{\Phi}_{\text{te}}]$ symmetrically; fit 5 fold OOF Logistic domain classifier $\hat{d}$\;
Compute raw density ratios $w_c, w_t \leftarrow \frac{\hat{d}}{1-\hat{d}} \cdot \frac{n_{\text{cal}}}{n_{\text{te}}}$\;
\eIf{$\text{ESS}(\mathbf{w}_{\text{cal}}) / n_{\text{cal}} \geq \rho_{\min}$}{
    $\beta \leftarrow 1.0$\;
}{
    Bisect $\beta \in [0, 1]$ for 60 steps until $\text{ESS}(\mathbf{w}_{\text{cal}}^\beta)/n_{\text{cal}} = \rho_{\min}$ (tolerance $< 10^{-6}$)\;
}
Shift log weights by $c_0 = \beta \max_c \ln w_c$; set $w_c^{(\beta)} \leftarrow \exp(\beta \ln w_c - c_0)$, $w_t^{(\beta)} \leftarrow \exp(\beta \ln w_t - c_0)$\;
\ForEach{test isolate $t = 1, \dots, n_{\text{te}}$}{
    $q_1(t) \leftarrow \text{WeightedQuantile}(\{s^{(1)}_c\}, \mathbf{w}_{\text{cal}}^{(\beta)}, w_t^{(\beta)}, 1 - \alpha)$\;
    $U_t \leftarrow \min\{k : \sum_{m > k} \hat{P}_{t,m} \leq q_1(t)\}$; \quad $\text{Confident\_S}_t \leftarrow \mathbb{I}(\mathcal{M}[U_t] \leq \log_2 S_{\max})$\;
    $q_2(t) \leftarrow \text{WeightedQuantile}(\{s^{(2)}_c\}, \mathbf{w}_{\text{cal}}^{(\beta)}, w_t^{(\beta)}, 1 - \alpha)$\;
    $\mathcal{C}_{0.90}(t) \leftarrow \{k : \hat{P}_{t,k} \geq 1 - q_2(t)\}$\;
}
\end{algorithm}

\section{Step by Step Numerical Example on a Real Isolate}
\label{sec:ch3_walkthrough}

To see how every block works together in practice, consider a real clinical isolate from our blind external \textit{E.\ coli} dataset (isolate \texttt{562.12961}) tested on cefoxitin. The $\log_2$ \gls{MIC} grid is $\mathcal{M}_{\text{FOX}} = \{0, 1, 2, 3, 4, 5, 6\}$ (representing $1$ to $64$ mg/L, $K = 7$), and the \gls{CLSI} susceptible cutoff is $S_{\max} = 8$ mg/L ($\log_2 S_{\max} = 3$):
\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Block 1 (Input vector):} The binary row $\mathbf{X}_{\text{raw}}[i, :] \in \{0,1\}^{669}$ equals $1$ at native RefSeq protein \texttt{WP\_000246032.1} (\texttt{blaEC-15}) and $0$ at plasmid \texttt{WP\_000018329.1} (\texttt{blaCMY-2}).
    \item \textbf{Block 2 (Homology graph):} Frozen \texttt{ESM-2 150M} computes centered cosine $0.954 \geq 0.85$ between \texttt{blaEC-15} and \texttt{blaCMY-2}. Without decoupling, $[\mathbf{A}_{\text{hom}}]_{\text{blaEC-15}, \text{blaCMY-2}} = 0.954$, which falsely activates the plasmid resistance weight.
    \item \textbf{Block 3 (Core decoupling):} Across 600 unlabeled \textit{E.\ coli} genomes, the tight cluster ($\cos \geq 0.97$) around \texttt{blaEC-15} contains 10 alleles present in $95.5\% \geq 80\%$ of genomes, setting $m_{\text{core}}(\text{blaEC-15}) = 1$. Plasmid \texttt{blaCMY-2} appears in only $8.2\% < 80\%$, so $m_{\text{core}}(\text{blaCMY-2}) = 0$. \texttt{SelfCoreDecouple} sets $[\mathbf{A}_{\text{dec}}]_{\text{blaEC-15}, \text{blaCMY-2}} = 0.0$ and stops the false signal.
    \item \textbf{Block 4 (QRDR and porin check):} Parsing \texttt{PGF\_03272313} (\textit{gyrA}) finds wild type \texttt{HPHGDSAVYD}, giving $(\texttt{gyrA\_S83}, \texttt{gyrA\_D87}) = (0, 0)$, and both porins are intact ($L_{\text{ompF}} = 362$ aa, $L_{\text{ompC}} = 367$ aa). Thus $\mathbf{X}_{\text{qp}}[i, :] = [0,\allowbreak 0,\allowbreak 0,\allowbreak 0,\allowbreak 0,\allowbreak 0,\allowbreak 0,\allowbreak 0] \in \{0,1\}^8$.
    \item \textbf{Block 5 (Ordinal MIC probabilities):} The linear score is $\eta_i = \tilde{\mathbf{x}}_i^\top \hat{\boldsymbol{\beta}} \approx -0.18$. Together with \texttt{SelfTau} cutpoints $\hat{\boldsymbol{\tau}} \in \mathbb{R}^6$, the model predicts $\hat{\mathbf{P}}_i = [0.04,\allowbreak 0.28,\allowbreak 0.49,\allowbreak 0.14,\allowbreak 0.03,\allowbreak 0.01,\allowbreak 0.01] \in \Delta^6$, peaking cleanly at $4$ mg/L.
    \item \textbf{Block 6 (Conformal set and clinical call):} With weighted threshold $q_1(i) = 0.08$, the probability mass above index $3$ ($8$ mg/L) is $0.05 \leq 0.08$. The safe upper bound is therefore $U_i = 3$ ($8$ mg/L $\leq S_{\max}$), yielding a Confident Susceptible call and a 90\% prediction interval $\mathcal{C}_{0.90}(i) = \{2, 4, 8\}$ mg/L (width 3 dilutions) that contains the true laboratory \gls{MIC} of $4$ mg/L.
\end{enumerate}

\end{document}
"""
    (CH / "3_Methodology.tex").write_text(ch3, encoding="utf-8")

    ch4 = r"""\documentclass[../main.tex]{subfiles}
\begin{document}

\section{Exact Analytical Gradients and Verification Gates}
\label{sec:ch4_grads}

Fast and stable optimization of censored ordinal regression over hundreds of correlated protein features depends on exact analytical gradients rather than slow numeric finite differences. Let $S_{i,k} = \sigma(\tau_k - \eta_i)$ and $S'_{i,k} = S_{i,k}(1 - S_{i,k})$ for $k \in \{0, \dots, K-2\}$. Because $\frac{\partial S_{i,k}}{\partial \eta_i} = -S'_{i,k}$ and $\frac{\partial S_{i,k}}{\partial \tau_k} = +S'_{i,k}$, the derivative of sample loss $\ell_i = -w_i \ln p_i$ with respect to $\eta_i$ has a clean closed form:
\begin{equation}
\label{eq:ch4_deta}
\frac{\partial \ell_i}{\partial \eta_i} =
\begin{cases}
\dfrac{w_i}{p_i}\left(S'_{i, j_i} - S'_{i, j_i - 1}\right) & \text{if } k_i = 0 \text{ (exact)}, \\[8pt]
\dfrac{w_i}{p_i} S'_{i, j_i} & \text{if } k_i = 1 \text{ (left censored)}, \\[8pt]
-\dfrac{w_i}{p_i} S'_{i, j_i} & \text{if } k_i = 2 \text{ (right censored)},
\end{cases}
\end{equation}
with boundary values $S'_{i,-1} = S'_{i, K-1} = 0$. The gradient with respect to each cutpoint $\tau_k$ collects sparse terms from the observations touching bin $k$:
\begin{align}
\label{eq:ch4_dtau}
\frac{\partial \mathcal{L}_{\text{NLL}}}{\partial \tau_k} &= \sum_{i : k_i=0, j_i=k} -\frac{w_i}{p_i} S'_{i,k} + \sum_{i : k_i=0, j_i-1=k} \frac{w_i}{p_i} S'_{i,k} \nonumber \\
&\quad + \sum_{i : k_i=1, j_i=k} -\frac{w_i}{p_i} S'_{i,k} + \sum_{i : k_i=2, j_i=k} \frac{w_i}{p_i} S'_{i,k}.
\end{align}
Applying the chain rule through $\tau_k = \tau_0 + \sum_{m=1}^{k} \operatorname{softplus}(r_m)$ gives the exact derivative with respect to the unconstrained vector $\boldsymbol{\theta}_\tau$:
\begin{equation}
\label{eq:ch4_chain}
\frac{\partial \mathcal{L}_{\text{NLL}}}{\partial \tau_0} = \sum_{k=0}^{K-2} \frac{\partial \mathcal{L}_{\text{NLL}}}{\partial \tau_k}, \qquad
\frac{\partial \mathcal{L}_{\text{NLL}}}{\partial r_m} = \sigma(r_m) \sum_{k=m}^{K-2} \frac{\partial \mathcal{L}_{\text{NLL}}}{\partial \tau_k} \quad (m = 1, \dots, K-2).
\end{equation}
Finally, adding the quadratic penalty derivatives $\nabla_{\boldsymbol{\beta}} \mathcal{R}_{\text{transfer}} = \boldsymbol{\lambda}_\beta \odot (\boldsymbol{\beta} - \boldsymbol{\beta}_{\text{prior}})$ and $\nabla_{\boldsymbol{\theta}_\tau} \mathcal{R}_{\text{SelfTau}} = \boldsymbol{\lambda}_\tau \odot (\boldsymbol{\theta}_\tau - \boldsymbol{\theta}_{\tau,0})$ produces the complete gradient passed to L-BFGS-B.

\begin{proposition}[Automated Finite Difference Gates \texttt{G0a} and \texttt{G0b}]
For every new loss function written in Rounds \texttt{HAV}, \texttt{HAZ}, and \texttt{HBA} (\texttt{MultiDrugBilinearOrdinal}, \texttt{MultiDrugResCrossAttnOrdinal}, \texttt{NodeGateDualEmbGraphOrdinal}, \texttt{AdaptiveTransfer}, \texttt{SelfTau}, and \texttt{SalTau}), central finite differences with step $\varepsilon = 10^{-6}$ satisfy
\begin{equation}
\max_q \frac{\left|g^{\text{analytic}}_q - g^{\text{numeric}}_q\right|}{\max\left(1,\; |g^{\text{analytic}}_q| + |g^{\text{numeric}}_q|\right)} < 10^{-6}.
\end{equation}
This check runs automatically as a mandatory gate before any scientific experiment starts.
\end{proposition}

\section{Why Cutpoints Collapse Across Panels and How \texttt{SelfTau} Fixes It}
\label{sec:ch4_selftau}

When a standard ordinal model trains on a narrow European \gls{AST} panel (where nalidixic acid is left censored at $\leq 4$ mg/L) and predicts on a wider North American panel (which resolves $1, 2, 4, 8,$ mg/L), its log likelihood drops sharply to $-13.85$ nats. The theorem below explains why this happens.

\begin{theorem}[Cutpoint Collapse on Unobserved Interior Bins]
Suppose that in a training panel, no exact sample lands in bin $j^* \in \{1, \dots, K-2\}$ and no censoring cutoff stops at $j^* - 1$, while observations occur via left censoring ($\leq j^*$) or in higher bins. Then the unregularized censored negative log likelihood $\mathcal{L}_{\text{NLL}}$ never increases as the gap $\Delta_{j^*} = \tau_{j^*} - \tau_{j^*-1} = \operatorname{softplus}(r_{j^*}) \to 0^+$. As a result, L-BFGS-B pushes $r_{j^*} \to -\infty$, which makes $\hat{P}(Y = j^* \mid \mathbf{x}) = \sigma(\tau_{j^*} - \eta) - \sigma(\tau_{j^*-1} - \eta) \to 0$ for every genome $\mathbf{x}$. On any new hospital panel that measures bin $j^*$, each exact observation there receives $\ln \hat{P}(Y = j^*) \to -\infty$.
\end{theorem}

\begin{proof}[Proof Sketch]
Looking at Eq.~\eqref{eq:ch4_dtau}, when no observation has exact index $j^*$ or boundary index $j^*-1$, $\tau_{j^*-1}$ has no gradient preventing it from moving up to meet $\tau_{j^*}$. Meanwhile, exact observations in bin $j^*+1$ increase their probability $S_{i, j^*+1} - S_{i, j^*}$ by pulling $\tau_{j^*}$ down toward $\tau_{j^*-1}$. Without a penalty on $r_{j^*}$, the infimum sits on the collapsed boundary $\Delta_{j^*} = 0$.
\end{proof}

\begin{proposition}[Strict Positive Spacing Under \texttt{SelfTau}]
With the \texttt{SelfTau} penalty $\frac{\lambda_\delta}{2}(r_m - \bar{r}_1)^2$ ($\lambda_\delta > 0$), any unobserved spacing parameter $r_m$ has zero data gradient $\frac{\partial \mathcal{L}_{\text{NLL}}}{\partial r_m} = 0$, so its unique minimizer is $r_m^* = \bar{r}_1 = \ln(e-1)$. This guarantees a clean positive spacing $\Delta_m^* = \operatorname{softplus}(\bar{r}_1) = 1.0$ logit per unobserved twofold dilution bin. Every interior bin therefore keeps sensible probability mass on any commercial \gls{AST} panel without needing a source species template.
\end{proposition}

\section{Weighted Conformal Coverage and Kish \gls{ESS} Bisection Invariance}
\label{sec:ch4_conformal}

Suppose calibration isolates $\{(X_i, Y_i)\}_{i=1}^{n_{\text{cal}}}$ come from $P_{\text{cal}}$ and a new test isolate $(X_{n+1}, Y_{n+1})$ comes from $P_{\text{test}}$ under covariate shift, meaning $P_{\text{test}}(Y \mid X) = P_{\text{cal}}(Y \mid X)$ with density ratio $w(x) = dP_{\text{test}}(x) / dP_{\text{cal}}(x)$. By Tibshirani et al.\ \cite{tibshirani2019conformal}, weighted conformal prediction using exact weights $w(X_i)$ satisfies:
\begin{equation}
\label{eq:ch4_tib}
\mathbb{P}\!\left(Y_{n+1} \in \mathcal{C}_{1-\alpha}(X_{n+1})\right) \geq 1 - \alpha.
\end{equation}
In practice, estimating $w(x)$ directly on a 669 column gene matrix creates huge weight variance. Two failure modes follow: either the test isolate's normalized weight exceeds $\alpha$ and forces an infinite interval, or $\text{ESS}(\hat{\mathbf{w}}_{\text{cal}})$ drops near 1 so the quantile estimate becomes unreliable.

\begin{proposition}[Monotonicity and Exact Ratio Invariance of \texttt{dieu\_tiet\_ess}]
For any non constant positive weight vector $\mathbf{w}_{\text{cal}} \in \mathbb{R}_+^{n_{\text{cal}}}$, define the tempered effective sample size ratio
\begin{equation}
g(\beta) = \frac{1}{n_{\text{cal}}} \frac{\left(\sum_{i=1}^{n_{\text{cal}}} w_i^\beta\right)^2}{\sum_{i=1}^{n_{\text{cal}}} w_i^{2\beta}}, \qquad \beta \in [0, 1].
\end{equation}
Then three properties hold: (1) $g(0) = 1$, $g(1) = \text{ESS}(\mathbf{w}_{\text{cal}})/n_{\text{cal}}$, and $g(\beta)$ is continuous and strictly decreasing on $[0, 1]$; (2) whenever $g(1) < \rho_{\min} < 1$, there is a unique root $\beta^* \in (0, 1)$ with $g(\beta^*) = \rho_{\min}$, found to precision $2^{-60} < 10^{-18}$ in 60 bisection steps; and (3) shifting both calibration and test log weights by the same constant $c_0 = \beta^* \max_i \ln w_i$ avoids numeric overflow while preserving exact weight ratios:
\begin{equation}
\frac{\exp(\beta^* \ln w_c - c_0)}{\exp(\beta^* \ln w_t - c_0)} = \left(\frac{w_c}{w_t}\right)^{\beta^*}.
\end{equation}
\end{proposition}
Because $\beta^*$ depends only on the unlabeled prognostic features $(\boldsymbol{\Phi}_{\text{cal}}, \boldsymbol{\Phi}_{\text{te}})$ and never touches any test label $Y_{n+1}$, tempering leaks zero test information while smoothly balancing covariate shift correction against variance control.

\section{Seven Vector Data Leakage Audit}
\label{sec:ch4_antileakage}

Following the leakage frameworks of Kapoor and Narayanan \cite{kapoor2023leakage}, DOME-ML \cite{walsh2021dome}, and TRIPOD+AI \cite{collins2024tripodai}, Table~\ref{tab:antileakage} reviews all seven ways genomic \gls{AST} models can leak information and shows the exact protection built into \texttt{UniMIC-ESM2}.

\begin{table}[!htbp]
\centering
\caption{Seven vector data leakage audit of \texttt{UniMIC-ESM2} compared to common genomic machine learning pitfalls.}
\label{tab:antileakage}
\footnotesize
\setlength{\tabcolsep}{3.2pt}
\begin{tabular}{@{}L{2.5cm}L{3.5cm}L{4.5cm}L{3.6cm}@{}}
\toprule
\textbf{Leakage Vector} & \textbf{How Typical Pipelines Leak} & \textbf{Exact Barrier in \texttt{UniMIC-ESM2}} & \textbf{Automated Audit Check} \\
\midrule
1. Duplicate BioSamples & Same isolate sequenced twice appears in train \& test & Global BioSample deduplication prior to splitting across all 4,503 external genomes & \texttt{soat\_ban\_thao\_3.py}: 0 BioSample overlap \\
\addlinespace
2. Phylogenetic / Clonal Split & Random split within 1 serovar (e.g., You et al.\ 2025) & Strictly serovar disjoint (10 unseen serovars), genus disjoint, order disjoint, and continent disjoint splits & Explicit disjoint set assertions in \texttt{hav\slash hax\slash haz\slash hbe\_chay.py} \\
\addlinespace
3. Preprocessing / Graph Centering & Computing embedding mean $\boldsymbol{\mu}$ or $\chi^2$/CMIM over train+test & $\boldsymbol{\mu}_{\text{tr}}$ and $\mathbf{A}_{\text{hom}}$ fitted exclusively on \texttt{tr\_prot\_idx}; zero supervised feature filtering & Code audit in \texttt{hav\_models.py} lines 386 to 400 \\
\addlinespace
4. Hyperparameter / Transfer Tuning & Selecting $(\alpha_0, \lambda_0)$ or $(\lambda_\delta, \rho_{\min})$ on test set & $(\alpha_0, \lambda_0)$ tuned strictly inside nested 3 fold CV of $\mathbf{X}_{\text{ad}}$; fixed defaults locked in preregistrations & \texttt{select\_and\_fit\_adaptive\_tau} + Tables S1 to S3 plateaus \\
\addlinespace
5. Unsupervised Target Leakage & Using target labels to prune genes or weight calibration & \texttt{SelfCoreDecouple} and \texttt{w\_prog\_ess} consume unlabeled target features only (0\% target MIC labels) & Function signatures accept \texttt{X\_unlab}/\texttt{phi\_te} only \\
\addlinespace
6. Conformal Calibration Leakage & Computing conformal scores in sample on training points & Strictly held out calibration split (source) or 5 fold out of fold (\texttt{oof\_conformal\_bundle\_safe}) inside $\mathbf{X}_{\text{ad}}$ & Verified in \texttt{hba\_chay.py} lines 164 to 192 \\
\addlinespace
7. Temporal Causality Leakage & Randomly mixing 2001 to 2022 isolates across splits & Strict chronological cutoffs: \textit{S.\ enterica} $\leq 2016 \rightarrow$ 2017 to 2022; \textit{E.\ coli} $\leq 2012 \rightarrow$ 2013 to 2022; \textit{K.\ pn.} $\leq 2010 \rightarrow$ 2011 to 2016 & Temporal scripts in \texttt{hbc\_chay.py} \& \texttt{hbe\_chay.py} \\
\bottomrule
\end{tabular}
\end{table}

\section{Computational Complexity Analysis}
\label{sec:ch4_complexity}

Let $P = 669$ be the RefSeq protein universe, $d = 640$ the frozen \texttt{ESM-2 150M} vector size, $U \leq N$ the number of unique binary protein profiles, and $P_{\text{ft}}$ the active feature dimension.
\begin{itemize}[leftmargin=20pt]
    \item \textbf{One time embedding step:} Encoding all 669 RefSeq proteins with frozen \texttt{ESM-2 150M} runs once offline on CPU in about 3 minutes and is cached with SHA-256 verification. Any new genome carrying cached proteins needs zero transformer runs.
    \item \textbf{Graph construction and \texttt{SelfCoreDecouple}:} Multiplying $\hat{\mathbf{E}}\hat{\mathbf{E}}^\top$ takes $\mathcal{O}(P^2 d) \approx 2.8 \times 10^8$ FLOPs, or less than 15 milliseconds on a laptop CPU. Deduplicated max pooling with \texttt{np.unique} takes $\mathcal{O}(U \bar{p} P_{\text{tr}})$, where each isolate carries an average of $\bar{p} \approx 6$ to $12$ resistance proteins.
    \item \textbf{L-BFGS-B training and inference:} One gradient evaluation costs $\mathcal{O}(N_{\text{tr}}(P_{\text{ft}} + K))$, and training converges in 20 to 55 steps (about $0.004$ seconds per antibiotic on CPU). In contrast, fine tuning Qwen2-7B via LoRA requires multi GPU memory and far higher compute cost.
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

All data cleaning, modeling, conformal calibration, and audit scripts are written in modular Python 3.13 using \texttt{NumPy}, \texttt{SciPy}, \texttt{pandas}, \texttt{scikit-learn}, and \texttt{PyTorch}/\texttt{transformers} (used only once offline for frozen \texttt{ESM-2 150M} embeddings). The source code lives under \texttt{code/gr1\_mic/} at \url{https://github.com/bennyy117/adaptive_salmonella}. Full line by line explanations of every block appear in the companion Vietnamese code walkthrough slides. Below we include the three core production functions for \texttt{SelfCoreDecouple}, \texttt{SelfTau} L-BFGS-B fitting, and Kish \gls{ESS} bisection.

\begin{lstlisting}[caption={Source free unsupervised core and accessory decoupling (\texttt{code/gr1\_mic/haz\_chay.py}).},label=lst:selfcore]
""" + code_selfcore + r"""
\end{lstlisting}

\begin{lstlisting}[caption={\texttt{SelfTau} spacing prior and L-BFGS-B optimizer (\texttt{code/gr1\_mic/hba\_chay.py}).},label=lst:selftau]
""" + code_selftau + r"""
\end{lstlisting}

\begin{lstlisting}[caption={Unsupervised Kish \gls{ESS} bisection tempering and prognostic weighting (\texttt{code/gr1\_mic/haw\_conformal.py}).},label=lst:ess]
""" + code_ess + r"""
\end{lstlisting}

\section{Training Convergence and Hyperparameter Sensitivity Plateaus}
\label{sec:ch5_optim}

Figure~\ref{fig:loss_lbfgs} shows the actual L-BFGS-B training loss, held out validation censored \gls{NLL}, and $\ell_2$ gradient norm $\|\nabla \mathcal{J}(\boldsymbol{\theta})\|_2$ recorded on the real \texttt{HBE} \textit{A.\ baumannii} imipenem cohort. Because the objective is smooth and well regularized by \texttt{SelfTau} and L2 shrinkage, L-BFGS-B converges cleanly within 15 to 35 iterations with no overfitting gap between training and validation loss.

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=\textwidth]{plot_loss_lbfgs.png}
    \caption[Real L-BFGS-B optimization curves on A. baumannii imipenem]{Real L-BFGS-B optimization curves on \textit{A.\ baumannii} imipenem (\texttt{HBE} cohort): (left) training total loss and held out validation censored \gls{NLL}; (right) rapid drop of the analytical gradient norm $\|\nabla \mathcal{J}(\boldsymbol{\theta})\|_2$.}
    \label{fig:loss_lbfgs}
\end{figure}

To verify that our locked defaults ($\tau_{\text{tight}} = 0.97$, $p_{\text{core}} = 0.80$, $\lambda_\delta = 2.0$, $\rho_{\min} = 0.15$) are not brittle, Round \texttt{HBD} varied each hyperparameter across a wide range (Tables~\ref{tab:s1} to~\ref{tab:s3} and Figure~\ref{fig:plateaus}). All five \texttt{SelfCoreDecouple} settings give identical numbers to four decimal places. Across a 16 fold range of $\lambda_\delta \in [0.5, 8.0]$, \texttt{SelfTau} keeps four continent \gls{LL} steady between $-1.381$ and $-1.342$. Similarly, across a 7 fold range of $\rho_{\min} \in [0.05, 0.35]$, \texttt{w\_prog\_ess} keeps four continent coverage stable between 90.27\% and 90.58\%.

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=\textwidth]{plot_sensitivity_plateaus.png}
    \caption[Hyperparameter sensitivity plateaus from Round HBD]{Hyperparameter sensitivity plateaus from Round \texttt{HBD}: locked default values sit safely inside broad, flat stability regions.}
    \label{fig:plateaus}
\end{figure}

\begin{table}[!htbp]
\centering
\caption[Sensitivity of SelfCoreDecouple (Table S1)]{Sensitivity of \texttt{SelfCoreDecouple} across $(\tau_{\text{tight}}, p_{\text{core}})$ (Table S1): all 5 settings match to 4 decimal places.}
\label{tab:s1}
\small
\setlength{\tabcolsep}{4pt}
\begin{tabular}{ccccccccc}
\toprule
$\tau_{\text{tight}}$ & $p_{\text{core}}$ & \shortstack{Sal\\Core} & \shortstack{EC\\Core} & \shortstack{Sal\\Miss} & \shortstack{Sal\\Cov (62)} & \shortstack{EC FOX\\Calls} & \shortstack{EC AUG\\Calls} & \shortstack{EC\\LL} \\
\midrule
""" + T["tbl_s1"] + r"""
\bottomrule
\end{tabular}
\end{table}

\begin{table}[!htbp]
\centering
\caption[Sensitivity of SelfTau across 4 continents (Table S2)]{Sensitivity of \texttt{SelfTau} $\lambda_\delta$ across 4 continents (Table S2).}
\label{tab:s2}
\small
\setlength{\tabcolsep}{8pt}
\begin{tabular}{ccccc}
\toprule
$\lambda_\delta$ & 4-Cont LL & EA ($\pm 1$) & Coverage & VME \\
\midrule
""" + T["tbl_s2"] + r"""
\bottomrule
\end{tabular}
\end{table}

\begin{table}[!htbp]
\centering
\caption[Sensitivity of w\_prog\_ess floor (Table S3)]{Sensitivity of \texttt{w\_prog\_ess} $\rho_{\min}$ (Table S3).}
\label{tab:s3}
\small
\setlength{\tabcolsep}{7pt}
\begin{tabular}{cccccc}
\toprule
$\rho_{\min}$ & 4-Cont Cov & 4-Cont VME & Mean Width & Sal Misses & Sal Cov (62) \\
\midrule
""" + T["tbl_s3"] + r"""
\bottomrule
\end{tabular}
\end{table}

\section{Experiment 1: Catalog Free \textit{Salmonella} Validation, \texttt{LOFO} Transfer, and Fair ML Comparison}
\label{sec:ch5_exp1}

First, we evaluated \texttt{UniMIC-ESM2} (\texttt{ESM-2 150M HomGraph}) on 10 strictly unseen \textit{Salmonella} serovars containing 1,663 genomes, 14,683 blind external MICs, and 2,172 resistant cases (Table~\ref{tab:exp1_sal} and Figure~\ref{fig:hinh1}). Even without any manual gene to drug catalog, the model beats the manual catalog baseline on every key metric. Very Major Error drops from 3.22\% (70 misses) down to 2.12\% (46 out of 2,172 misses, or 97.88\% resistant sensitivity), held out \gls{LL} improves from $-1.0314$ to $-0.9606$ nats, and two sided conformal coverage across all 62 cells with at least 20 exact reads reaches 91.51\% (mean width 2.70 dilutions). At the same time, the model confidently clears 83.05\% (10,390 out of 12,511) of susceptible isolates, showing that low \gls{VME} comes from real discrimination rather than labeling everything resistant.

Next, in the Leave One Family Out (\texttt{LOFO}) test, we removed entire resistance gene families from training. Here \texttt{ESM-2 150M} successfully transfers 4 out of 5 unseen families (\texttt{cmlA} from \texttt{floR}, \texttt{blaFOX} from \texttt{blaCMY}, \texttt{aac(3)-II} from \texttt{aac(3)-VI}, and \texttt{tet(B)} from \texttt{tet(A)}). In contrast, 3-mer TF-IDF, amino acid shuffled \texttt{ESM-2} controls, and discrete linear models transfer 0 out of 5.

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=\textwidth]{hinh_1_lo_trinh_hieu_nang.png}
    \caption{Ten round preregistered progression (\texttt{HAV} to \texttt{HBE}) and catalog free performance across 10 unseen \textit{Salmonella} serovars and \texttt{LOFO} unseen gene family transfer.}
    \label{fig:hinh1}
\end{figure}

\begin{table}[!htbp]
\centering
\caption{Blind external evaluation on 10 unseen \textit{Salmonella} serovars (14,683 MICs) and 5 held out \texttt{LOFO} resistance gene families.}
\label{tab:exp1_sal}
\footnotesize
\setlength{\tabcolsep}{3.5pt}
\begin{tabular}{L{3.5cm}L{1.7cm}cccccc}
\toprule
\textbf{Pipeline} & \textbf{Catalog} & \textbf{Calls} & \textbf{\shortstack{Misses\\(VME)}} & \textbf{\shortstack{Cov\\(62)}} & \textbf{Width} & \textbf{\shortstack{LL\\(nats)}} & \textbf{LOFO} \\
\midrule
""" + T["tbl1"] + r"""
\bottomrule
\end{tabular}
\end{table}

To make the machine learning comparison completely fair, Round \texttt{HBD} also tested unweighted baselines (\texttt{class\_weight=None}) for \gls{GBDT}, Random Forest, and \gls{MLP}, and even passed our exact \texttt{ESM-2 150M HomGraph} features into \gls{GBDT} (\texttt{GBDT\_on\_ESM2\_HomGraph}). Tables~\ref{tab:exp1_fair} and~\ref{tab:exp1_fair_wilc} and Figure~\ref{fig:hinh6} show two clear findings:
\begin{itemize}[leftmargin=20pt]
    \item Giving our \texttt{ESM-2 HomGraph} features to fair \gls{GBDT} raises its S/R AUROC by $+7.1$ percentage points (from 0.912 to 0.982), confirming the value of the protein graph representation by itself.
    \item However, without our censored ordinal likelihood, \texttt{SelfTau}, and conformal upper bounds, unweighted tree models suffer 41.7\% to 49.4\% \gls{VME} (906 to 1,073 missed resistant isolates) on \textit{Salmonella}. Meanwhile, \texttt{UniMIC-ESM2} achieves 2.12\% \gls{VME} (20 to 23 times lower) while still beating all five fair ML baselines on held out \gls{LL} across \textit{Salmonella} ($p = 2.94 \times 10^{-8}$ to $0.0213$), cross genus adaptation (16 out of 16 wins against \texttt{GBDT\_on\_ESM2}, $p = 2.41 \times 10^{-17}$), and \textit{A.\ baumannii} ($p = 0.0020$).
\end{itemize}

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=\textwidth]{hinh_6_fair_ml_sensitivity.png}
    \caption[Fair unweighted ML comparison and sensitivity plateaus (Round HBD)]{Fair unweighted machine learning comparison (\texttt{class\_weight=\allowbreak None} and \texttt{GBDT\_on\_ESM2\_HomGraph}) and flat sensitivity plateaus (Round \texttt{HBD}).}
    \label{fig:hinh6}
\end{figure}

{\footnotesize
\setlength{\tabcolsep}{3pt}
\begin{longtable}{@{}L{2.5cm}L{3.5cm}ccccc@{}}
\caption[Fair unweighted ML comparison across three cohorts (Round HBD)]{Fair unweighted machine learning comparison across \textit{Salmonella}, cross genus few shot adaptation, and \textit{A.\ baumannii} (Round \texttt{HBD}).}
\label{tab:exp1_fair} \\
\toprule
\textbf{Regime} & \textbf{Method} & \textbf{LL} & \textbf{VME} & \textbf{Cov} & \textbf{AUROC} & \textbf{F1} \\
\midrule
\endfirsthead
\multicolumn{7}{@{}l}{\textit{\small Table~\thetable\ (continued)}} \\
\toprule
\textbf{Regime} & \textbf{Method} & \textbf{LL} & \textbf{VME} & \textbf{Cov} & \textbf{AUROC} & \textbf{F1} \\
\midrule
\endhead
\midrule
\multicolumn{7}{r@{}}{\textit{\small Continued on next page}} \\
\endfoot
\bottomrule
\endlastfoot
""" + T["tbl5"] + r"""
\end{longtable}}

{\footnotesize
\setlength{\tabcolsep}{3pt}
\begin{longtable}{@{}L{2.5cm}L{3.3cm}ccc@{}}
\caption[Paired Bootstrap 95\% CI and Wilcoxon tests vs fair ML baselines]{Paired Bootstrap 95\% CI ($B=2,000$) and two sided Wilcoxon tests for \texttt{UniMIC-ESM2} versus fair unweighted baselines.}
\label{tab:exp1_fair_wilc} \\
\toprule
\textbf{Benchmark} & \textbf{Baseline} & \textbf{Mean $\Delta$LL} & \textbf{95\% Bootstrap CI} & \textbf{Wilcoxon $p$} \\
\midrule
\endfirsthead
\multicolumn{5}{@{}l}{\textit{\small Table~\thetable\ (continued)}} \\
\toprule
\textbf{Benchmark} & \textbf{Baseline} & \textbf{Mean $\Delta$LL} & \textbf{95\% Bootstrap CI} & \textbf{Wilcoxon $p$} \\
\midrule
\endhead
\midrule
\multicolumn{5}{r@{}}{\textit{\small Continued on next page}} \\
\endfoot
\bottomrule
\endlastfoot
""" + T["tbl5w"] + r"""
\end{longtable}}

\section{Experiment 2: Unsupervised \texttt{SelfCoreDecouple} Across Four Genera and Three Orders}
\label{sec:ch5_exp2}

Figure~\ref{fig:hinh2} shows how \texttt{SelfCoreDecouple} repairs blind zero shot transfer from \textit{Salmonella} to \textit{E.\ coli} using zero target labels. Before decoupling, the similarity between native \texttt{blaEC} and plasmid \texttt{blaCMY-2} drops cefoxitin confident calls to 5.2\% and amoxicillin/clavulanate calls to 0.3\%. After turning on \texttt{SelfCoreDecouple}, cefoxitin calls jump 15 times (from 5.2\% to 77.5\%), amoxicillin/clavulanate calls jump 195 times (from 0.3\% to 50.8\%), and average zero shot coverage across six drugs rises from 66.8\% to 80.8\%.

Across all four target genera spanning three bacterial orders, \texttt{SelfCoreDecouple} reaches 225 out of 225 (100.0\%) biological precision on native chromosomal core genes, with zero false positives on acquired plasmid or carbapenemase genes:
\begin{itemize}[leftmargin=20pt]
    \item \textit{E.\ coli} (\textit{Enterobacterales}): 10 out of 10 native \texttt{blaEC} alleles (95.5\% prevalence), with 0 plasmid false positives.
    \item \textit{K.\ pneumoniae} (\textit{Enterobacterales}): 57 out of 57 native \texttt{blaSHV}, \texttt{blaOKP}, \texttt{blaLEN}, \texttt{fosA}, and \texttt{oqx} loci, with 0 false positives on epidemic \texttt{blaKPC} (72\% prevalence), \texttt{blaNDM-1}, or \texttt{blaOXA-48}.
    \item \textit{A.\ baumannii} \gls{CRAB} (\textit{Moraxellales}): 70 out of 70 native \texttt{blaADC} (37) and \texttt{blaOXA-51} (33) alleles, with 0 out of 131 false positives on acquired \texttt{blaOXA-23}, \texttt{blaOXA-24}, or \texttt{blaNDM}.
    \item \textit{P.\ aeruginosa} (\textit{Pseudomonadales}): 88 out of 88 native chromosomal loci (49 \texttt{blaPDC}, 35 \texttt{blaOXA-50}, 2 \texttt{APH(3')-IIb}, 1 \texttt{FosA}, and 1 \texttt{CatB7}), with 0 acquired carbapenemase false positives.
\end{itemize}

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=\textwidth]{hinh_2_selfcore_decouple.png}
    \caption[Effect of SelfCoreDecouple across 4 genera and 3 orders]{Effect of unsupervised \texttt{SelfCoreDecouple} on blind zero shot \textit{E.\ coli} transfer and scratch adaptation, achieving 225 out of 225 (100.0\%) core precision across 4 target genera and 3 orders.}
    \label{fig:hinh2}
\end{figure}

\section{Experiment 3: Cross Genus Few Shot Adaptation (\textit{E.\ coli} and \textit{K.\ pneumoniae})}
\label{sec:ch5_exp3}

Table~\ref{tab:exp3_fewshot} and Figure~\ref{fig:hinh3} track adaptation curves for $n_{\text{lab}} \in \{0, 20, 50, 100, 200\}$ labeled target isolates averaged over 5 stratified splits. With only 20 labeled target genomes, \texttt{AdaptiveTransfer\_SelfTau} lowers \textit{E.\ coli} \gls{VME} from 11.06\% (\texttt{Scratch\_LinRaw}) and 6.37\% (\texttt{Scratch\_ESM2\_SelfTau}) down to 4.41\% while achieving the best \gls{LL} ($-1.2644$). On hospital \textit{K.\ pneumoniae} (97.3\% non US, including Vietnam and Thailand), \texttt{AdaptiveTransfer\_SelfTau} cuts \gls{VME} tenfold from 33.81\% (zero shot) down to 3.30\% at $n=20$ and 1.39\% at $n=50$.

Looking at the inner CV selections confirms why this works. On \textit{K.\ pneumoniae} gentamicin, where \texttt{aac} and \texttt{aad} enzymes match \textit{Salmonella}, \texttt{AdaptiveTransfer} keeps a strong prior (mean $\lambda_0 = 5.60$). On cefoxitin, where hospital \textit{K.\ pneumoniae} relies on carbapenemases instead of \textit{Salmonella} \texttt{blaCMY-2}, nested CV turns off the prior 90\% of the time and assigns top positive weights to \texttt{blaKPC} ($+2.23$), \texttt{blaNDM-1} ($+1.50$), and \texttt{blaOXA-48} ($+2.05$).

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=\textwidth]{hinh_3_fewshot_curves.png}
    \caption[Cross genus few shot learning curves on E. coli and K. pneumoniae]{Cross genus few shot learning curves ($n_{\text{lab}} \in \{0, 20, 50, 100, 200\}$) on \textit{E.\ coli} and \textit{K.\ pneumoniae}, showing smooth adaptation and zero negative transfer.}
    \label{fig:hinh3}
\end{figure}

{\footnotesize
\setlength{\tabcolsep}{3pt}
\begin{longtable}{@{}L{1.85cm}cL{3.85cm}ccccc@{}}
\caption{Cross genus few shot adaptation results on \textit{E.\ coli} (6 drugs) and \textit{K.\ pneumoniae} (4 drugs).}
\label{tab:exp3_fewshot} \\
\toprule
\textbf{Species} & $n_{\text{lab}}$ & \textbf{Method} & \textbf{LL} & \textbf{EA} & \textbf{VME} & \textbf{Cov} & \textbf{Width} \\
\midrule
\endfirsthead
\multicolumn{8}{@{}l}{\textit{\small Table~\thetable\ (continued)}} \\
\toprule
\textbf{Species} & $n_{\text{lab}}$ & \textbf{Method} & \textbf{LL} & \textbf{EA} & \textbf{VME} & \textbf{Cov} & \textbf{Width} \\
\midrule
\endhead
\midrule
\multicolumn{8}{r@{}}{\textit{\small Continued on next page}} \\
\endfoot
\bottomrule
\endlastfoot
""" + T["tbl2"] + r"""
\end{longtable}}

\section{Experiment 4: Four Real Cross Continent Shifts and Vitek Causal Test}
\label{sec:ch5_exp4}

Table~\ref{tab:exp4_cc} and Figure~\ref{fig:hinh4} test four real continental shifts: \textit{E.\ coli} between North America and Europe, and \textit{K.\ pneumoniae} between Europe/Americas and Southeast Asia (Vietnam and Thailand). Without threshold regularization (\texttt{NoTau}), narrow European panels cause cutpoint collapse on EU to NA nalidixic acid (\gls{LL} $= -13.85$ nats; four continent mean $-2.289$ nats), and unweighted conformal coverage drops to 76.48\% (nalidixic acid 16.3\%). Combining \texttt{SelfTau} with \texttt{w\_prog\_ess} fixes both problems together:
\begin{itemize}[leftmargin=20pt]
    \item \texttt{SelfTau} improves EU to NA nalidixic acid by $+11.85$ nats (from $-13.85$ to $-1.995$) and raises the four continent average \gls{LL} from $-2.289$ to $-1.355$ nats. It even outperforms \textit{Salmonella} anchored \texttt{SalTau} ($-1.465$ nats, 87.6\% coverage) because it avoids source species cutpoint bias.
    \item \texttt{w\_prog\_ess} lifts four continent two sided conformal coverage from 76.48\% to 90.50\% (nalidixic acid from 16.3\% to 99.9\%).
    \item In Round \texttt{HBA}'s synthetic Vitek card causal experiment, we narrowed wide North American panels to commercial Vitek censoring limits while keeping the exact same genomes and true labels. \texttt{SelfTau} won on 6 out of 6 drugs and increased Essential Agreement by $+8.6$ percentage points, confirming a direct causal effect.
\end{itemize}

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=\textwidth]{hinh_4_cross_continent_selftau.png}
    \caption{Four real continental deployments and the synthetic Vitek panel causal test (Rounds \texttt{HBA} and \texttt{HBB}).}
    \label{fig:hinh4}
\end{figure}

{\footnotesize
\setlength{\tabcolsep}{2.2pt}
\begin{longtable}{@{}L{1.45cm}L{1.95cm}L{3.65cm}ccccc@{}}
\caption{Four real cross continent deployments (\textit{E.\ coli} NA$\leftrightarrow$EU and \textit{K.\ pneumoniae} EU/Am$\leftrightarrow$SEA).}
\label{tab:exp4_cc} \\
\toprule
\textbf{Species} & \textbf{Direction} & \textbf{Method} & \textbf{LL} & \textbf{EA} & \textbf{VME} & \textbf{Cov} & \textbf{Width} \\
\midrule
\endfirsthead
\multicolumn{8}{@{}l}{\textit{\small Table~\thetable\ (continued)}} \\
\toprule
\textbf{Species} & \textbf{Direction} & \textbf{Method} & \textbf{LL} & \textbf{EA} & \textbf{VME} & \textbf{Cov} & \textbf{Width} \\
\midrule
\endhead
\midrule
\multicolumn{8}{r@{}}{\textit{\small Continued on next page}} \\
\endfoot
\bottomrule
\endlastfoot
""" + T["tbl3"] + r"""
\end{longtable}}

\section{Experiment 5: Multi Order Generalization, Temporal Shift, and Modular \texttt{QRDR/Porin}}
\label{sec:ch5_exp5}

To check whether \texttt{UniMIC-ESM2} works far outside \textit{Enterobacterales} and handles both chromosomal point mutations and multi year drift, Rounds \texttt{HBC} and \texttt{HBE} ran three extended benchmarks (Tables~\ref{tab:exp5_hbe} and~\ref{tab:exp5_wilc}, Figures~\ref{fig:hinh5} and~\ref{fig:hinh7}):

\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Modular unsupervised \texttt{QRDR/Porin} extension:} Biological checks confirm that a single \texttt{gyrA\_S83} mutation enriches ciprofloxacin resistance 149 times in \textit{E.\ coli} (from 0.5\% to 74.5\%) and reaches 99.8\% (452 out of 453) in \textit{K.\ pneumoniae}. Appending the eight unsupervised \gls{QRDR} and porin columns improves few shot \gls{LL} on both \textit{E.\ coli} (from $-0.9983$ to $-0.9621$, 26 out of 30 wins, $p=1.40\times 10^{-5}$; ciprofloxacin \gls{VME} $= 0.00\%$, AUROC $= 0.9922$) and \textit{K.\ pneumoniae} (from $-0.8275$ to $-0.7814$, 15 out of 20 wins, $p=7.30\times 10^{-3}$). On future temporal shift (\textit{E.\ coli} $\leq 2012$ predicting 2013 to 2022), \texttt{QRDR/Porin} improves every metric at once: $+0.404$ nats \gls{LL} (from $-1.467$ to $-1.063$), $+4.34$ percentage points \gls{EA} (from 80.0\% to 84.3\%), $+3.70$ percentage points AUROC (from 0.894 to 0.931), and lower \gls{VME} (from 12.6\% to 11.1\%). On future \textit{K.\ pneumoniae} (2011 to 2016), \gls{LL} rises $+0.102$ nats and \gls{EA} climbs from 69.5\% to 73.2\%.
    \item \textbf{Expanded 6 drug \gls{WHO} Priority 1 \gls{CRAB} \textit{A.\ baumannii} (Order 2, \textit{Moraxellales}):} A model trained purely on \textit{Salmonella} reaches 0.9197 zero shot S/R AUROC on \textit{A.\ baumannii} gentamicin. Across the expanded 6 drug \gls{CRAB} dataset (600 BioSamples, 3,170 MICs, 828 exact reads, 9.2 times larger than Round \texttt{HBC}), \texttt{UniMIC\_SelfTau} ranks first in held out \gls{LL} ($-0.9061$), beating \texttt{GBDT\_Fair} (26 out of 30, $p=4.71\times 10^{-7}$), \texttt{GBDT\_on\_ESM2\_HomGraph} (29 out of 30, $p=1.64\times 10^{-7}$), and \texttt{NoTau} (21 out of 30, $p=2.02\times 10^{-3}$). It reaches 89.86\% coverage, 2.00\% \gls{VME}, 0.9018 overall AUROC, and 0.9045 carbapenem (IMP and MEM) AUROC (3.37\% \gls{VME}).
    \item \textbf{Third bacterial order, \textit{Pseudomonas aeruginosa} (Order 3, \textit{Pseudomonadales}):} Across 500 BioSamples (3,000 MICs, 1,490 exact reads, 78.8\% non US) and 6 anti pseudomonal drugs, \texttt{UniMIC\_SelfTau} ranks first in held out \gls{LL} ($-1.4327$), beating \texttt{GBDT\_Fair} 30 out of 30 ($p=1.86\times 10^{-9}$), \texttt{GBDT\_on\_ESM2} 30 out of 30 ($p=1.86\times 10^{-9}$), \texttt{NoTau} 6 out of 6 drugs ($p=6.91\times 10^{-7}$), and \texttt{Scratch\_LinRaw} 25 out of 30 ($p=4.42\times 10^{-6}$). It also ranks first in AUROC (0.7548) while keeping 91.12\% conformal coverage (4.54\% \gls{VME}). As predicted before running the experiment in hypothesis \texttt{HBE10}, \textit{P.\ aeruginosa} AUROC (0.755) is lower than \textit{A.\ baumannii} (0.902) because \textit{P.\ aeruginosa} relies heavily on non \gls{NDARO} regulatory mechanisms such as \texttt{oprD} loss and \texttt{Mex} efflux derepression.
\end{enumerate}

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=\textwidth]{hinh_5_ml_crossorder_temporal.png}
    \caption[Cross order transfer, ML comparison, and temporal splits (Round HBC)]{Cross order transfer to \textit{A.\ baumannii}, machine learning comparison, and temporal splits across \textit{S.\ enterica}, \textit{E.\ coli}, and \textit{K.\ pneumoniae} (Round \texttt{HBC}).}
    \label{fig:hinh5}
\end{figure}

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=\textwidth]{hinh_7_hbe_extensions.png}
    \caption[Round HBE results: QRDR/Porin, CRAB A. baumannii, and P. aeruginosa]{Round \texttt{HBE} results: modular \gls{QRDR} and porin gains on few shot and temporal splits, 6 drug \gls{CRAB} \textit{A.\ baumannii}, and 3rd order \textit{P.\ aeruginosa} benchmarks.}
    \label{fig:hinh7}
\end{figure}

{\footnotesize
\setlength{\tabcolsep}{2.6pt}
\begin{longtable}{@{}L{2.15cm}L{2.85cm}cccccc@{}}
\caption{Round \texttt{HBE} benchmarks: modular \gls{QRDR} and porin extension, 6 drug \gls{CRAB} \textit{A.\ baumannii}, and 3rd order \textit{P.\ aeruginosa}.}
\label{tab:exp5_hbe} \\
\toprule
\textbf{Regime} & \textbf{Method} & \textbf{LL} & \textbf{EA} & \textbf{VME} & \textbf{Cov} & \textbf{AUROC} & \textbf{F1} \\
\midrule
\endfirsthead
\multicolumn{8}{@{}l}{\textit{\small Table~\thetable\ (continued)}} \\
\toprule
\textbf{Regime} & \textbf{Method} & \textbf{LL} & \textbf{EA} & \textbf{VME} & \textbf{Cov} & \textbf{AUROC} & \textbf{F1} \\
\midrule
\endhead
\midrule
\multicolumn{8}{r@{}}{\textit{\small Continued on next page}} \\
\endfoot
\bottomrule
\endlastfoot
""" + T["tbl6"] + r"""
\end{longtable}}

{\footnotesize
\setlength{\tabcolsep}{3pt}
\begin{longtable}{@{}L{2.6cm}L{3.1cm}cccc@{}}
\caption{Round \texttt{HBE} paired Bootstrap 95\% CI ($B=2,000$) and two sided Wilcoxon signed rank tests.}
\label{tab:exp5_wilc} \\
\toprule
\textbf{Benchmark} & \textbf{Baseline} & \textbf{Wins} & \textbf{\shortstack{Mean\\$\Delta$LL}} & \textbf{\shortstack{95\% Bootstrap\\CI}} & \textbf{\shortstack{Wilcoxon\\$p$}} \\
\midrule
\endfirsthead
\multicolumn{6}{@{}l}{\textit{\small Table~\thetable\ (continued)}} \\
\toprule
\textbf{Benchmark} & \textbf{Baseline} & \textbf{Wins} & \textbf{\shortstack{Mean\\$\Delta$LL}} & \textbf{\shortstack{95\% Bootstrap\\CI}} & \textbf{\shortstack{Wilcoxon\\$p$}} \\
\midrule
\endhead
\midrule
\multicolumn{6}{r@{}}{\textit{\small Continued on next page}} \\
\endfoot
\bottomrule
\endlastfoot
""" + T["tbl6w"] + r"""
\end{longtable}}

\section{Honest Negative Results and Observed Limits}
\label{sec:ch5_negative}

In line with our preregistered ledger (64 passed and 32 failed out of 96 hypotheses), we report four real negative results and limits clearly:
\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Residue attention instability:} In Round \texttt{HAV}, active site attention enrichment for \texttt{MultiDrugResCrossAttnOrdinal} on \texttt{blaCMY-2} swung across three random seeds ($3.17\times$, $0.32\times$, and $0.93\times$). This shows that attention weights should not be treated as proof of biochemical binding.
    \item \textbf{Active learning tail bias:} Hybrid unlabeled active sampling (\texttt{Active\_Hybrid} in Rounds \texttt{HAZ} and \texttt{HBA}) hurt tail log likelihood compared to stratified random sampling by skewing the calibration set.
    \item \textbf{Extreme sequence divergence and \texttt{RF\_Fair} tie on \texttt{Abau6}:} The distant sulfonamide gene \texttt{sul3} ($\cos < 0.85$ to \texttt{sul1} and \texttt{sul2}) did not transfer zero shot. On \texttt{Abau6} (where 5 out of 6 drugs lack a \textit{Salmonella} prior), \texttt{UniMIC\_SelfTau} tied \texttt{RF\_Fair} statistically on \gls{LL} ($-0.9061$ versus $-0.9151$, $p = 0.792$) and had lower point \gls{EA} (59.9\% versus 73.1\%) because class balanced weights favor calibrated tails and low \gls{VME} over majority mode accuracy.
    \item \textbf{Non CDS biological ceiling and multi year drift:} Promoter changes (such as \texttt{ampC} hyper expression in \textit{E.\ coli}) and regulatory efflux shifts in \textit{P.\ aeruginosa} limit what coding sequence models can predict. In addition, multi year clonal turnover lowered unadapted \textit{K.\ pneumoniae} 2011 to 2016 coverage to 83.1\%, which shows why periodic local recalibration is necessary.
\end{enumerate}

\end{document}
"""
    (CH / "5_Numerical_results.tex").write_text(ch5, encoding="utf-8")

    ch6 = r"""\documentclass[../main.tex]{subfiles}
\begin{document}

\section{Summary of Achievements}
\label{sec:ch6_summary}

This Graduation Research II thesis built, formalized, and tested \texttt{UniMIC-ESM2}, a catalog free censored ordinal \gls{MIC} prediction system designed to bridge the gap between single serovar binary benchmarks (You et al., \textit{Engineering} 2025 \cite{you2025sarpllm}) and real hospital genomic surveillance. Across ten consecutive preregistered rounds (from \texttt{HAV} to \texttt{HBE}, 96 hypotheses with 64 passed and 32 failed) and 12 automated verification scripts (\texttt{soat\_ban\_thao\_3.py}, 104 out of 104 exact matches), five main conclusions stand out:

\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Frozen protein graphs remove manual gene to drug tables:} \texttt{ESM-2 150M HomGraph} achieves 2.12\% \gls{VME} (97.88\% resistant sensitivity and 83.05\% confident susceptible clearance), 0.9847 AUROC, 91.51\% coverage, and $-0.9606$ nats \gls{LL} on 10 unseen \textit{Salmonella} serovars. It transfers 4 out of 5 unseen gene families (\texttt{LOFO}) and cuts \gls{VME} by 20 to 23 times relative to fair unweighted trees.
    \item \textbf{Unsupervised core decoupling works across bacterial orders:} \texttt{SelfCoreDecouple} reaches 225 out of 225 (100.0\%) core precision across four target genera and three bacterial orders (\textit{E.\ coli}, \textit{K.\ pneumoniae}, \textit{A.\ baumannii}, and \textit{P.\ aeruginosa}) with zero carbapenemase false positives and zero labels.
    \item \textbf{Source free regularization fixes geographic panel mismatch:} \texttt{SelfTau} prevents narrow panel cutpoint collapse ($+11.85$ nats on EU to NA nalidixic acid and 6 out of 6 wins in the Vitek causal test), while \texttt{w\_prog\_ess} restores four continent conformal coverage from 76.48\% to 90.50\% across wide flat parameter plateaus.
    \item \textbf{The architecture scales to new orders and point mutations:} Evaluated blindly on 26,780 external broth dilution MICs across 4,503 genomes, 5 genera, 3 orders, and 669 RefSeq proteins, \texttt{UniMIC-ESM2} ranks first in held out \gls{LL} on both 6 drug \gls{CRAB} \textit{A.\ baumannii} and 3rd order \textit{P.\ aeruginosa}. Adding eight unsupervised \gls{QRDR} and porin features gains $+0.404$ nats on future 2013 to 2022 \textit{E.\ coli} isolates and reaches 0.00\% ciprofloxacin \gls{VME}.
    \item \textbf{Fast CPU execution and transparent auditing:} The entire training, conformal calibration, and audit pipeline runs on a standard laptop CPU ($0.004$ seconds per antibiotic) without needing GPU fine tuning.
\end{enumerate}

\section{Clinical Positioning and Recommended Hospital Protocol}
\label{sec:ch6_clinical}

Under \gls{FDA} Class II standards for standalone phenotypic \gls{AST} systems ($\text{VME} \leq 1.5\%$ and $\text{EA} \geq 90\%$ across all drugs \cite{hicks2019evaluation}), \texttt{UniMIC-ESM2} should be positioned honestly as a genomic surveillance and uncertainty aware clinical triage tool rather than a standalone replacement for laboratory broth dilution culture. For practical hospital use, we recommend a simple three step workflow:
\begin{enumerate}[leftmargin=20pt]
    \item Run unlabeled \texttt{SelfCoreDecouple} on local surveillance assemblies to isolate native species core loci automatically.
    \item Recalibrate the model whenever 50 newly phenotyped local isolates accumulate, using \texttt{AdaptiveTransfer} and \texttt{SelfTau} to adjust to local clones and test panels.
    \item Report rapid susceptible clearance only when the conservative upper bound satisfies $U_{i,d} \leq S_{\max,d}$, and automatically send any isolate whose 90\% conformal set crosses the clinical breakpoint to confirmatory laboratory \gls{AST}.
\end{enumerate}

\section{Future Research Directions}
\label{sec:ch6_future}

Four clear directions can extend this project further:
\begin{enumerate}[leftmargin=20pt]
    \item \textbf{Non coding promoter and regulatory modeling:} Adding upstream promoter motifs (such as the \textit{E.\ coli} \texttt{ampC} promoter, \texttt{ISAba1} upstream of \texttt{blaADC}/\texttt{blaOXA-51}, and \textit{P.\ aeruginosa} \texttt{oprD}/\texttt{mexR} regulators) to raise accuracy on non fermenting pathogens.
    \item \textbf{Zero shot transfer to newly approved antibiotics:} Pairing the decoupled \texttt{ESM-2 150M} representation with chemical language models (\texttt{ChemBERTa-2}) across larger 25 to 40 drug panels to predict \gls{MIC} distributions for newer beta lactam inhibitor combinations.
    \item \textbf{Direct metagenomic sequencing:} Testing \texttt{UniMIC-ESM2} on partial assemblies from rapid Oxford Nanopore clinical sequencing to cut turnaround time below 6 hours.
    \item \textbf{Prospective multi hospital validation:} Running a paired clinical study across Vietnamese and international hospitals following TRIPOD+AI reporting guidelines \cite{collins2024tripodai}.
\end{enumerate}

\end{document}
"""
    (CH / "6_Conclusions.tex").write_text(ch6, encoding="utf-8")

    app_a = r"""\documentclass[../main.tex]{subfiles}
\begin{document}

\section{Summary of the Ten Preregistered Experimental Rounds (\texttt{HAV} to \texttt{HBE})}
\label{sec:app_rounds}

Every major hypothesis in this project was locked in an immutable \texttt{PREREGISTRATION\_*.md} file before running code and scored automatically by dedicated round scripts (\texttt{hav\_cham.py} through \texttt{hbe\_cham.py}). Table~\ref{tab:app_rounds} summarizes the full 96 test ledger.

\begin{table}[!htbp]
\centering
\caption{Complete ten round preregistered hypothesis ledger (\texttt{HAV} to \texttt{HBE}: 96 falsifiable tests, 64 passed, 32 failed versus 23.55 expected misses).}
\label{tab:app_rounds}
\footnotesize
\setlength{\tabcolsep}{2.8pt}
\begin{tabular}{@{}L{1.3cm}L{3.25cm}cL{2.05cm}L{4.65cm}@{}}
\toprule
\textbf{Round} & \textbf{Core Scientific Focus} & \textbf{Passed / Total} & \textbf{Verifier Script} & \textbf{Key Verified Finding / Negative Result} \\
\midrule
\texttt{HAV} & \texttt{ESM-2} HomGraph, LOFO, ResCrossAttn & 8 / 12 & \texttt{hav\_cham.py} & 4/5 unseen gene family transfer (0/5 baselines); residue attention unstable across seeds \\
\texttt{HAW} & \texttt{ESM-2 150M} scaling + \texttt{w\_prog\_ess} & 7 / 10 & \texttt{haw\_cham.py} & 2.12\% VME on 10 \textit{Salmonella} serovars; \texttt{w\_prog\_ess} fixes Kish ESS collapse \\
\texttt{HAX} & Blind external \textit{E.\ coli} \& \textit{K.\ pn.} & 6 / 10 & \texttt{hax\_cham.py} & Discovered \texttt{blaEC} and \texttt{blaCMY-2} chromosomal core collision \\
\texttt{HAY} & Core masking + few shot adaptation & 6 / 9 & \texttt{hay\_cham.py} & Rescued \textit{E.\ coli} FOX 15$\times$ \& AUG 195$\times$; exposed negative transfer on \textit{K.\ pn.} \\
\texttt{HAZ} & \texttt{SelfCoreDecouple} + \texttt{AdaptiveTransfer} & 7 / 10 & \texttt{haz\_cham.py} & 100\% unsupervised core separation; nested CV shuts off prior 90\% on \textit{K.\ pn.} FOX \\
\texttt{HBA} & \texttt{SelfTau} + 4 continents + Vitek test & 6 / 10 & \texttt{hba\_cham.py} & $+11.85$ nats EU$\rightarrow$NA NAL; 6/6 Vitek wins; \texttt{SelfTau} beats \texttt{SalTau} \\
\texttt{HBB} & Full \texttt{SelfTau} + \texttt{w\_prog\_ess} unification & 4 / 6 & \texttt{hbb\_cham.py} & 4 continent coverage $76.5\% \rightarrow 90.5\%$; $\geq 90.5\%$ across all 6 core regimes \\
\texttt{HBC} & Cross order \textit{A.\ baumannii} + temporal + ML & 6 / 9 & \texttt{hbc\_cham.py} & 0.9197 zero shot cross order AUROC; first on 3 genus temporal splits \\
\texttt{HBD} & Fair unweighted ML + sensitivity plateaus & 6 / 10 & \texttt{hbd\_cham.py} & 20 to 23$\times$ lower VME vs.\ fair trees; flat 16$\times$/7$\times$ sensitivity plateaus \\
\texttt{HBE} & \texttt{QRDR/Porin} + 6 drug CRAB + \textit{P.\ aeruginosa} & 8 / 10 & \texttt{hbe\_cham.py} & $+0.404$ nats temporal \textit{E.\ coli}; 225/225 core precision across 3 orders; first in LL on Order 2 \& 3 \\
\midrule
\textbf{Total} & \textbf{10 Consecutive Preregistered Rounds} & \textbf{64 / 96} & \textbf{12 Suites} & \textbf{32 failed vs.\ 23.55 expected misses; 104/104 \texttt{soat\_ban\_thao\_3.py} PASS} \\
\bottomrule
\end{tabular}
\end{table}

\section{One Command Automated Reproducibility Audit}
\label{sec:app_audit}

Any reviewer or instructor can independently recheck every data cleaning rule (zero BioSample duplicates, 100\% Laboratory Method, 100\% mg/L, 0\% disk diffusion), every result table, every figure CSV, all 96 preregistered ledger rows, and all 12 verification scripts in about 20 seconds on a standard laptop CPU by running:
\begin{lstlisting}[language=bash, caption={Single command automated verification of all 104 manuscript and repository checks.}]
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
