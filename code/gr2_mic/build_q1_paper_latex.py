import shutil
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
B3 = ROOT / "results/ban_thao_3_unimic"
ARCH = ROOT / "submission_final_unimic/figures_arch"
REP_BIB = ROOT / "submission_final_unimic/report_latex/reference.bib"
OUT = ROOT / "submission_final_unimic/paper_q1_latex"
FIGS = OUT / "figures"

OUT.mkdir(parents=True, exist_ok=True)
FIGS.mkdir(parents=True, exist_ok=True)


# thoát các ký tự đặc biệt để hiển thị an toàn trong tài liệu latex
def tex_esc(s: str) -> str:
    s = str(s).replace("—", ", ").replace("–", " to ")
    for a, b in [("\\", "\\textbackslash{}"), ("_", "\\_"), ("%", "\\%"), ("&", "\\&"), ("#", "\\#"), ("$", "\\$")]:
        s = s.replace(a, b)
    s = (s.replace("→", "$\\rightarrow$").replace("↔", "$\\leftrightarrow$")
          .replace("≥", "$\\geq$").replace("≤", "$\\leq$").replace("±", "$\\pm$")
          .replace("×", "$\\times$").replace("−", "-").replace("∩", "$\\cap$"))
    return s


# xử lý và định dạng dữ liệu cho phần fmt num
def fmt_num(v, fmt: str = "{:.2f}", suffix: str = "") -> str:
    if pd.isna(v):
        return "N/A"
    return fmt.format(float(v)) + suffix


# sao chép các hình ảnh vào thư mục biên dịch báo cáo
def copy_figures():
    pairs = [
        (ARCH / "fig1_q1_architecture_nature.pdf", "fig1_architecture.pdf"),
        (B3 / "hinh_1_salmonella_lofo.png", "fig2_salmonella_lofo.png"),
        (B3 / "hinh_6_fair_ml_sensitivity.png", "fig3_fair_ml_sensitivity.png"),
        (B3 / "hinh_2_selfcore_decouple.png", "fig4_selfcore_decouple.png"),
        (B3 / "hinh_3_fewshot_curves.png", "fig5_fewshot_curves.png"),
        (B3 / "hinh_4_cross_continent.png", "fig6_cross_continent.png"),
        (B3 / "hinh_5_q1_ml_abau_temporal.png", "fig7_crossorder_temporal.png"),
        (B3 / "hinh_7_qrdr_crab_paer.png", "fig8_qrdr_crab_paer.png"),
    ]
    for src, dst in pairs:
        shutil.copy2(src, FIGS / dst)
    shutil.copy2(REP_BIB, OUT / "references.bib")


# xây dựng và tạo dữ liệu cho phần build tables
def build_tables() -> dict:
    t1 = pd.read_csv(B3 / "bang_1_salmonella_catalog_free.csv")
    rows1 = []
    for _, r in t1.iterrows():
        bold = ("ESM2_150M" in str(r["pipeline"])) or ("UniMIC-ESM2" in str(r["pipeline"]))
        lofo_s = "N/A" if pd.isna(r["lofo_5"]) else tex_esc(r["lofo_5"])
        vals = [
            tex_esc(r["pipeline"]),
            tex_esc(r["catalog"]),
            fmt_num(r["calls"] * 100 if pd.notna(r["calls"]) else r["calls"], "{:.1f}", "\\%"),
            f"{int(r['misses'])} ({r['vme']*100:.2f}\\%)",
            fmt_num(r["cov62"] * 100 if pd.notna(r["cov62"]) else r["cov62"], "{:.2f}", "\\%"),
            fmt_num(r["width"], "{:.2f}"),
            fmt_num(r["ll"], "{:.4f}"),
            lofo_s,
        ]
        if bold:
            vals = [f"\\textbf{{{v}}}" for v in vals]
        rows1.append(" & ".join(vals) + " \\\\")

    t5 = pd.read_csv(B3 / "bang_5_fair_ml_baselines.csv")
    reg_map5 = {
        "Sal10_ZeroShot_Fair": "\\textit{S. enterica} (10 serovars)",
        "E_coli_n100_Fair": "\\textit{E. coli} ($n=100$)",
        "K_pneumoniae_n100_Fair": "\\textit{K. pneumoniae} ($n=100$)",
        "Abau_ZS_GEN_Fair": "\\textit{A. baumannii} ZS GEN",
        "Abau_n100_Fair": "\\textit{A. baumannii} ($n=100$)",
    }
    rows2 = []
    prev_reg = None
    for _, r in t5.iterrows():
        reg = reg_map5.get(str(r["regime"]), tex_esc(r["regime"]))
        if prev_reg is not None and reg != prev_reg:
            rows2.append("\\midrule")
        prev_reg = reg
        bold = ("UniMIC" in str(r["method"])) or ("AdaptiveTransfer" in str(r["method"]))
        vals = [
            reg,
            tex_esc(r["method"]),
            fmt_num(r["ll"], "{:.4f}"),
            fmt_num(r["vme"] * 100 if pd.notna(r["vme"]) else r["vme"], "{:.2f}", "\\%"),
            fmt_num(r["cov"] * 100 if pd.notna(r["cov"]) else r["cov"], "{:.2f}", "\\%"),
            fmt_num(r["auroc"], "{:.4f}"),
            fmt_num(r["f1"], "{:.4f}"),
        ]
        if bold:
            vals = [f"\\textbf{{{v}}}" for v in vals]
        rows2.append(" & ".join(vals) + " \\\\")

    t2 = pd.read_csv(B3 / "bang_2_fewshot_curves.csv")
    keep2 = ["ZeroShot_CoreMask", "Scratch_LinRaw", "Scratch_ESM2_Decoupled_SelfTau", "AdaptiveTransfer_SelfTau"]
    t2s = t2[(t2["method"].isin(keep2)) & (t2["n_lab"].isin([0, 20, 50, 100]))].copy()
    rows3 = []
    prev_sp = None
    for _, r in t2s.iterrows():
        sp = "\\textit{E. coli}" if r["species"] == "E_coli" else "\\textit{K. pn.}"
        if prev_sp is not None and sp != prev_sp:
            rows3.append("\\midrule")
        prev_sp = sp
        bold = r["method"] == "AdaptiveTransfer_SelfTau"
        vals = [
            sp,
            str(int(r["n_lab"])),
            tex_esc(r["method"]),
            fmt_num(r["ll"], "{:.4f}"),
            fmt_num(r["ea"] * 100, "{:.2f}", "\\%"),
            fmt_num(r["vme"] * 100, "{:.2f}", "\\%"),
            fmt_num(r["phu"] * 100, "{:.2f}", "\\%"),
            fmt_num(r["rong"], "{:.2f}"),
        ]
        if bold:
            vals = [f"\\textbf{{{v}}}" for v in vals]
        rows3.append(" & ".join(vals) + " \\\\")

    t3 = pd.read_csv(B3 / "bang_3_cross_continent.csv")
    keep3 = ["AdaptiveTransfer_NoTau_Unw", "AdaptiveTransfer_NoTau_ProgESS",
             "AdaptiveTransfer_SalTau_ProgESS", "AdaptiveTransfer_SelfTau_ProgESS"]
    t3s = t3[t3["method"].isin(keep3)].copy()
    rows4 = []
    prev_dir = None
    for _, r in t3s.iterrows():
        sp = "\\textit{E. coli}" if r["species"] == "E_coli" else "\\textit{K. pn.}"
        if "MEAN" in str(r["direction"]):
            sp = "Mean (4 shifts)"
        d_s = tex_esc(r["direction"])
        if prev_dir is not None and d_s != prev_dir:
            rows4.append("\\midrule")
        prev_dir = d_s
        bold = "SelfTau_ProgESS" in str(r["method"])
        vals = [
            sp,
            d_s,
            tex_esc(r["method"]),
            fmt_num(r["ll"], "{:.4f}"),
            fmt_num(r["ea"] * 100, "{:.2f}", "\\%"),
            fmt_num(r["vme"] * 100, "{:.2f}", "\\%"),
            fmt_num(r["phu"] * 100, "{:.2f}", "\\%"),
            fmt_num(r["rong"], "{:.2f}"),
        ]
        if bold:
            vals = [f"\\textbf{{{v}}}" for v in vals]
        rows4.append(" & ".join(vals) + " \\\\")

    t6 = pd.read_csv(B3 / "bang_6_hbe_extensions.csv")
    reg_map6 = {
        "QRDR_E_coli_n100": "\\textit{E. coli} ($n=100$)",
        "QRDR_K_pneumoniae_n100": "\\textit{K. pn.} ($n=100$)",
        "QRDR_E_coli_Temporal": "\\textit{E. coli} Temporal",
        "QRDR_K_pneumoniae_Temporal": "\\textit{K. pn.} Temporal",
        "Abau6_CRAB_n100": "\\textit{A. baumannii} CRAB (6d)",
        "Paer6_Order3_n100": "\\textit{P. aeruginosa} Order 3 (6d)",
    }
    rows5 = []
    prev_r6 = None
    for _, r in t6.iterrows():
        reg = reg_map6.get(str(r["regime"]), tex_esc(r["regime"]))
        if prev_r6 is not None and reg != prev_r6:
            rows5.append("\\midrule")
        prev_r6 = reg
        bold = ("UniMIC_QRDR" in str(r["method"])) or ("UniMIC_SelfTau" in str(r["method"]))
        vals = [
            reg,
            tex_esc(r["method"]),
            fmt_num(r["ll"], "{:.4f}"),
            fmt_num(r["ea"] * 100, "{:.2f}", "\\%"),
            fmt_num(r["vme"] * 100, "{:.2f}", "\\%"),
            fmt_num(r["cov"] * 100, "{:.2f}", "\\%"),
            fmt_num(r["auroc"], "{:.4f}"),
            fmt_num(r["f1"], "{:.4f}"),
        ]
        if bold:
            vals = [f"\\textbf{{{v}}}" for v in vals]
        rows5.append(" & ".join(vals) + " \\\\")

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
        tbl1="\n".join(rows1),
        tbl2="\n".join(rows2),
        tbl3="\n".join(rows3),
        tbl4="\n".join(rows4),
        tbl5="\n".join(rows5),
        tbl_s1="\n".join(rows_s1),
        tbl_s2="\n".join(rows_s2),
        tbl_s3="\n".join(rows_s3),
    )


# lưu kết quả đầu ra cho phần write manuscript
def write_manuscript():
    copy_figures()
    T = build_tables()

    tex = r"""\documentclass[10pt,twocolumn,a4paper]{article}

\usepackage[utf8]{inputenc}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usepackage[top=1.8cm, bottom=2.0cm, left=1.6cm, right=1.6cm, columnsep=0.6cm]{geometry}
\usepackage{amsmath,amssymb,amsthm}
\usepackage{graphicx}
\usepackage{booktabs}
\usepackage{array}
\usepackage{multirow}
\usepackage{xurl}
\usepackage{xcolor}
\usepackage{enumitem}
\usepackage{fancyhdr}
\usepackage[font=small,labelfont=bf,skip=4pt]{caption}
\usepackage[ruled,vlined,linesnumbered]{algorithm2e}
\usepackage[backend=bibtex,style=ieee,sorting=none]{biblatex}
\addbibresource{references.bib}
\usepackage[colorlinks=true,linkcolor=black,citecolor=black,urlcolor=black]{hyperref}

\graphicspath{{figures/}}
\newcolumntype{L}[1]{>{\raggedright\arraybackslash}p{#1}}
\let\OldUnderscore\_
\renewcommand{\_}{\OldUnderscore\penalty0\hspace{0pt}}

\raggedbottom
\emergencystretch=3em
\tolerance=2000
\hbadness=10000
\setlength{\textfloatsep}{10pt plus 2pt minus 2pt}
\setlength{\intextsep}{9pt plus 2pt minus 2pt}
\setlength{\dbltextfloatsep}{11pt plus 2pt minus 2pt}
\setlength{\dblfloatsep}{9pt plus 2pt minus 2pt}
\renewcommand{\topfraction}{0.90}
\renewcommand{\bottomfraction}{0.90}
\renewcommand{\dbltopfraction}{0.90}
\renewcommand{\textfraction}{0.08}
\renewcommand{\floatpagefraction}{0.75}
\renewcommand{\dblfloatpagefraction}{0.75}

\pagestyle{fancy}
\fancyhf{}
\fancyhead[L]{\footnotesize\textit{UniMIC-ESM2: Drug-Catalog-Free Conformal MIC Prediction Across Orders and Continents}}
\fancyhead[R]{\footnotesize\thepage}
\renewcommand{\headrulewidth}{0.4pt}
\setlength{\headheight}{13pt}

\fancypagestyle{firstpage}{
  \fancyhf{}
  \fancyfoot[C]{\footnotesize\thepage}
  \renewcommand{\headrulewidth}{0pt}
}

\newtheorem{theorem}{Theorem}
\newtheorem{proposition}{Proposition}

\begin{document}

\twocolumn[
\begin{@twocolumnfalse}
\thispagestyle{firstpage}
\noindent{\footnotesize\textbf{ORIGINAL RESEARCH ARTICLE}} \hfill {\footnotesize\textit{Preprint Manuscript (2026)}}
\vspace{4pt}

{\LARGE\bfseries\noindent UniMIC-ESM2: Drug-Catalog-Free Conformal MIC Prediction Across Bacterial Orders and Continents\par}
\vspace{8pt}

\noindent\textbf{Nguyen Bich Loan}\textsuperscript{1,*}, \textbf{Nguyen Hong Quang}\textsuperscript{1}
\vspace{3pt}

\noindent{\small\textsuperscript{1}School of Information and Communication Technology, Hanoi University of Science and Technology (HUST), Hanoi, Vietnam.\\
\textsuperscript{*}Corresponding author: \texttt{loan.nb235966@sis.hust.edu.vn}}
\vspace{8pt}

\noindent\rule{\textwidth}{0.8pt}
\vspace{2pt}
\noindent\textbf{Abstract}\par
\vspace{2pt}
\noindent{\small Predicting quantitative Minimum Inhibitory Concentrations (MICs) directly from bacterial whole genome sequences can accelerate clinical antibiotic selection compared to 24 to 72 hour culture assays. However, existing genomic antimicrobial susceptibility testing (AST) pipelines depend on manually curated gene to drug catalogs that fail on unseen resistance families, collapse quantitative censored measurements into binary labels, suffer false transfer when native chromosomal genes mimic acquired plasmid enzymes, and break calibration across commercial hospital test cards and geographic shifts. We introduce \texttt{UniMIC-ESM2}, a drug catalog free censored ordinal prediction framework that unifies five core components with one optional chromosomal module: (i) a frozen \texttt{ESM-2 150M} centered cosine homology graph with degree normalized max pooling; (ii) source free unsupervised core and accessory decoupling (\texttt{SelfCoreDecouple}); (iii) nested cross validated empirical Bayes transfer (\texttt{AdaptiveTransfer}); (iv) a source free ordinal spacing prior (\texttt{SelfTau}) preventing narrow panel cutpoint collapse; (v) prognostic weighted conformal calibration with a Kish effective sample size floor (\texttt{w\_prog\_ess}); and (vi) an optional eight feature unsupervised \texttt{QRDR/Porin} branch. Evaluated blindly across 26,780 deduplicated external broth dilution MICs spanning 4,503 genomes, five genera, three bacterial orders (\textit{Enterobacterales}, \textit{Moraxellales}, and \textit{Pseudomonadales}), and 669 RefSeq proteins, \texttt{UniMIC-ESM2} reaches 2.12\% Very Major Error (VME; 97.88\% resistant sensitivity while clearing 83.05\% of susceptible isolates), 0.9847 AUROC, 91.51\% conformal coverage, and $-0.9606$ nats log likelihood on 10 unseen \textit{Salmonella} serovars, reducing VME by 20 to 23 times relative to fair unweighted tree ensembles while transferring 4 out of 5 unseen gene families. \texttt{SelfCoreDecouple} achieves 225 out of 225 (100.0\%) core precision across four target genera and three orders with zero target labels; \texttt{SelfTau} lifts four continent log likelihood from $-2.289$ to $-1.355$ nats ($+11.85$ nats on nalidixic acid; 6/6 wins in a synthetic Vitek causal test); and \texttt{w\_prog\_ess} restores four continent coverage from 76.48\% to 90.50\%. Appending \texttt{QRDR/Porin} gains $+0.404$ nats on future 2013 to 2022 \textit{E.\ coli} isolates and achieves 0.00\% ciprofloxacin VME, while the unified framework ranks first in held out log likelihood on both 6 drug carbapenem resistant \textit{Acinetobacter baumannii} and third order \textit{Pseudomonas aeruginosa}.}
\vspace{5pt}

\noindent{\small\textbf{Keywords:} antimicrobial resistance; minimum inhibitory concentration; protein language model; censored ordinal regression; conformal prediction; covariate shift; cross order generalization.}
\vspace{2pt}
\noindent\rule{\textwidth}{0.8pt}
\vspace{10pt}
\end{@twocolumnfalse}
]

\section{Introduction}
\label{sec:intro}

Bacterial antimicrobial resistance (AMR) directly caused an estimated 1.27 million deaths and was associated with 4.95 million deaths globally in 2019, with Gram negative pathogens across \textit{Enterobacterales} (\textit{Salmonella enterica}, \textit{Escherichia coli}, and \textit{Klebsiella pneumoniae}), \textit{Moraxellales} (\textit{Acinetobacter baumannii}), and \textit{Pseudomonadales} (\textit{Pseudomonas aeruginosa}) accounting for the majority of severe hospital mortality \cite{murray2022global}. Standard phenotypic antimicrobial susceptibility testing (AST) via broth microdilution provides quantitative Minimum Inhibitory Concentrations (MICs) on a twofold serial dilution ladder, yet requires 24 to 72 hours of laboratory culture before clinicians can narrow empirical therapy.

Whole genome sequencing (WGS) offers a rapid route to susceptibility inference \cite{nguyen2019using}, but existing computational approaches face five structural barriers when moved from retrospective benchmarks into clinical surveillance networks:
\begin{enumerate}[leftmargin=14pt, itemsep=2pt, topsep=3pt]
    \item \textbf{Dependence on manual gene to drug catalogs:} Rule based tools such as ResFinder 4.0 \cite{bortolaia2020resfinder}, CARD \cite{alcock2023card}, and AMRFinderPlus \cite{feldgarden2021amrfinderplus} rely on expert curated mappings from resistance genes to drugs. Discrete gene indicators and DNA $k$-mer trees \cite{nguyen2019using, moradigaravand2018prediction, drouin2019interpretable} cannot link a newly emerging enzyme family (for example, \texttt{blaFOX} or \texttt{cmlA}) to a homologous family observed during training.
    \item \textbf{Binary target collapse and censoring bias:} Recent genomic language model studies such as SARPLLM (You et al., \textit{Engineering} 2025 \cite{you2025sarpllm}) fine tune large text models on single serovar isolates using global $\chi^2$/CMIM filtering and binary Susceptible/Resistant labels. Binary targets discard quantitative MIC resolution, mishandle censored laboratory readouts ($\leq c$ and $> c$, which exceed 90\% of measurements in several hospital panels), risk clonal and feature selection leakage \cite{earle2016identifying, kapoor2023leakage}, and provide no finite sample uncertainty intervals to control Very Major Error (VME, calling a resistant isolate susceptible).
    \item \textbf{Chromosomal core collisions across genera:} Pretrained protein language models (PLMs) such as \texttt{ESM-2} \cite{lin2023esm2} capture structural homology without manual rules, but naive cross species transfer fails when harmless native chromosomal beta lactamases (for example, \texttt{blaEC} present in 95.5\% of \textit{E.\ coli}) share $> 95\%$ embedding similarity with acquired plasmid cephalosporinases (\texttt{blaCMY-2}) \cite{jacoby2009ampc}.
    \item \textbf{Commercial AST panel mismatch across continents:} Hospitals in Europe, North America, and Southeast Asia use different commercial dilution panels (such as Vitek versus Sensititre). When a training card leaves interior dilution bins unobserved due to narrow censoring cutoffs, unregularized cumulative logit models \cite{mccullagh1980regression} collapse unobserved cutpoint gaps to zero, causing severe likelihood failure upon deployment.
    \item \textbf{Covariate shift and non acquired chromosomal mechanisms:} Population shifts across serovars, continents, and years break unweighted conformal prediction coverage \cite{tibshirani2019conformal, angelopoulos2023conformal}, while fluoroquinolone and carbapenem phenotypes also depend on chromosomal point mutations in \textit{gyrA}/\textit{parC} (QRDR) and outer membrane porin truncations (\textit{ompF}/\textit{ompC}) \cite{hooper2015mechanisms, pages2008porins}.
\end{enumerate}

\begin{figure*}[!t]
    \centering
    \includegraphics[width=\textwidth]{fig1_architecture.pdf}
    \caption{\textbf{Overview of the \texttt{UniMIC-ESM2} architecture.} \textbf{a,} Deduplicated WGS assemblies (4,503 external genomes; 669 RefSeq proteins) and censored broth dilution MIC readouts ($=$, $\leq$, $>$; 26,780 external MICs). \textbf{b,} Frozen \texttt{ESM-2 150M} centered cosine homology graph ($\tau_{\text{hom}} = 0.85$), source free unsupervised \texttt{SelfCoreDecouple} severing core to accessory edges (225/225 core precision across four target genera and three orders with zero labels), degree normalized max pooling, and the optional eight feature \texttt{QRDR/Porin} branch. \textbf{c,} Nested 3 fold \texttt{AdaptiveTransfer} with exact censored ordinal negative log likelihood and source free \texttt{SelfTau} spacing regularization ($\lambda_\delta = 2.0$), preventing narrow panel cutpoint collapse. \textbf{d,} Five fold out of fold prognostic density ratio conformal calibration with Kish ESS flooring (\texttt{w\_prog\_ess}, $\rho_{\min} = 0.15$) producing 90\% prediction intervals $[L, U]$ and conservative susceptible clearance ($U \leq S_{\max}$).}
    \label{fig:arch}
\end{figure*}

Here we present \texttt{UniMIC-ESM2} (Fig.~\ref{fig:arch}), a unified, catalog free, CPU fast ($0.004$ seconds per antibiotic) censored ordinal framework designed to resolve all five barriers without leaking test labels. All algorithmic choices and evaluation criteria were locked prospectively across ten preregistered experimental phases (96 falsifiable hypotheses: 64 passed and 32 failed versus 23.55 prior expected misses) and audited end to end by a single automated reproducibility suite (\texttt{soat\_ban\_thao\_3.py}, 104/104 exact checks).

\section{Results}
\label{sec:results}

\subsection{Catalog-Free \textit{Salmonella} Generalization, Unseen Gene Transfer, and Fair ML Decomposition}
\label{sec:res_sal}

We first evaluated \texttt{UniMIC-ESM2} blindly on 10 held out \textit{Salmonella enterica} serovars (1,663 deduplicated genomes, 14,683 MICs, 9,854 exact readouts, 2,172 resistant isolates, 0 serovar overlap with the 1,677 training genomes) alongside strict Leave One Family Out (LOFO) evaluation across five held out resistance gene families (Table~\ref{tab:sal_lofo}, Fig.~\ref{fig:sal_lofo}).

\begin{table*}[!t]
\centering
\caption{\textbf{Blind external evaluation on 10 unseen \textit{Salmonella} serovars (14,683 MICs; 2,172 resistant) and 5 held out LOFO gene families.} Bold rows highlight our catalog free \texttt{ESM-2 150M} pipelines. N/A denotes metrics not applicable to manual catalog rules or dual model intersections.}
\label{tab:sal_lofo}
\footnotesize
\setlength{\tabcolsep}{5pt}
\begin{tabular}{@{}L{4.8cm}L{2.3cm}cccccc@{}}
\toprule
\textbf{Pipeline} & \textbf{Catalog} & \textbf{Calls} & \textbf{Misses (VME)} & \textbf{Cov (62)} & \textbf{Width} & \textbf{LL (nats)} & \textbf{LOFO} \\
\midrule
""" + T["tbl1"] + r"""
\bottomrule
\end{tabular}
\end{table*}

\begin{figure*}[!t]
    \centering
    \includegraphics[width=0.96\textwidth]{fig2_salmonella_lofo.png}
    \caption{\textbf{Catalog free \textit{Salmonella} performance and strict LOFO transfer.} \textbf{a,} Blind Very Major Error counts across 10 unseen \textit{Salmonella} serovars (2,172 resistant MICs): \texttt{UniMIC-ESM2} matches or outperforms manual gene to drug catalogs using 0\% manual rules. \textbf{b,} Zero shot resistance log odds shift ($\Delta_R$) on five completely held out resistance gene families: frozen \texttt{ESM-2 150M} transfers 4 out of 5 unseen families while discrete linear, amino acid shuffled, and 3-mer baselines transfer 0 out of 5.}
    \label{fig:sal_lofo}
\end{figure*}

Without using any manual gene to drug table, \texttt{UniMIC-ESM2} reduces VME from 3.22\% (70 misses for the manual \texttt{P1a} catalog baseline) to 2.12\% (46/2,172 misses, or 97.88\% resistant sensitivity), improves censored log likelihood (LL) from $-1.0314$ to $-0.9606$ nats, and attains 91.51\% two sided conformal coverage across all 62 evaluation cells with $\geq 20$ exact observations (mean interval width 2.70 dilutions). Crucially, low VME is achieved without trivial over calling: 83.05\% (10,390/12,511) of truly susceptible isolates receive a confident susceptible clearance ($U \leq S_{\max}$). Under strict LOFO evaluation, frozen \texttt{ESM-2 150M} transfers 4 out of 5 unseen resistance gene families (\texttt{cmlA} from \texttt{floR}, \texttt{blaFOX} from \texttt{blaCMY}, \texttt{aac(3)-II} from \texttt{aac(3)-VI}, and \texttt{tet(B)} from \texttt{tet(A)}), failing only on the sequence divergent \texttt{sul3} ($\cos < 0.85$ to \texttt{sul1}/\texttt{sul2}), whereas discrete indicators, shuffled \texttt{ESM-2} embeddings, and 3-mer TF-IDF graphs all score 0 out of 5.

To decouple representation gains from ordinal modeling and conformal safety, we benchmarked five fair unweighted machine learning baselines (\texttt{class\_weight=None}: GBDT, Random Forest, MLP, 3-mer GBDT, and \texttt{GBDT\_on\_ESM2\_HomGraph} consuming our exact frozen \texttt{ESM-2 150M} features; Table~\ref{tab:fair_ml}, Fig.~\ref{fig:fair_ml}). Passing our \texttt{ESM-2} homology graph features into unweighted GBDT boosts S/R AUROC by $+7.1$ percentage points (0.9116 to 0.9823), proving standalone representation value. However, without censored ordinal likelihood and conservative conformal upper bounds, unweighted trees suffer 41.7\% to 49.4\% VME (906 to 1,073 missed resistant cases) on unseen \textit{Salmonella} serovars, whereas \texttt{UniMIC-ESM2} cuts VME 20 to 23 fold (2.12\%) while significantly outperforming all five fair ML baselines in held out LL across \textit{Salmonella} (two sided Wilcoxon $p = 2.94\times 10^{-8}$ to $0.0213$), cross genus adaptation (16/16 wins over \texttt{GBDT\_on\_ESM2}, $p = 2.41\times 10^{-17}$), and \textit{A.\ baumannii} ($p = 0.0020$).

\begin{table*}[!t]
\centering
\caption{\textbf{Fair unweighted machine learning comparison across three evaluation regimes.} All tree and neural baselines use \texttt{class\_weight=None} to preserve probability calibration; \texttt{GBDT\_on\_ESM2\_HomGraph} receives our exact frozen \texttt{ESM-2 150M} homology features.}
\label{tab:fair_ml}
\footnotesize
\renewcommand{\arraystretch}{0.92}
\setlength{\tabcolsep}{5.5pt}
\begin{tabular}{@{}L{4.2cm}L{4.2cm}ccccc@{}}
\toprule
\textbf{Regime} & \textbf{Method} & \textbf{LL (nats)} & \textbf{VME} & \textbf{Cov} & \textbf{AUROC} & \textbf{F1} \\
\midrule
""" + T["tbl2"] + r"""
\bottomrule
\end{tabular}
\end{table*}

\begin{figure*}[!t]
    \centering
    \includegraphics[width=0.96\textwidth]{fig3_fair_ml_sensitivity.png}
    \caption{\textbf{Fair unweighted machine learning decomposition and hyperparameter stability plateaus.} Left panels compare \texttt{UniMIC-ESM2} against fair unweighted GBDT, RF, MLP, and \texttt{GBDT\_on\_ESM2\_HomGraph}, isolating graph representation gains from ordinal likelihood and conformal safety. Right panels display flat performance plateaus across broad sweeps of \texttt{SelfCoreDecouple} ($\tau_{\text{tight}}, p_{\text{core}}$), \texttt{SelfTau} ($\lambda_\delta \in [0.5, 8.0]$), and \texttt{w\_prog\_ess} ($\rho_{\min} \in [0.05, 0.35]$).}
    \label{fig:fair_ml}
\end{figure*}

\subsection{Unsupervised Core-Accessory Decoupling Across Four Genera and Three Orders}
\label{sec:res_core}

When transferring the \textit{Salmonella} trained homology model zero shot to blind external \textit{E.\ coli} (600 genomes, 3,522 MICs), naive protein similarity collapsed confident susceptible calls on cefoxitin (FOX) to 5.2\% and amoxicillin/clavulanate (AUG) to 0.3\%. Mechanistic inspection traced the collapse to native chromosomal \texttt{blaEC} alleles (present in 95.5\% of \textit{E.\ coli} isolates, normally unexpressed \cite{jacoby2009ampc}), which scored $\cos = 0.954$ against acquired plasmid \texttt{blaCMY-2} and falsely triggered plasmid resistance weights.

\begin{figure*}[!t]
    \centering
    \includegraphics[width=0.96\textwidth]{fig4_selfcore_decouple.png}
    \caption{\textbf{Unsupervised \texttt{SelfCoreDecouple} across four target genera and three bacterial orders.} Without using target MIC labels or source species rules, clustering tightly conserved protein alleles ($\cos \geq 0.97$) occurring in $\geq 80\%$ of unlabeled target genomes isolates native chromosomal core loci with 225/225 (100.0\%) precision and zero carbapenemase false positives, rescuing zero shot \textit{E.\ coli} FOX calls $15\times$ and AUG calls $195\times$.}
    \label{fig:selfcore}
\end{figure*}

\texttt{SelfCoreDecouple} repairs this failure strictly from unlabeled target assemblies (0\% MIC labels). By forming tight embedding clusters ($\cos \geq 0.97$) and flagging clusters present in $\geq 80\%$ of unlabeled target genomes as intrinsic species core loci, then zeroing only cross edges between core and accessory vertices while preserving core self features, \texttt{SelfCoreDecouple} lifts zero shot \textit{E.\ coli} FOX confident calls 15 fold (5.2\% to 77.5\%), lifts AUG calls 195 fold (0.3\% to 50.8\%), and raises six drug mean zero shot coverage from 66.8\% to 80.8\% (Fig.~\ref{fig:selfcore}). Across all four target genera spanning three bacterial orders, \texttt{SelfCoreDecouple} achieves 225 out of 225 (100.0\%) biological precision on native chromosomal genes with zero false positives on acquired plasmid or carbapenemase genes:
\begin{itemize}[leftmargin=12pt, itemsep=1pt, topsep=2pt]
    \item \textit{E.\ coli} (\textit{Enterobacterales}): 10/10 native \texttt{blaEC} alleles (95.5\% prevalence), 0 plasmid false positives.
    \item \textit{K.\ pneumoniae} (\textit{Enterobacterales}): 57/57 native \texttt{blaSHV}, \texttt{blaOKP}, \texttt{blaLEN}, \texttt{fosA}, and \texttt{oqx} loci, 0 false positives on epidemic \texttt{blaKPC} (72\% prevalence), \texttt{blaNDM-1}, or \texttt{blaOXA-48}.
    \item \textit{A.\ baumannii} CRAB (\textit{Moraxellales}): 70/70 native \texttt{blaADC} (37) and \texttt{blaOXA-51} (33) alleles, 0/131 false positives on acquired \texttt{blaOXA-23}, \texttt{blaOXA-24}, or \texttt{blaNDM}.
    \item \textit{P.\ aeruginosa} (\textit{Pseudomonadales}): 88/88 native chromosomal loci (49 \texttt{blaPDC}, 35 \texttt{blaOXA-50}, 2 \texttt{APH(3')-IIb}, 1 \texttt{FosA}, 1 \texttt{CatB7}), 0 acquired carbapenemase false positives.
\end{itemize}

\subsection{Cross-Genus Few-Shot Adaptation Without Negative Transfer}
\label{sec:res_fewshot}

Hospital \textit{K.\ pneumoniae} (600 genomes, 2,405 MICs, 97.3\% non US including Vietnam and Thailand) exhibits divergent resistance biology relative to \textit{Salmonella}: gentamicin shares \texttt{aac}/\texttt{aad} enzymes, whereas cefoxitin resistance is driven by hospital carbapenemases (\texttt{blaKPC}, \texttt{blaNDM-1}, \texttt{blaOXA-48}) rather than \texttt{blaCMY-2}. Fixed prior transfer therefore induces negative transfer on cefoxitin.

\begin{table*}[!t]
\centering
\caption{\textbf{Cross genus few shot adaptation on \textit{E.\ coli} (6 drugs) and \textit{K.\ pneumoniae} (4 drugs).} Metrics are averaged across five stratified splits for $n_{\text{lab}} \in \{0, 20, 50, 100\}$ labeled target genomes.}
\label{tab:fewshot}
\footnotesize
\setlength{\tabcolsep}{5pt}
\begin{tabular}{@{}L{1.8cm}cL{4.8cm}ccccc@{}}
\toprule
\textbf{Species} & $n_{\text{lab}}$ & \textbf{Method} & \textbf{LL (nats)} & \textbf{EA ($\pm 1$)} & \textbf{VME} & \textbf{Cov} & \textbf{Width} \\
\midrule
""" + T["tbl3"] + r"""
\bottomrule
\end{tabular}
\end{table*}

\begin{figure*}[!t]
    \centering
    \includegraphics[width=0.96\textwidth]{fig5_fewshot_curves.png}
    \caption{\textbf{Cross genus few shot learning curves ($n_{\text{lab}} \in \{0, 20, 50, 100, 200\}$).} \texttt{AdaptiveTransfer\_SelfTau} combines \texttt{SelfCoreDecouple} with nested 3 fold CV prior selection, cutting \textit{K.\ pneumoniae} VME tenfold at $n=20$ and preventing negative transfer across every drug.}
    \label{fig:fewshot}
\end{figure*}

By tuning prior scaling and shrinkage $(\alpha_0, \lambda_0)$ strictly inside nested 3 fold cross validation of the labeled target training split, \texttt{AdaptiveTransfer\_SelfTau} retains strong source priors where mechanisms align (mean $\lambda_0 = 5.60$ on \textit{K.\ pneumoniae} gentamicin) while automatically disabling the prior 90\% of the time on \textit{K.\ pneumoniae} cefoxitin, assigning top positive weights to \texttt{blaKPC} ($+2.23$), \texttt{blaNDM-1} ($+1.50$), and \texttt{blaOXA-48} ($+2.05$). With only 20 labeled target genomes (Table~\ref{tab:fewshot}, Fig.~\ref{fig:fewshot}), \texttt{AdaptiveTransfer\_SelfTau} cuts \textit{E.\ coli} VME to 4.41\% (versus 11.06\% for \texttt{Scratch\_LinRaw}) with best LL ($-1.2644$), and reduces \textit{K.\ pneumoniae} VME tenfold from 33.81\% (zero shot) down to 3.30\% at $n=20$ and 1.39\% at $n=50$.

\subsection{Cross-Continent Panel Generalization and Synthetic Vitek Causal Verification}
\label{sec:res_continent}

We evaluated four real continental shifts: \textit{E.\ coli} between North America and Europe (NA$\leftrightarrow$EU) and \textit{K.\ pneumoniae} between Europe/Americas and Southeast Asia (EU/Am$\leftrightarrow$SEA; Table~\ref{tab:continent}, Fig.~\ref{fig:continent}). Without threshold regularization (\texttt{NoTau}), narrow European panels left censor nalidixic acid at $\leq 4$ mg/L, collapsing interior cutpoints and driving EU$\rightarrow$NA nalidixic acid LL to $-13.85$ nats (four continent mean $-2.289$ nats), while unweighted conformal coverage drops to 76.48\% (nalidixic acid 16.3\%).

\begin{table*}[!t]
\centering
\caption{\textbf{Four real cross continent deployments (\textit{E.\ coli} NA$\leftrightarrow$EU and \textit{K.\ pneumoniae} EU/Am$\leftrightarrow$SEA).} \texttt{SelfTau} eliminates narrow panel cutpoint collapse and \texttt{w\_prog\_ess} restores 90\% conformal coverage without target labels.}
\label{tab:continent}
\footnotesize
\setlength{\tabcolsep}{4.5pt}
\begin{tabular}{@{}L{2.2cm}L{2.1cm}L{4.8cm}ccccc@{}}
\toprule
\textbf{Species} & \textbf{Direction} & \textbf{Method} & \textbf{LL (nats)} & \textbf{EA ($\pm 1$)} & \textbf{VME} & \textbf{Cov} & \textbf{Width} \\
\midrule
""" + T["tbl4"] + r"""
\bottomrule
\end{tabular}
\end{table*}

\begin{figure*}[!t]
    \centering
    \includegraphics[width=0.96\textwidth]{fig6_cross_continent.png}
    \caption{\textbf{Cross continent panel shift rescue and synthetic Vitek causal verification.} \texttt{SelfTau} improves EU$\rightarrow$NA nalidixic acid by $+11.85$ nats and beats source anchored \texttt{SalTau} across four continental deployments, while \texttt{w\_prog\_ess} lifts coverage from 76.48\% to 90.50\%. In the synthetic Vitek panel narrowing intervention, \texttt{SelfTau} wins 6 out of 6 drugs ($+8.6$ percentage points EA).}
    \label{fig:continent}
\end{figure*}

Combining source free \texttt{SelfTau} ($\lambda_\delta = 2.0$) with \texttt{w\_prog\_ess} ($\rho_{\min} = 0.15$) resolves both failures simultaneously: EU$\rightarrow$NA nalidixic acid LL rises by $+11.85$ nats ($-13.85$ to $-1.995$), four continent mean LL improves from $-2.289$ to $-1.355$ nats (outperforming \textit{Salmonella} anchored \texttt{SalTau} at $-1.465$ nats because \texttt{SelfTau} avoids cross species cutpoint bias), and two sided coverage recovers from 76.48\% to 90.50\% (nalidixic acid 16.3\% to 99.9\%). To verify causality directly, we conducted a synthetic Vitek panel narrowing intervention holding North American genomes and true labels fixed while artificially censoring training labels to Vitek concentration limits: \texttt{SelfTau} won 6 out of 6 drugs and increased Essential Agreement (EA) by $+8.6$ percentage points.

\subsection{Multi-Order Generalization, Temporal Drift, and Modular QRDR/Porin Extension}
\label{sec:res_multiorder}

To evaluate generalizability across bacterial orders, multi year clonal drift, and non acquired chromosomal mechanisms, we benchmarked three challenging extensions (Table~\ref{tab:multiorder}, Figs.~\ref{fig:temporal} and~\ref{fig:hbe}).

\begin{table*}[!t]
\centering
\caption{\textbf{Multi order generalization, chronological temporal splits, and modular unsupervised \texttt{QRDR/Porin} benchmarks.} Bold rows mark our primary \texttt{UniMIC-ESM2} configurations.}
\label{tab:multiorder}
\footnotesize
\renewcommand{\arraystretch}{0.92}
\setlength{\tabcolsep}{4.5pt}
\begin{tabular}{@{}L{3.5cm}L{3.8cm}cccccc@{}}
\toprule
\textbf{Regime} & \textbf{Method} & \textbf{LL (nats)} & \textbf{EA ($\pm 1$)} & \textbf{VME} & \textbf{Cov} & \textbf{AUROC} & \textbf{F1} \\
\midrule
""" + T["tbl5"] + r"""
\bottomrule
\end{tabular}
\end{table*}

\begin{figure*}[!t]
    \centering
    \includegraphics[width=0.96\textwidth]{fig7_crossorder_temporal.png}
    \caption{\textbf{Cross order transfer to \textit{A.\ baumannii} and chronological temporal splits across three genera.} \texttt{UniMIC-ESM2} achieves 0.9197 zero shot cross order AUROC on \textit{A.\ baumannii} gentamicin and ranks first in held out LL across strict chronological splits spanning 2001 to 2022.}
    \label{fig:temporal}
\end{figure*}

\begin{figure*}[!t]
    \centering
    \includegraphics[width=0.96\textwidth]{fig8_qrdr_crab_paer.png}
    \caption{\textbf{Extended multi order and chromosomal mutation benchmarks.} \textbf{a,} Modular \texttt{QRDR/Porin} gains on few shot and future chronological splits. \textbf{b,} Expanded 6 drug WHO Priority 1 CRAB \textit{A.\ baumannii} (Order 2, 600 BioSamples, 3,170 MICs). \textbf{c,} Third bacterial order \textit{P.\ aeruginosa} (Order 3, 500 BioSamples, 3,000 MICs), showing top LL and AUROC alongside the expected non coding regulatory ceiling.}
    \label{fig:hbe}
\end{figure*}

\textbf{Modular unsupervised \texttt{QRDR/Porin} branch:} Biological verification confirms that a single \texttt{gyrA\_S83} substitution enriches ciprofloxacin resistance 149 fold in \textit{E.\ coli} (0.5\% to 74.5\%) and reaches 99.8\% (452/453) in \textit{K.\ pneumoniae}. Appending the eight unsupervised \texttt{QRDR/Porin} columns improves few shot LL on both \textit{E.\ coli} ($-0.9983$ to $-0.9621$, 26/30 wins, Wilcoxon $p = 1.40\times 10^{-5}$; ciprofloxacin VME $= 0.00\%$, AUROC $= 0.9922$) and \textit{K.\ pneumoniae} ($-0.8275$ to $-0.7814$, 15/20 wins, $p = 7.30\times 10^{-3}$). Under strict temporal shift (\textit{E.\ coli} $\leq 2012$ predicting 2013 to 2022), \texttt{QRDR/Porin} improves every metric simultaneously: $+0.404$ nats LL ($-1.467$ to $-1.063$), $+4.34$ pp EA (80.0\% to 84.3\%), $+3.70$ pp AUROC (0.894 to 0.931), and lower VME (12.6\% to 11.1\%). On future \textit{K.\ pneumoniae} (2011 to 2016), LL gains $+0.102$ nats and EA climbs from 69.5\% to 73.2\%.

\textbf{Order 2: 6 drug CRAB \textit{Acinetobacter baumannii} (\textit{Moraxellales}):} A model trained purely on \textit{Salmonella} attains 0.9197 zero shot S/R AUROC on \textit{A.\ baumannii} gentamicin (Fig.~\ref{fig:temporal}). On the expanded 6 drug WHO Priority 1 CRAB cohort (600 BioSamples, 3,170 MICs, 828 exact readouts), \texttt{UniMIC\_SelfTau} ranks first in held out LL ($-0.9061$), outperforming \texttt{GBDT\_Fair} (26/30, $p = 4.71\times 10^{-7}$), \texttt{GBDT\_on\_ESM2\_HomGraph} (29/30, $p = 1.64\times 10^{-7}$), and \texttt{NoTau} (21/30, $p = 2.02\times 10^{-3}$), while achieving 89.86\% coverage, 2.00\% VME, 0.9018 overall AUROC, and 0.9045 carbapenem (IMP, MEM) AUROC (3.37\% VME).

\textbf{Order 3: \textit{Pseudomonas aeruginosa} (\textit{Pseudomonadales}):} Across 500 BioSamples (3,000 MICs, 1,490 exact readouts, 78.8\% non US) and 6 anti pseudomonal drugs, \texttt{UniMIC\_SelfTau} ranks first in held out LL ($-1.4327$), beating \texttt{GBDT\_Fair} 30/30 ($p = 1.86\times 10^{-9}$), \texttt{GBDT\_on\_ESM2} 30/30 ($p = 1.86\times 10^{-9}$), \texttt{NoTau} 6/6 drugs ($p = 6.91\times 10^{-7}$), and \texttt{Scratch\_LinRaw} 25/30 ($p = 4.42\times 10^{-6}$). It also ranks first in AUROC (0.7548) with 91.12\% coverage and 4.54\% VME. As hypothesized prior to testing, \textit{P.\ aeruginosa} AUROC (0.755) sits below \textit{A.\ baumannii} (0.902) due to non coding chromosomal regulatory mechanisms (\texttt{oprD} down regulation and \texttt{Mex} efflux derepression \cite{lister2009paeruginosa}).

\subsection{Sensitivity Plateaus and Transparent Negative Results}
\label{sec:res_sens}

Hyperparameter sweeps across broad operating ranges confirm that our locked defaults ($\tau_{\text{tight}} = 0.97$, $p_{\text{core}} = 0.80$, $\lambda_\delta = 2.0$, $\rho_{\min} = 0.15$) sit inside wide flat stability plateaus (Table~\ref{tab:sens}): all five \texttt{SelfCoreDecouple} settings match to four decimal places; a 16 fold sweep of $\lambda_\delta \in [0.5, 8.0]$ holds four continent LL within $[-1.381, -1.342]$ nats; and a 7 fold sweep of $\rho_{\min} \in [0.05, 0.35]$ holds four continent coverage within $[90.27\%, 90.58\%]$.

\begin{table*}[!t]
\centering
\caption{\textbf{Hyperparameter sensitivity plateaus across \texttt{SelfCoreDecouple}, \texttt{SelfTau}, and \texttt{w\_prog\_ess}.} Locked defaults ($\tau_{\text{tight}}=0.97, p_{\text{core}}=0.80$; $\lambda_\delta=2.0$; $\rho_{\min}=0.15$) lie inside flat, non brittle stability zones.}
\label{tab:sens}
\footnotesize
\setlength{\tabcolsep}{3.5pt}
\begin{tabular}{@{}ccccccccc@{}}
\toprule
\multicolumn{9}{c}{\textbf{(a) \texttt{SelfCoreDecouple} sensitivity across $(\tau_{\text{tight}}, p_{\text{core}})$}} \\
\midrule
$\tau_{\text{tight}}$ & $p_{\text{core}}$ & Sal Core & EC Core & Sal Miss & Sal Cov & EC FOX Calls & EC AUG Calls & EC LL \\
\midrule
""" + T["tbl_s1"] + r"""
\bottomrule
\end{tabular}

\vspace{6pt}
\begin{minipage}[t]{0.46\textwidth}
\centering
\setlength{\tabcolsep}{4pt}
\begin{tabular}{@{}ccccc@{}}
\toprule
\multicolumn{5}{c}{\textbf{(b) \texttt{SelfTau} ($\lambda_\delta$, 4 continents)}} \\
\midrule
$\lambda_\delta$ & 4C LL & EA & Cov & VME \\
\midrule
""" + T["tbl_s2"] + r"""
\bottomrule
\end{tabular}
\end{minipage}\hfill
\begin{minipage}[t]{0.51\textwidth}
\centering
\setlength{\tabcolsep}{3.5pt}
\begin{tabular}{@{}cccccc@{}}
\toprule
\multicolumn{6}{c}{\textbf{(c) \texttt{w\_prog\_ess} ($\rho_{\min}$, 4 continents \& Sal)}} \\
\midrule
$\rho_{\min}$ & 4C Cov & 4C VME & Width & Sal Miss & Sal Cov \\
\midrule
""" + T["tbl_s3"] + r"""
\bottomrule
\end{tabular}
\end{minipage}
\end{table*}

Consistent with our preregistered ledger (64 passed, 32 failed out of 96 tests), we report four real negative results openly: (i) residue level cross attention weights (\texttt{MultiDrugResCrossAttnOrdinal}) on \texttt{blaCMY-2} swung across three random seeds ($3.17\times$, $0.32\times$, and $0.93\times$) and therefore cannot be interpreted as binding site proof; (ii) hybrid unlabeled active sampling (\texttt{Active\_Hybrid}) degraded tail LL relative to stratified random sampling by skewing calibration distributions; (iii) on \textit{A.\ baumannii} CRAB (where 5 of 6 drugs lack a \textit{Salmonella} prior), \texttt{UniMIC\_SelfTau} tied \texttt{RF\_Fair} statistically on LL ($-0.9061$ vs.\ $-0.9151$, $p = 0.792$) and traded majority mode EA (59.9\% vs.\ 73.1\%) for calibrated tail likelihood and low VME; and (iv) unadapted multi year clonal turnover lowered future \textit{K.\ pneumoniae} (2011 to 2016) coverage to 83.1\%, underscoring the need for periodic local recalibration.

\section{Discussion}
\label{sec:discussion}

\texttt{UniMIC-ESM2} demonstrates that pairing frozen protein language model geometry with statistically principled censored ordinal likelihood and shift aware conformal calibration eliminates manual gene to drug catalogs while outperforming both black box tree ensembles and fine tuned LLM benchmarks in safety, calibration, and cross order transfer. Unlike LoRA fine tuning of multi billion parameter text LLMs \cite{you2025sarpllm}, caching 669 frozen \texttt{ESM-2 150M} protein embeddings enables full training, nested cross validation, and conformal calibration in 0.004 seconds per antibiotic on a standard CPU.

The fair unweighted machine learning decomposition (Table~\ref{tab:fair_ml}) clarifies a central methodological lesson for genomic AST: strong discriminative features alone are insufficient for clinical safety. Supplying our \texttt{ESM-2} homology graph to unweighted GBDT boosts AUROC to 0.9823, yet unweighted decision thresholds still miss 41.7\% of resistant isolates because imbalanced binary objectives optimize average accuracy rather than asymmetric clinical risk. Conversely, naive class weighting (\texttt{class\_weight="balanced"}) distorts predicted probabilities and ruins log likelihood. Censored cumulative logit modeling paired with one sided conformal upper bounds resolves this tradeoff directly by reporting rapid susceptible clearance only when $U_{i,d} \leq S_{\max,d}$ and deferring borderline isolates to confirmatory broth microdilution.

With respect to regulatory thresholds (FDA Class II standalone phenotypic AST guidance requiring VME $\leq 1.5\%$ and EA $\geq 90\%$ \cite{hicks2019evaluation}), \texttt{UniMIC-ESM2} should be positioned honestly as an uncertainty aware clinical triage and genomic surveillance system rather than a standalone replacement for laboratory culture. For hospital deployment, we recommend a three step standard operating procedure: (1) execute unlabeled \texttt{SelfCoreDecouple} on local surveillance assemblies to isolate native species core loci; (2) trigger \texttt{AdaptiveTransfer} + \texttt{SelfTau} recalibration whenever 50 newly phenotyped local isolates accumulate; and (3) clear isolates rapidly only when $U_{i,d} \leq S_{\max,d}$ while routing uncertain cases to confirmatory AST. Future extensions should integrate upstream non coding promoter and efflux regulator encoders (such as \textit{E.\ coli} \texttt{ampC} promoters, \texttt{ISAba1} upstream of \texttt{blaADC}/\texttt{blaOXA-51}, and \textit{P.\ aeruginosa} \texttt{oprD}/\texttt{mexR}), pair decoupled protein graphs with chemical encoders for novel beta lactam inhibitor combinations, and validate prospectively on rapid Nanopore assemblies following TRIPOD+AI \cite{collins2024tripodai} and DOME-ML \cite{walsh2021dome} guidelines.

\section{Methods}
\label{sec:methods}

\subsection{Multi-Order Dataset Curation and Hygiene}
\label{sec:meth_data}

All genomes and laboratory broth dilution MIC records were curated from the Bacterial and Viral Bioinformatics Resource Center (BV-BRC \cite{olson2023bvbrc}; Table~\ref{tab:dataset}). Four automated hygiene invariants were enforced prior to any splitting: (i) 100.0\% \texttt{evidence == "Laboratory Method"}; (ii) 100.0\% \texttt{measurement\_unit == "mg/L"}; (iii) 0\% disk diffusion or computational records; and (iv) global NCBI \texttt{BioSample} deduplication across all five genera (0 duplicate BioSamples across train and test splits). Automated NDARO specialty gene annotations link each genome to NCBI RefSeq protein sequences (\texttt{WP\_*}) without using any gene to drug lookup table, yielding $P = 669$ unique RefSeq proteins across all cohorts. Each MIC observation is encoded as bin index $j_i \in \{0, \dots, K_d - 1\}$ on the drug specific $\log_2$ twofold dilution ladder $\mathcal{M}_d$ and censoring indicator $k_i \in \{0\text{ ($=$)}, 1\text{ ($\leq$)}, 2\text{ ($>$)}\}$, clamping right censored endpoints to $j_i \leq K_d - 2$.

\begin{table*}[!t]
\centering
\caption{\textbf{Deduplicated multi order genomic AST dataset summary.} All cohorts satisfy 100\% Laboratory Method, 100\% mg/L broth dilution, 0\% disk diffusion, and 0 BioSample overlap.}
\label{tab:dataset}
\footnotesize
\setlength{\tabcolsep}{4pt}
\begin{tabular}{@{}L{3.2cm}L{2.5cm}rrrrL{4.6cm}@{}}
\toprule
\textbf{Cohort / Role} & \textbf{Order} & \textbf{Genomes} & \textbf{MICs} & \textbf{Exact (`=')} & \textbf{Res. (R)} & \textbf{Antibiotics \& Split Design} \\
\midrule
\textit{S.\ enterica} Source Train & \textit{Enterobacterales} & 1,677 & 16,650 & N/A & N/A & 10 drugs, source serovars (train + OOF cal) \\
\midrule
\textit{S.\ enterica} Blind External & \textit{Enterobacterales} & 1,663 & 14,683 & 9,854 & 2,172 & 10 unseen serovars $\times$ 10 drugs (0 overlap) \\
\textit{E.\ coli} Cross Genus & \textit{Enterobacterales} & 600 & 3,522 & 1,394 & 965 & 6 drugs (AMP, AUG, AXO, CIP, FOX, GEN, NAL); NA$\leftrightarrow$EU \\
\textit{K.\ pneumoniae} Cross Genus & \textit{Enterobacterales} & 600 & 2,405 & 375 & 1,422 & 4 drugs (AXO, CIP, FOX, GEN); 97.3\% non US \\
\textit{A.\ baumannii} CRAB (Order 2) & \textit{Moraxellales} & 600 & 3,170 & 828 & 2,216 & 6 CRAB drugs (IMP, MEM, CAZ, TOB, AMK, GEN) \\
\textit{P.\ aeruginosa} (Order 3) & \textit{Pseudomonadales} & 500 & 3,000 & 1,490 & 1,660 & 6 drugs (MEM, IMP, CAZ, FEP, AMK, CIP; 78.8\% non US) \\
\midrule
\textbf{Total Blind External} & \textbf{3 Orders (5 Gen.)} & \textbf{4,503*} & \textbf{26,780} & \textbf{13,941} & \textbf{8,435} & \textbf{669 unique RefSeq proteins in \texttt{ESM-2 150M}} \\
\bottomrule
\multicolumn{7}{@{}L{17.2cm}@{}}{\scriptsize *Includes additional deduplicated \textit{A.\ baumannii} gentamicin and ciprofloxacin genomes in the unified 4,503 BioSample archive.}
\end{tabular}
\end{table*}

\subsection{Frozen ESM-2 150M Centered Homology Graph}
\label{sec:meth_esm2}

Each RefSeq protein sequence $s_u$ (length $L_u$, $u \in \{1, \dots, 669\}$) is embedded once offline via frozen \texttt{facebook\slash esm2\_t30\_150M\_UR50D} (30 layers, $d = 640$ \cite{lin2023esm2}) by mean pooling residue representations excluding special tokens, yielding $\mathbf{E} \in \mathbb{R}^{669 \times 640}$. To remove transformer embedding anisotropy without leaking target proteins, centering is fitted strictly on the training protein index set $\mathcal{I}_{\text{tr}}$ ($|\mathcal{I}_{\text{tr}}| = P_{\text{tr}}$):
\begin{equation}
\boldsymbol{\mu}_{\text{tr}} = \frac{1}{P_{\text{tr}}}\sum_{v \in \mathcal{I}_{\text{tr}}} \mathbf{e}_v, \qquad
\hat{\mathbf{e}}_u = \frac{\mathbf{e}_u - \boldsymbol{\mu}_{\text{tr}}}{\max(\|\mathbf{e}_u - \boldsymbol{\mu}_{\text{tr}}\|_2, 10^{-12})}.
\end{equation}
Centered cosine similarity $C_{u,v} = \hat{\mathbf{e}}_u^\top \hat{\mathbf{e}}_v$ defines the thresholded homology adjacency $[\mathbf{A}_{\text{hom}}]_{u,v} = \mathbb{I}[C_{u,v} \geq \tau_{\text{hom}}]\, C_{u,v}$ with locked threshold $\tau_{\text{hom}} = 0.85$ (far above the shuffled amino acid null 99.5th percentile of $0.35$) and self loops $[\mathbf{A}_{\text{hom}}]_{u,u} = 1.0$. For genome $i$ carrying binary protein set $\mathcal{P}_i = \{u : X_{i,u} = 1\}$, degree normalized max pooling prevents redundant gene copies from inflating risk scores:
\begin{align}
\tilde{X}_{i,v} &= d_v^{-1/2} \max_{u \in \mathcal{P}_i} [\mathbf{A}_{\text{hom}}]_{u,v}, \\
d_v &= \max\!\left(\sum_{u \in \mathcal{I}_{\text{tr}}} [\mathbf{A}_{\text{hom}}]_{u,v},\, 1\right).
\end{align}

\subsection{Source-Free Unsupervised \texttt{SelfCoreDecouple}}
\label{sec:meth_core}

Given centered embeddings $\hat{\mathbf{E}} \in \mathbb{R}^{P \times 640}$ and an unlabeled target binary matrix $\mathbf{X}_{\text{unlab}} \in \{0,1\}^{N_u \times P}$ (zero MIC labels), \texttt{SelfCoreDecouple} forms tight homology connected components using $\cos \geq \tau_{\text{tight}} = 0.97$ (grouping synonymous allelic variants of the same gene such as \texttt{blaEC-5}, \texttt{blaEC-15}, and \texttt{blaEC-18}). For each component $G$, union target prevalence is computed across unlabeled genomes:
\begin{equation}
\text{prev}(G) = \frac{1}{N_u}\sum_{i=1}^{N_u} \max_{u \in G} X^{\text{unlab}}_{i,u}.
\end{equation}
Every protein $u \in G$ with $\text{prev}(G) \geq p_{\text{core}} = 0.80$ receives core indicator $m_{\text{core}}(u) = 1$, and all cross edges between core and accessory vertices are severed while keeping self loops intact:
\begin{equation}
[\mathbf{A}_{\text{dec}}]_{u,v} =
\begin{cases}
0 & u \neq v,\; m_{\text{core}}(u) \neq m_{\text{core}}(v), \\
[\mathbf{A}_{\text{hom}}]_{u,v} & \text{otherwise.}
\end{cases}
\end{equation}

\subsection{Optional Unsupervised \texttt{QRDR/Porin} Branch}
\label{sec:meth_qrdr}

When enabled, eight binary chromosomal features $\mathbf{X}_{\text{qp}} \in \{0,1\}^{N \times 8}$ are extracted unsupervised from four standard BV-BRC protein families: \texttt{PGF\_03272313} (\textit{gyrA}), \texttt{PGF\_00057270} (\textit{parC}), \texttt{PGF\_00027887} (\textit{ompF}/\textit{ompK35}), and \texttt{PGF\_05544637} (\textit{ompC}/\textit{ompK36}). Parsing the conserved catalytic motif \texttt{HPHGD[X1][A/V][V/I/C/S][Y/F][X2]} yields five QRDR indicators (\texttt{gyrA\_S83}, \texttt{gyrA\_D87}, \texttt{gyrA\_dbl}, \texttt{parC\_S80}, \texttt{parC\_E84}). Comparing each isolate's longest porin copy against 85\% of the species unlabeled median intact length ($> 100$ aa) yields three porin loss indicators (\texttt{ompF\_loss}, \texttt{ompC\_loss}, \texttt{porin\_dual\_loss}), concatenated directly to $\mathbf{X}_{\text{ft}} = [\tilde{\mathbf{X}}_{\text{sal}}, \tilde{\mathbf{X}}_{\text{new}}, \mathbf{X}_{\text{qp}}]$.

\subsection{Censored Cumulative Logit, \texttt{AdaptiveTransfer}, and \texttt{SelfTau}}
\label{sec:meth_ordinal}

Cutpoints $\tau_0 < \tau_1 < \dots < \tau_{K-2}$ are parameterized via unconstrained $\boldsymbol{\theta}_\tau = (\tau_0, r_1, \dots, r_{K-2}) \in \mathbb{R}^{K-1}$ with $\tau_k = \tau_0 + \sum_{m=1}^{k}\ln(1 + e^{r_m})$. Let $\eta_i = \mathbf{x}_i^\top \boldsymbol{\beta}$ and $S_{i,k} = \sigma(\tau_k - \eta_i)$ with $S_{i,-1} = 0$ and $S_{i,K-1} = 1$. The observation likelihood respects exact ($k_i=0$), left censored ($k_i=1$), and right censored ($k_i=2$) readouts:
\begin{equation}
p_i =
\begin{cases}
S_{i, j_i} - S_{i, j_i - 1} & k_i = 0, \\
S_{i, j_i} & k_i = 1, \\
1 - S_{i, j_i} & k_i = 2.
\end{cases}
\end{equation}
The full L-BFGS-B \cite{byrd1995lbfgsb} objective combines inverse class weighted censored negative log likelihood with empirical Bayes transfer regularization and source free \texttt{SelfTau} spacing regularization:
\begin{align}
\mathcal{J}(\boldsymbol{\beta}, \boldsymbol{\theta}_\tau) &= -\sum_{i=1}^{N_{\text{tr}}} w_i \ln \max(p_i, 10^{-15}) \nonumber \\
&\quad + \frac{\lambda_0}{2}\|\boldsymbol{\beta}_{\text{sal}} - \alpha_0 \hat{\boldsymbol{\beta}}_{\text{sal}}\|_2^2 + \frac{\lambda_{\text{new}}}{2}\|\boldsymbol{\beta}_{\text{new}}\|_2^2 \nonumber \\
&\quad + \frac{\lambda_{\tau_0}}{2}\tau_0^2 + \frac{\lambda_\delta}{2}\sum_{m=1}^{K-2}\left(r_m - \bar{r}_1\right)^2,
\end{align}
where $\bar{r}_1 = \ln(e - 1)$ satisfies $\operatorname{softplus}(\bar{r}_1) = 1.0$ logit per twofold dilution, locked defaults are $\lambda_{\tau_0} = 0.05$ and $\lambda_\delta = 2.0$, and $(\alpha_0, \lambda_0)$ are selected strictly inside nested 3 fold CV of the labeled target training split. Every analytical gradient passes automated central finite difference verification ($< 10^{-6}$ relative error).

\begin{theorem}[Cutpoint Collapse and \texttt{SelfTau} Recovery]
If an interior bin $j^* \in \{1, \dots, K-2\}$ has no exact observation ($k_i = 0, j_i = j^*$) and no boundary censoring at $j^* - 1$ during training, then unregularized censored NLL attains its infimum as $\Delta_{j^*} = \tau_{j^*} - \tau_{j^*-1} = \operatorname{softplus}(r_{j^*}) \to 0^+$, assigning zero predicted mass to bin $j^*$ on wider test panels ($\ln \hat{P}(Y = j^*) \to -\infty$). Under \texttt{SelfTau} ($\lambda_\delta > 0$), any unobserved spacing parameter has unique stationary point $r_{j^*}^* = \bar{r}_1 = \ln(e-1)$, guaranteeing strictly positive spacing $\Delta_{j^*}^* = 1.0$ logit without requiring a source species template.
\end{theorem}

\subsection{Prognostic Weighted Conformal Calibration (\texttt{w\_prog\_ess})}
\label{sec:meth_conformal}

To guarantee finite sample coverage under covariate shift \cite{tibshirani2019conformal} without high dimensional weight collapse, we map each isolate into a compact $(K+1)$ dimensional prognostic vector $\boldsymbol{\phi}_i = [\eta_i, \hat{P}_{i,0}, \dots, \hat{P}_{i,K-1}] \in \mathbb{R}^{K+1}$ (using 5 fold out of fold predictions inside target adaptation splits to avoid in sample leakage). An L2 regularized logistic domain classifier ($C = 0.5$) separates calibration ($\boldsymbol{\Phi}_{\text{cal}}$) from unlabeled target ($\boldsymbol{\Phi}_{\text{te}}$) features, producing clipped odds density ratios $w_i \in [0.05, 20.0]$. When the Kish Effective Sample Size ratio $\text{ESS}(\mathbf{w}_{\text{cal}})/n_{\text{cal}} = (\sum w_i)^2 / (n_{\text{cal}}\sum w_i^2)$ falls below $\rho_{\min} = 0.15$, 60 step monotonic bisection finds the unique tempering exponent $\beta^* \in (0, 1)$ achieving exact ratio $\rho_{\min}$:
\begin{equation}
\tilde{w}_c = \exp(\beta^* \ln w_c - c_0), \qquad c_0 = \beta^* \max_i \ln w_i,
\end{equation}
which preserves exact ratios $\tilde{w}_c / \tilde{w}_t = (w_c / w_t)^{\beta^*}$ without overflow. At $\alpha = 0.10$, weighted conformal quantiles of the one sided exceedance score $s_i^{(1)} = \sum_{k > j_i} \hat{P}_{i,k}$ and two sided score $s_i^{(2)} = 1 - \hat{P}_{i, j_i}$ yield conservative upper bound $U_t$ (confident susceptible call iff $U_t \leq S_{\max}$) and 90\% prediction interval $\mathcal{C}_{0.90}(t)$.

\subsection{Anti-Leakage Protocol and Statistical Testing}
\label{sec:meth_stats}

All evaluations strictly enforced seven anti leakage barriers aligned with DOME-ML \cite{walsh2021dome} and Kapoor and Narayanan \cite{kapoor2023leakage}: global BioSample deduplication, disjoint serovar/genus/order/continent splits, train only embedding centering ($\mathcal{I}_{\text{tr}}$), nested inner CV hyperparameter selection, 0\% target label access in \texttt{SelfCoreDecouple} and \texttt{w\_prog\_ess}, strict held out or 5 fold out of fold conformal calibration, and chronological year cutoffs. All pairwise LL comparisons report paired bootstrap 95\% confidence intervals ($B = 2,000$ resamples) and two sided Wilcoxon signed rank $p$-values across drug $\times$ split pairs.

\section*{Data and Code Availability}
All curated genomic AST accessions are publicly available from BV-BRC (\url{https://www.bv-brc.org}). The complete source code, frozen \texttt{ESM-2 150M} caching scripts, preregistered ledgers, figure generators, and the one command automated verification script (\texttt{python code/gr2\_mic/soat\_ban\_thao\_3.py}, passing 104/104 checks on CPU) are openly available at \url{https://github.com/bennyy117/adaptive\_salmonella}.

\section*{Acknowledgements}
The authors thank the School of Information and Communication Technology, Hanoi University of Science and Technology (HUST) for academic support, and the BV-BRC, NCBI NDARO, and Meta AI ESM teams for open data and pretrained protein models.

\section*{Competing Interests}
The authors declare no competing financial or non financial interests.

\section*{Author Contributions}
N.B.L. conceived the study, implemented the algorithms, curated the multi order datasets, performed all preregistered evaluations and automated audits, and drafted the manuscript. N.H.Q. supervised the research, guided methodological design and statistical validation, and critically revised the manuscript.

{\small\sloppy\printbibliography}

\end{document}
"""
    (OUT / "manuscript_q1.tex").write_text(tex, encoding="utf-8")
    print(f"Wrote Q1 journal LaTeX manuscript to {OUT / 'manuscript_q1.tex'}")


if __name__ == "__main__":
    write_manuscript()
