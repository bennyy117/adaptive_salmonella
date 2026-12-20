# Figures and tables (draft legends, English)

Figures are drawn by `code/gr1_era/hinh_ban_thao.py` (run with the Anaconda interpreter, which has matplotlib); each figure has a data
table with the same name (`hinh_1_data.csv` and so on) so every plotted value can be checked.

**Figure 1. Discordant genotype twins are too far apart to be measurement noise.** Share of discordant pairs of internal genomes with the
same serovar and the same acquired allele set whose MICs differ by two or more doublings. Blue: both cells carry a resistant or susceptible
label (29,906 pairs). Green: one cell of the pair is intermediate, by drug. Orange: expected share if both genomes had the same true MIC
and each measurement were off by one doubling with probability p in each direction. Source: `mo_hinh_nhieu_console.txt`.

**Figure 2. The resistance gene is absent from the sequenced DNA of missed cells, and present, sometimes sub-clonally, in false alarms.** Each dot is one cell (genome and drug). Vertical axis:
read depth of the most abundant gene of the drug's class in the NCBI reference database, relative to the single-copy genes mdsA and mdsB;
cells with no supporting read are drawn in the grey band. Missed cells: resistant label, rule calls susceptible (all 38 internal; the 21
external cells in allele-free genomes). Correct calls: resistant label, rule calls resistant (the 19 positive controls of the first screen
and 190 cells chosen at random in 60 further genomes). Negative controls: susceptible genotype twins of missed genomes. The four internal
missed cells with a gene are amoxicillin clavulanate with blaCARB-2 at or above single-copy depth, which the catalogue does not list for
that drug; two internal negative controls are twins of two of those genomes and carry the same gene. False alarms: resistant call,
susceptible label. For correct calls drawn at random and for false alarms the vertical axis is the depth of the gene that triggered the
call. Sources: `results/doc_tho_20261222/fg_moi_o.csv`, `fl_moi_o.csv`, `results/doc_tho_20261224/fo_moi_o.csv`,
`results/doc_tho_20261225/fq_moi_o.csv`.

**Figure 3. Batch concentration of allele-free resistant genomes is specific internally and confounded externally.** Share of genomes that
carry no acquired resistance allele yet have a resistant label on at least one primary drug, and share of genomes with at least one
false-alarm cell, by whether the genome was sequenced two or more years after collection (BioSample registration internally; earliest public
read run, or assembly date, externally). The same definitions are used in both cohorts (internal: 416 retrospective and 751 prompt genomes;
external: 1,530 and 782). Externally, 86 percent of retrospective genomes were collected before 2015 (`part_fn_hau_nghiem_console.txt`), so
sequencing delay and isolate age cannot be separated there. Sources: `results/doc_tho_20261224/part_theo_lo_console.txt`, `results/gr1_era_20261223/part_fm_fn_console.txt`,
`part_fn_hau_nghiem_console.txt`.

**Table 2. The 21 internal genomes with a missed cell.** Group A carries no gene family of the catalogue for any drug; group B lacks only
the gene for the missed drug. Delay: years from collection to BioSample registration. Run: four runs of consecutive specimen numbers.
Neighbour: a specimen within two numbers whose genotype matches the seven-drug phenotype exactly (round AR). Reads: missed cells with a gene
of the drug's class in the raw reads. Source: `results/gr1_era_20261223/bang_21_bo_gen.csv`.

| group | specimen | year | delay | run | missed drugs | phenotype | neighbour match | reads: cells with gene |
|---|---|---|---|---|---|---|---|---|
| A | 2015AM-0169 | 2015 | 2 | C1 | AMP TET | AST |  | 0 of 2 |
| A | 2015AM-0170 | 2015 | 2 | C1 | AMP TET | AT |  | 0 of 2 |
| A | 2015AM-0171 | 2015 | 2 | C1 | AMP TET | AST |  | 0 of 2 |
| A | 2015AM-0361 | 2015 | 2 | C2 | FIS | SSu |  | 0 of 1 |
| A | 2015AM-0362 | 2015 | 2 | C2 | TET | T |  | 0 of 1 |
| A | 2015AM-1935 | 2015 | 2 |  | AMP | ASGen |  | 0 of 1 |
| A | 2015AM-2808 | 2015 | 2 |  | FIS TET | SSuT |  | 0 of 2 |
| A | 2015AM-3013 | 2015 | 2 |  | AMP CHL FIS TET | ACSSuT | 2015AM-3012 | 0 of 4 |
| A | 2015AM-3278 | 2015 | 2 |  | AMP FIS TET | ASSuT |  | 0 of 3 |
| A | 2015AM-3339 | 2015 | 2 |  | AMP | A |  | 0 of 1 |
| A | 2015AM-3587 | 2015 | 2 |  | AMP FIS | ASu |  | 0 of 2 |
| A | 2016AM-1392 | 2016 | 3 | C3 | AMP | AS |  | 0 of 1 |
| A | 2016AM-1393 | 2016 | 3 | C3 | FIS TET | SSuT |  | 0 of 2 |
| A | 2016AM-2416 | 2016 | 3 | C4 | AMP | A | 2016AM-2415 | 0 of 1 |
| A | 2016AM-2417 | 2016 | 3 | C4 | AMP | A | 2016AM-2415 | 0 of 1 |
| A | 2019AM-3554 | 2019 | 0 |  | AMP AUG AXO CHL FIS FOX TET | ACSSuTAuCxFox | 2019AM-3555 | 0 of 7 |
| B | 2015AM-0658 | 2015 | 2 |  | AUG | ACSSuTAu |  | 1 of 1 |
| B | 2016AM-2553 | 2016 | 0 |  | AUG | ASuAu |  | 1 of 1 |
| B | 2016AM-3908 | 2016 | 3 |  | CHL | ACSSuTAuCxFox |  | 0 of 1 |
| B | 2017AM-2318 | 2017 | 0 |  | AUG | ACSSuAuCxFoxCot |  | 1 of 1 |
| B | 2018AM-2717 | 2018 | 0 |  | AUG | ACSSuTAu |  | 1 of 1 |

**Table 3. Thirteen consecutive runs whose genomes match the serovar recorded for the next run.** Runs of BioProject PRJNA292661 (FDA arm of NARMS, 2012 retail
meat isolates) in run order. Recorded: serovar in the BV-BRC record, identical in the eight BioSamples checked. Genome: type of the assembled genome from its seven-gene
sequence type and chromosomal k-mer profile (IIIa: subspecies *arizonae* by ST869; the one genome of the set tested against the RSK2980 reference, under run SRR3664707, holds 0.80 of its k-mers). Each genome matches the
recorded serovar of the next run, and the last matches the first (13 of 13); it matches its own record once (run 7). Wrong cells: cells
where the gene lookup disagrees with the recorded phenotype (records outside the cohort were not scored). FW1 and FW2 were predicted before
the records were opened. The laboratory MICs of the record of strain N39849 (ampicillin above 32, amoxicillin clavulanate above 32,
ceftriaxone 16, cefoxitin above 32, sulfisoxazole above 256, tetracycline above 32, chloramphenicol 4) match the blaCMY-2, sul2 and tet(A)
of the genome under run SRR3664704, whose own record tested susceptible to every drug tested. Sources: `results/lech_mot_20261229/fw_ena_du_an_console.txt`, `part_fw_hau_nghiem_console.txt`, `part_fw_fz_console.txt`, `verify_console.txt`;
`results/doc_tho_20261224/giai_phau_moi_o_sai.csv`; `results/xoay_20261230/part_gc_console.txt`.

| run | strain | BV-BRC record | recorded | genome (ST) | next run recorded | wrong cells |
|---|---|---|---|---|---|---|
| SRR3664702 | CVM N39589 | 28901.8768 | Infantis | IIIa (869) | IIIa 18:z4,z23:- | 0 |
| SRR3664703 | CVM N39847 | 590.12892 | IIIa 18:z4,z23:- | Heidelberg (15) | Heidelberg | not scored |
| SRR3664704 | CVM N39848 | 590.12893 | Heidelberg | Typhimurium (19) | Typhimurium var. 5- | 5 false alarms |
| SRR3664705 | CVM N39849 | 590.12894 | Typhimurium var. 5- | Enteritidis (11), FW1 | Enteritidis | not scored |
| SRR3664706 | CVM N39850 | 590.12895 | Enteritidis | Heidelberg (15) | Heidelberg | 0 |
| SRR3664707 | CVM N39851 | 590.12896 | Heidelberg | IIIa (869) | IIIa 18:z4,z23:- | 0 |
| SRR3664708 | CVM N39852 | 590.12897 | IIIa 18:z4,z23:- | IIIa (869) | IIIa 18:z4,z23:- | not scored |
| SRR3664709 | CVM N39853 | 590.12898 | IIIa 18:z4,z23:- | Enteritidis (11), FW2 | Enteritidis | not scored |
| SRR3664710 | CVM N39854 | 590.12899 | Enteritidis | Saintpaul (27) | Saintpaul | 2 false alarms |
| SRR3664711 | CVM N39855 | 590.12900 | Saintpaul | Enteritidis (1973) | Enteritidis | 2 misses |
| SRR3664712 | CVM N39856 | 590.12901 | Enteritidis | Kentucky (152) | Kentucky | 0 |
| SRR3664713 | CVM N39857 | 590.12902 | Kentucky | Heidelberg (15) | Heidelberg | 0 |
| SRR3664714 | CVM N39858 | 590.12903 | Heidelberg | Infantis (32) | Infantis (first run) | 0 |

**Table 1. The two cohorts and the errors of the gene lookup (static scoring, catalogue audited on the other cohort).** Source:
`results/ban_thao_q1/bang_1.csv` (`code/gr1_era/part_bang1.py`).

| | Internal | External |
|---|---|---|
| Genomes | 1,167 | 2,518 |
| Serovars | Typhimurium | Anatum 349, Newport 347, Heidelberg 343, Enteritidis 341, Saintpaul 338, Infantis 331, Kentucky 250, Montevideo 219 |
| Collection years | 2015 to 2022 | 1949 to 2024 |
| Primary drugs | 7 | 7 |
| Labelled cells | 8,078 | 12,071 |
| Resistant cells | 921 | 2,143 |
| Genomes without any acquired resistance allele | 915 | 984 |
| Missed cells (rule susceptible, label resistant) | 38 | 54 |
| False-alarm cells (rule resistant, label susceptible) | 11 | 71 |
| Wrong cells, share of labelled cells | 49, 0.61 percent | 125, 1.04 percent |
| Intermediate results | dropped | merged into resistant |

**Figure 4. Anatomy of the residual.** Every wrong cell of the gene lookup in both cohorts (static scoring; 49 internal and 125 external),
split by direction and by what the raw reads show: no known gene of the drug's class; a gene of the class that the catalogue does not list
for that drug; the triggering gene at single-copy depth (0.5 or more relative to mdsA and mdsB); a gene below single-copy depth (partial or
trace); a gene in the reads that the assembly did not call; or reads not screened (no run, or excluded). Sources:
`results/doc_tho_20261224/giai_phau_moi_o_sai.csv`, `hinh_4_data.csv`.

**Figure 5. The rotation: each genome matches the serovar recorded for the next run.** Schematic of the 13 consecutive runs of Table 3
(SRR3664702 to SRR3664714, BioProject PRJNA292661). Upper row: the serovar in the BV-BRC record of each run. Lower row: the type of the
assembled genome, from its seven-gene sequence type and chromosomal k-mer profile. Arrows run from each genome to the record it matches,
which is the record of the next run in 13 of 13 cases, counting the last against the first; a genome matches its own record once (run 7,
where consecutive records carry the same serovar). No random reassignment of the 13 genomes to the 13 records reached 13 matches in 200,000
permutations (post hoc). Abbreviations: Ent *Enteritidis*, Hei *Heidelberg*, Inf *Infantis*, Ken *Kentucky*, Sai *Saintpaul*, Typ
*Typhimurium*, IIIa subspecies *arizonae* (serovar 18:z4,z23:-). Drawn by `code/gr1_era/hinh_5.py`; data `hinh_5_data.csv`. The figure shows
the same 13 runs as Table 3, which adds the strain and record identifiers, sequence types and wrong cells; if the journal limits displays,
Table 3 is the one to move to the supplement.

**Figure 6. Discordant records in the public database: how often they are wrong, whose phenotype their genome fits, and how unevenly they
are spread.** (a) Share of records carrying at least one wrong call, among 180 records outside the external cohort whose genome disagrees
with the recorded serovar and 756 matched-serovar controls, all with laboratory panels for at least five of the seven drugs (rate ratio 1.71,
odds ratio 1.92, one-sided p = 0.0017; preregistered, the twofold bar not met). (b) Discriminating cells, that is drugs where a record and a
record within two run accessions of it disagree, split by whether the genome's genes fit its own record or the neighbour's. Most discordant
cells still fit their own record; the neighbour-fitting share is four times the control share (16.9 against 4.3 percent, odds ratio 4.48,
p below 0.00001). (c) Share of records discordant with their sequence type's serovar, for the 13 projects of the 24,002-genome scan holding at
least 200 resolvable records; blue marks the projects named in the text (A, PRJNA292661; D, PRJNA183848). Projects of fewer than 200 records
reach higher rates and are not drawn. Drawn by `code/gr1_era/hinh_6.py`; data `hinh_6_data.csv`; sources `results/csdl_sai_goi_20270108/`,
`results/lang_gieng_csdl_20270111/`, `results/quet_csdl_20270103/`.

**Figure 7. The same stratified comparison in both cohorts, and what is left of the size estimate.** (a) Odds ratio for carrying a wrong
call, discordant against matched-serovar records, within each of the nine strata of the 936 public records that hold at least five records on
each side: eight BioProjects and one group of records BV-BRC files under no project. (b) Odds ratio for a missed cell in 2015 and 2016 against
2017 to 2022, within each of the seven NARMS submitting regions that have resistant cells in both eras and at least one missed cell, over the
1,167 internal genomes. In both panels the marker area is proportional to the number of records or cells in the stratum, the horizontal line
is a 95 percent Woolf interval, the dashed line is no effect and the solid line is the Mantel-Haenszel estimate. Strata with an empty cell are
drawn with a Haldane-Anscombe correction of 0.5 added to every cell, which is why panel b shows finite values where the console prints an
infinite odds ratio; the pooled estimates and the tests are computed without that correction. The contrast between the panels is the point:
across projects a common odds ratio is rejected and two projects sit apart from the rest, while across regions it is not rejected and every
interval covers the pooled value. (c) The share of public records with a wrong call attributable to discordant records, at the three
prevalences of discordant records we report, with the prevalence held fixed as a census quantity. Blue intervals resample the 936 records,
grey intervals resample whole BioProjects; 20,000 draws each. Every project-level interval crosses zero. Drawn by `code/gr1_era/hinh_7.py`;
data `hinh_7_data.csv`; sources `results/trong_du_an_20270118/`, `results/theo_vung_20270120/`, `results/khoang_tin_20270121/`.
