# Supplementary material (draft index, English)

Each item is an existing file in the project; paths are relative to the project root.

**Table S1. Read runs screened.** Every genome whose raw reads were screened, with its group, BioSample and ENA run accession.
`results/ban_thao_q1/phu_luc_S1_luot_doc.csv`

**Table S2. Read-level result for every screened cell.** Missed cells and controls of the first screen (`results/doc_tho_20261222/fg_moi_o.csv`,
`fl_moi_o.csv`), false alarms (`results/doc_tho_20261224/fo_moi_o.csv`), missed cells in allele-carrying external genomes (`fp_moi_o.csv`), and
the classification of every wrong cell of the lookup (`giai_phau_moi_o_sai.csv`). Per-genome family depths are in the `ket_qua*` folders.

**Table S3. The 21 internal missed genomes** with batch, run, neighbour match and read-level result (`results/gr1_era_20261223/bang_21_bo_gen.csv`),
and the external lineage contributions per genome (`fn_tung_bo_gen.csv`).

**Table S4. Discordant genotype twins at the genome level** (`results/doc_tho_20261224/part_c3_doc_lap_console.txt`): pairs, distinct genomes on
each side, and the distance to the nearest opposite-label twin, by drug.

**Table S5. Every preregistered prediction** of the project with confidence, outcome (passed, failed, not a test), preregistration file and
outcome source (`results/du_doan_tat_ca.csv`), with the calibration summary (`results/gr1_audit_20261208/hieu_chinh_console.txt`).

**Text S1. Preregistrations** of the rounds cited in the paper: `results/gr1_residual_20261206/PREREGISTRATION.md` (lineage, batch),
`results/gr1_catalog_20261208/PREREGISTRATION_AR.md`, `PREREGISTRATION_BD.md` (specimen neighbours), `results/doc_tho_20261222/PREREGISTRATION_FG_FH_FJ.md`,
`PREREGISTRATION_FK.md`, `PREREGISTRATION_FL.md` (read screen, length), `results/gr1_era_20261223/PREREGISTRATION_FM_FN.md` (external batch and
lineage), `results/doc_tho_20261224/PREREGISTRATION_FO.md`, `PREREGISTRATION_FP.md` (false alarms, allele-carrying missed cells),
`results/doc_tho_20261225/PREREGISTRATION_FQ_FR.md` (background of sub-single-copy genes, foreign reads), `results/doc_tho_20261226/PREREGISTRATION_FS.md`
(retrospective sequencing and plasmid depth), `results/dong_20261227/PREREGISTRATION_FT.md` (external lineage on the chromosome),
`results/lech_ban_ghi_20261228/PREREGISTRATION_FU_FV.md` (records whose genome contradicts the recorded serovar),
`results/lech_mot_20261229/PREREGISTRATION_FW_FZ.md` (the one-position shift tested on unopened records, MLST, metadata chain, subspecies),
`results/xoay_20261230/PREREGISTRATION_GA_GB.md` and `PREREGISTRATION_GC.md` (neighbour matches, raw reads and susceptibility of the rotated set),
`results/quet_du_an_20261231/PREREGISTRATION_GD.md` (project scan, with its amendment) and `results/trao_20270101/PREREGISTRATION_GE.md` (genes of the six swaps), `results/lang_gieng_kh_20270102/PREREGISTRATION_GF.md` (neighbour
phenotype fit without serovar), `results/quet_csdl_20270103/PREREGISTRATION_GG.md` (database scan) and
`results/kiem_ung_vien_20270104/PREREGISTRATION_GH.md` (tests of three candidates, with an amendment),
`results/z_lang_gieng_20270105/PREREGISTRATION_GI.md` (neighbours of the remaining allele-free genomes),
`results/doi_tac_20270106/PREREGISTRATION_GJ.md` (exchange partners within five runs),
`results/cap_noi_bo_20270107/PREREGISTRATION_GK.md` (complementary internal pairs by specimen number),
`results/csdl_sai_goi_20270108/PREREGISTRATION_GL.md` (wrong calls in discordant records outside the cohorts; amended before any comparison
to add 1,600 further controls),
`results/theo_nam_20270109/PREREGISTRATION_GM.md` (discordance by collection year, project and isolation source),
`results/doi_chieu_gene_20270110/PREREGISTRATION_GN.md` (our gene screen against BV-BRC's own annotation; amended before any agreement
number was computed, to restrict the comparison to NDARO rows),
`results/lang_gieng_csdl_20270111/PREREGISTRATION_GO.md` (whose phenotype the genome of a discordant record fits),
`results/du_an_moi_20270112/PREREGISTRATION_GP.md` (whether PRJNA183848 is an offset incident),
`results/ung_vien_moi_20270113/PREREGISTRATION_GQ.md` (BioSample serovars and raw reads of the candidate records),
`results/lap_lai_du_an_20270114/PREREGISTRATION_GR.md` (replication in PRJNA183847),
`results/co_che_khac_20270115/PREREGISTRATION_GS.md` (a search of BV-BRC's CARD annotation for a mechanism outside the catalogue),
`results/co_them_gi_20270116/PREREGISTRATION_GT.md` (whether the serovar flag adds information beyond gene content),
`results/trong_du_an_20270118/PREREGISTRATION_GV.md` (whether the association holds within projects),
`results/theo_vung_20270120/PREREGISTRATION_GX.md` (whether the internal era effect holds within submitting regions; it discloses
which per-region counts had already been seen) and `results/khoang_tin_20270121/PREREGISTRATION_GY.md` (bootstrap intervals for the
attributable fraction) and `results/protein_doc_tho_20270117/PREREGISTRATION_GU.md` (a protein-level repeat of the read screen,
two of whose four predictions failed). Creation times of all
preregistration files against their first data files are tabulated in `results/ban_thao_q1/THOI_GIAN_TIEN_DANG_KY_VI.md`.

**Text S2. Assembly length of missed genomes versus their genotype twins** (supplementary analysis): internal 16 of 20 shorter, median 10,230 bp
(`results/gr1_era_20261213/ea_sinh_doi_lap_rap.csv`); not replicated pooled in the external cohort, and the allele-free split was chosen after
seeing the data (`results/doc_tho_20261222/fk_hieu_voi_sinh_doi.csv`, `part_doi_chieu_34_console.txt`).

**Text S3. Independent recomputation.** `code/gr1_catalog/verify.py` and its last console (`results/nhiem_sac_the_20270119/verify_console.txt`, 1,328
checks, no mismatch). The fast gene screen was cross-checked against a sliding-window caller in
`results/kiem_gene_nhanh/kiem_console.txt`.

**Code.** All scripts are under `code/`; the figures are drawn by `code/gr1_era/hinh_ban_thao.py` and `hinh_4.py`, and the manuscript is assembled
by `code/gr1_era/ghep_ban_thao.py`.

**Text S4. The public-database rounds in full.** The condensed account in the Results keeps the headline numbers; this section keeps the
rounds, including the predictions that failed and the post hoc checks that an independent audit of the manuscript asked for. Round records,
preregistrations and consoles are in `results/csdl_sai_goi_20270108/` (GL), `results/theo_nam_20270109/` (GM),
`results/doi_chieu_gene_20270110/` (GN), `results/lang_gieng_csdl_20270111/` (GO) and `results/du_an_moi_20270112/` (GP); two independent audits of this section's wording, and the
changes each produced, are recorded with the project files.

Outside the external cohort the association between a discordant record and a wrong call is real but modest (C35). Among 936 public records
with laboratory panels for at least five of the seven drugs, 40 of 180 records whose genome disagreed with the recorded serovar carried at
least one wrong call (22.2 percent), against 98 of 756 matched-serovar controls (13.0 percent): a rate ratio of 1.71, an odds ratio of 1.92,
one-sided p = 0.0017 (Figure 6a). We had preregistered a twofold odds ratio, so the prediction fails on effect size while holding in direction. Dropping
every record of PRJNA292661, PRJNA284276 and PRJNA817369, the three projects whose incidents are described above, leaves 25.0 against 16.0
percent (odds ratio 1.75, p = 0.012; preregistered, held), but that residual association is itself concentrated: dropping PRJNA183848 as well
removes it (19.1 against 17.1 percent, odds ratio 1.15, p = 0.35), while dropping any other single project leaves it intact (post hoc). The
errors also differ in kind. In the discordant group 30 of 102 wrong cells are false alarms against 11 of 124 in controls (odds ratio 4.28,
p = 0.0001; preregistered, held), and because cells within a record are not independent we repeated it at record level, where 15 of 180
discordant records carry a false alarm against 8 of 756 controls (odds ratio 8.5, one-sided p = 1.3 by 10 to the minus 6; post hoc). False
alarms remain the minority of the discordant group's own errors, since 72 of its 102 wrong cells are missed calls; what the comparison shows
is enrichment relative to controls, the direction expected when the sequenced culture carries genes the tested culture lacked. Assembly size
does not differ detectably between the groups (medians 4.84 and 4.87 million 31-mers, Mann-Whitney p = 0.34; post hoc). With the discordance
rate of this population, 407 of 13,080 resolvable non-cohort records, a rough attributable fraction puts the contribution of discordant
records to records with a wrong call at about 2 percent, or 3 percent if the better panel coverage of discordant records is weighted out; the
figure has no confidence interval and rests on the class-level gene rule of this round, which is cruder than the catalogue behind the paper's
own error rates.

The discordance is not disappearing (C34). Across collection years 2010 to 2022 we could not detect a trend (logistic coefficient -0.013 per
year, p = 0.43, 9,087 records), so the preregistered prediction of a decline failed; the yearly rates are far from constant, running from 0.17
percent in 2016 to 5.91 percent in 2019, and they move with which projects submitted in a year rather than with time. In 2021 and 2022 the
rate is 3.11 percent (68 of 2,184; preregistered, held). It is unevenly spread: outside the three projects named, the five projects with the
most discordant records hold 252 of 294 against a permutation mean of 211 (SD 7.2, p = 0.00005; preregistered, held), a statistic dominated by
PRJNA230403, which contributes 166 of those 252 from 5,362 records at 1.36 times the overall rate. Among projects of at least 200 records the
rate runs from none of 328 and 0.21 percent of 1,916 to 6.25 percent of 432 (Figure 6c), and smaller projects reach higher still, 6 of 7 in one case (post
hoc), so the check has a low floor rather than a uniform background. A preregistered prediction that records with a blank isolation source
would be likelier to be discordant failed with the opposite sign; post hoc, that field is near-constant within a project, so the comparison was
between projects and its direction carries no information.

The fast gene screen used in this round agrees with an annotation we did not run (C36). On the 917 of these genomes that BV-BRC annotates, its
NDARO calls and ours agree on 3,666 of 3,668 class cells (99.95 percent; preregistered, held); GN3, that sulfonamide and tetracycline would agree
better than beta-lactams, failed because beta-lactam agreement was complete; GN2, on the direction of the disagreements, was not a test
because only two cells disagreed. Both pipelines read the same BV-BRC assemblies, so this measures agreement between two gene callers on
one input, over four drug classes, not accuracy about the isolates. Both exceptions are sul1 in two genomes carrying the DT104 island, where
the assembly holds one contiguous block of 358 of the allele's 810 k-mer positions, positions 452 to 809, covering the 3' 44 percent of the
gene and ending at the last k-mer position of its contig (post hoc); our half-the-gene rule calls the gene absent and BV-BRC's calls it
present, although BV-BRC's own row reports full identity and coverage for that gene on that assembly, which the public record does not let
us reconcile. Both records are matched-serovar controls genuinely resistant to sulfisoxazole, so an interrupted assembly rather than a
metadata error is the likeliest account of those two missed calls.

Those records split into two kinds, and the harmless kind is the majority (C37). Taking every discriminating cell, a drug where a record
and a record within two run accessions of it disagree on the phenotype, the genome of a discordant record fits its own record's result 478
times and the neighbour's 97 times (Figure 6b): most discordant records still predict their own phenotype, and their error is in the serovar
label, as in the exchanged pairs above. Controls fit themselves 3,133 times against 142 (preregistered, held), so the measurement has no
baseline bias, and the minority that fits a neighbour is four times commoner among discordant records (16.9 against 4.3 percent of
discriminating cells, odds ratio 4.48, p below 0.00001). We had preregistered that discordant records would fit the neighbour more often than
themselves, and that the gap to controls would reach 15 points; both failed, the first in the opposite direction. Counting records rather
than cells depends on the definition: records with at least two discriminating cells, all of which fit a neighbour across every neighbour,
number 9 of 112 discordant against 6 of 550 controls, while records that fit one neighbour on all the cells they share with it, with no floor
on how many, number 12 against 4 (post hoc). Neither set contains the other. Seven
of the nine have genomes carrying no resistance gene, which fit any susceptible record, and requiring a gene-bearing genome and a resistant
matched neighbour leaves 2 of 112 against 2 of 550 (odds ratio 5.0, p = 0.13). Both are among the nine: 590.17313, an offset identified in
round GH, and 590.16236, a record of PRJNA183848. Neither was recovered blind.

One of those projects can be opened further (C38). PRJNA183848 was singled out twice over: among projects with at least 200 resolvable
records it has the highest discordance rate outside the three named projects, 27 of 432, and it holds five of the nine neighbour-fitting
records. It is also the project whose removal dissolves the residual association. We
screened all 442 of its genomes and every preregistered prediction failed: beyond the five records already known there is one further
candidate where a permutation of genomes within the project gives at least that many every time, the six candidates point in four different
directions, the longest chain is two records, and the project's own wrong-call rate, 12.90 percent, matches the 13.0 percent of our controls.
By the reading rule we set before the data, a failed GP1 means we do not call this project an incident. What follows is description only: within the project, discordant records carry a wrong call in 14 of
27 against 43 of 415 matched records (odds ratio 9.32, one-sided p = 4.2 by 10 to the minus 7), and widening the search to ten positions each
way, 8 of 27 discordant records fit some nearby record on every discriminating cell, at distances from minus ten to plus eight, against none
of 100 matched-serovar records of the same project under the same search. A project-level error rate hides this entirely, which is the
argument for checking records rather than averages.

Three further post hoc checks belong here. The rough attributable fraction is 0.0217 using this population's discordance rate (407 of
13,080), 0.0200 using the whole scan's (426 of 14,933) and 0.0299 if the better panel coverage of discordant records is weighted out; none has
a confidence interval, and all rest on the class-level gene rule of these rounds, which is cruder than the catalogue behind the paper's own
error rates. Assembly size does not differ detectably between the groups (medians 4.84 and 4.87 million 31-mers, Mann-Whitney p = 0.34),
although the control maximum, 9.6 million, is nearly twice the discordant maximum. And the five projects holding 252 of the 294 discordant
records outside the three named ones are dominated by one of them, PRJNA230403, which contributes 166 of the 252 from 5,362 records at 1.36
times the overall rate.

Two further checks on those candidate records belong here (C40). Their NCBI BioSample entries, filled in by the submitting laboratory and
independent of BV-BRC, all carry a readable serovar, and in none of the nine does that serovar match the genome rather than the BV-BRC
record, so the error lies upstream of both databases, as in the rotated batch where eight of eight BioSamples were intact. A preregistered
prediction that at least 80 percent of BioSample serovars would match the record failed at seven of nine; post hoc, both exceptions are the
same antigenic formula written with and without the subspecies prefix, so under the normalisation the preregistration specified all nine
agree. Raw reads of the two candidates with the most discriminating cells confirm what their assemblies say: neither carries any resistance
family at 15 reads or more, against single-copy anchors of 380 and 341 reads, so these genomes are gene-free in the sequenced DNA and not
merely in the assembly. That is also why they fit a susceptible neighbour, and why the fitting criterion needs the resistant-neighbour
requirement described above.

Of the preregistered predictions in the public-database and read-level rounds, sixteen failed, and they are listed here because each bounds a claim of
the main text. That the association outside the cohorts would be at least twofold: it was 1.92 as an odds ratio, 1.71 as a rate ratio. That
discordance would fall across collection years: we could detect no trend in either direction. That records with a blank isolation source
would be likelier to be discordant: the sign reversed, and that field turns out to be near-constant within a project, so its direction says
nothing. That our gene calls would agree with an independent annotation better for sulfonamide and tetracycline than for beta-lactams:
beta-lactam agreement was complete. That discordant records would fit a neighbour's phenotype more often than their own: they fit their own
five times more often. That the gap to controls on that measure would reach 15 points: it reached 12.5. All four predictions about
PRJNA183848, where we expected a batch displaced by a fixed step and found none. That at least 80 percent of BioSample serovars would match
the record: seven of nine did, and post hoc both exceptions are the same antigenic formula written two ways, so the shortfall was in our
normalisation code rather than in the data. That at least one BioSample would side with the genome: none did, which is the reading that
places the error upstream of both databases. That at least 15 percent of discordant records in the replication project would fit a
nearby record: 9.5 percent did. That the association would have the same size in every project: a Breslow-Day test rejected a common
odds ratio, which is why we do not report the within-project estimate as a single magnitude. And two predictions of the protein-level repeat
of the read screen: that at least 85 percent of the screened missed cells would show no protein signal for the class, where 24 of 73 did, and
that at most seven cells would show a signal the nucleotide screen had missed, where 49 did. Both failures come from four families that
register in almost every genome including the gene-free negative controls, which is a limit of the measure and is why we do not apply the
reading rule we had fixed for the second prediction.
