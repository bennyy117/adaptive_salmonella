# DECISIONS — Structural DHPS/SMX study

Each decision: what was chosen, alternatives, and why. Autonomous run (no human in the loop).

## D0.1 — What "WT vs mutant folP" means in THIS dataset
**Context.** The repo's prior finding (results/NEWGAP_DARKMATTER.md, fis_dhps_seqclass.csv) is explicit:
sulfonamide (FIS) resistance in this Salmonella dataset is driven by **acquired sul1/sul2 genes**
(51/55 unexplained-R genomes carry a DHPS copy matching sul; copies: sul1×75, sul2×38, sul3×1), **not** by
chromosomal folP point mutations. The data contains no characterized resistance-conferring folP SNP.

**Decision.** Keep the requested framing (WT folP vs a folP point variant) but ground the variant in the
actual data: re-fetch the chromosomal folP (DHPS) copies, build an MSA, and pick the **most frequent real
polymorphism** observed among folP sequences. Whether that polymorphism confers resistance is treated as
**unverified** (the data shows resistance comes from sul, not folP), and this limitation is stated everywhere.
**Rationale.** This fulfils Phase 0 literally ("thống kê đột biến folP có trong dữ liệu … chọn đột biến hay
gặp nhất"), avoids fabricating a resistance mutation, and still gives a clean identical-scaffold WT-vs-point-
mutant pair — the scientifically correct setup for comparing docking scores (same fold, one residue changed).

**Secondary arm (if time allows).** Also contrast native folP vs acquired Sul (sul1/sul2) as the *true*
susceptible-vs-resistant DHPS pair in this data, for context. Lower priority than the point-mutant arm.

(Further decisions appended as phases proceed.)
