# Draft inquiry to the FDA CVM NARMS sequencing team (English)

> For the corresponding author to review and send, if they choose. Nothing has been sent. Placeholders in square brackets need the author's
> decision. The facts below are traced in `results/lech_mot_20261229`, `results/xoay_20261230` and `results/quet_du_an_20261231`.

Subject: Possible sample-order offset in thirteen 2012 retail meat isolates of BioProject PRJNA292661

Dear [name or NARMS sequencing team],

We are analysing public NARMS genomes and susceptibility results, and we found a pattern in BioProject PRJNA292661 that we would like to
check with you before we report it.

In thirteen consecutive SRA runs, SRR3664702 to SRR3664714 (strains CVM N39589 and CVM N39847 to CVM N39858, released 22 June 2016), the
assembled genome of each run matches the serovar recorded for the next run, and the genome of the last run matches the first. For example,
the reads deposited for CVM N39850 (recorded as Enteritidis) assemble into a Heidelberg genome (ST15), and CVM N39851, the next run, is
recorded as Heidelberg. The raw reads of the four runs we checked agree with the assemblies, and the susceptibility results follow the same pattern: the genome
deposited for CVM N39848 carries blaCMY-2, sul2 and tet(A), while CVM N39848 tested susceptible to every drug tested and CVM N39849 tested resistant
to ampicillin, amoxicillin-clavulanate, ceftriaxone, cefoxitin, sulfisoxazole and tetracycline. For the eight runs we checked, the links between runs, BioSamples and
recorded serovars in NCBI and ENA are intact, so the offset, if real, arose before submission.

We would be grateful if you could tell us:

1. whether these thirteen isolates were prepared or sequenced together, and in what order;
2. whether the serovar and susceptibility results attached to each record come from the same isolate as the reads deposited under each
   strain name; and
3. whether this set, or the six nearby pairs listed below in which only the serovar labels appear exchanged, has been noted or corrected
   before.

Pairs in which the genome of each run matches the other's recorded serovar, while the resistance genes match each record's own results:
CVM N29354 and N29359; N32762 and N32764; N37919 and N37920; N55860 and N55867; N55863 and N55864; N58646 and N58647.

We would of course acknowledge your help, and we are happy to share our analysis files.

With best regards,

[Name, affiliation, e-mail]
