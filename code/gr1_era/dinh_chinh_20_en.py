"""Slide dinh chinh dem thu hai muoi (08/12/2026) cho deck 74 toi 78, ban tieng Anh.

Cac cau ve GCN cua GR1 la ve ban da cong bo, dau ra da sup, khong ve kien truc. Nguon: results/gr1_gcn/readout_20261114
(thang 11: collapse_measurements.json, test_evaluation.csv) va results/gr1_era_20261208/part_cn_console.txt.
"""


def slide(prs, blank, body, deck):
    lead = {
        "74": "The slide on the GCN at the rule's budget reads 59 missed resistant genomes as a property of the GR1 GCN.",
        "75": "The slides on what the GCN sees read the GR1 GCN as ranking like five graph summaries and below a lineage lookup.",
        "76": "The within lineage slide reads the GR1 GCN as ranking backwards inside a lineage, at 0.397.",
        "77": "The cross era slide reads the GR1 GCN as ranking backwards inside a lineage across eras too, at 0.454.",
        "78": "The within lineage slide quotes the GR1 GCN at 0.397 for reference.",
    }
    s = blank(prs, "Correction, added on the twentieth night")
    body(s, [lead[deck] + " That holds for the published model only.",
             "I had not read the project's November experiments on the GCN. They show the published model's output had "
             "collapsed: 36 to 41 of the 64 hidden units in its head were dead on every genome, and for three drugs no genome "
             "could reach a probability of 0.5. Adding one normalisation step after pooling lifted the test ROC area from "
             "0.758 to 0.897.",
             "That repaired model ranks correctly inside lineages, 0.661 against 0.397, and beats the lineage lookup. So what "
             "these slides say about the GCN describes the collapsed published model, not the architecture. BW1 to BW4 "
             "had answers on disk already, and they no longer count as tests."], top=1.5, height=5.2)
