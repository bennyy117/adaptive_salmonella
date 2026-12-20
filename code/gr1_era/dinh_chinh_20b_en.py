"""Slide dinh chinh thu hai cua dem thu hai muoi (08/12/2026) cho deck 77 va 78, ban tieng Anh: phan lam sau cua dot CC, CI
va dot CE la tai phat hien. Nguon: results/gr1_newgap_20261206 (console.txt, console2.txt), 06/12/2026.
"""


def slide(prs, blank, body, deck):
    lead = {
        "77": "This deck presents the blaCARB rule for AUG and the streptomycin threshold story as new findings.",
        "78": "This deck presents the external AUG intermediates carrying blaTEM, mostly in Saintpaul, as a new finding.",
    }
    s = blank(prs, "Second correction, added on the twentieth night")
    body(s, [lead[deck] + " They were already on disk.",
             "A sweep of every folder my summaries never cite found the project's notes of 6 December: a three level AUG rule "
             "in which blaCARB alone means intermediate gets 64 of 68 intermediates right, the external intermediates are "
             "blaTEM carriers mostly from Saintpaul, and under the NARMS breakpoint the external streptomycin false alarms fall "
             "from 20 to 13. The streptomycin breakpoint difference was written up on 29 November.",
             "So the post hoc parts of CC and CI are rediscoveries, and CE2 no longer counts as a test. The scored comparisons of "
             "CC1 to CC4 and CI1 were not on disk, so they still count."], top=1.5, height=5.2)
