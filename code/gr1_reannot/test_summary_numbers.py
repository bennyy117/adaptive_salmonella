"""Chep lai cac con so da viet trong SUMMARY_VI.md roi tinh lai tu CSV.

Moi dong: (mo ta, so trong bao cao, so tinh lai). Sai lech qua 5e-5 la hong.

  .venv-string/bin/python code/gr1_reannot/test_summary_numbers.py
"""
from pathlib import Path
import pandas as pd

OUT = Path(__file__).resolve().parents[2] / "results/gr1_reannot_20261120"
R = lambda name: pd.read_csv(OUT / name)


def one(frame, col, **where):
    sub = frame
    for k, v in where.items():
        sub = sub[sub[k] == v]
    assert len(sub) == 1, (where, len(sub))
    return float(sub[col].iloc[0])


def main():
    conc, sens, tr = R("concordance.csv"), R("sensitivity_reannot.csv"), R("transfer_reannot.csv")
    fac, rev, vt = R("factorial_transfer.csv"), R("reverse_transfer.csv"), R("vocab_transfer.csv")
    cost, ko, at = R("vocab_cost_loso.csv"), R("knockout_loso.csv"), R("attack_transfer.csv")
    al, ab, raw = R("attack_loso.csv"), R("attack_broth.csv"), R("attack_raw_space.csv")
    cur, hyb, sw = R("vme_curve_arms.csv"), R("hybrid.csv"), R("attack_seed_sweep.csv")
    fw, few, frag = R("factorial_weights.csv"), R("fewshot_platt.csv"), R("fragility_map.csv")
    loso, excl = R("loso_fis.csv"), R("ant_aadA_exclusivity.csv")
    cm = cur.groupby(["arm", "budget", "drug", "serovar"]).vme.mean().groupby(
        ["arm", "budget"]).mean()
    kom = ko.groupby(["arm", "condition"])[["ap", "vme"]].mean()
    alm = al.groupby(["kind", "condition"])[["ap", "vme", "me"]].mean()
    atm = at.groupby("kind")[["ap", "vme", "me"]].mean()
    abm = ab.groupby(["kind", "condition"]).vme.mean()
    rawm = raw.groupby(["kind", "condition"]).vme.mean()
    hm = hyb.groupby(["test", "kind"])[["ap", "vme", "me"]].mean()
    wide = cost.pivot(index=["drug", "serovar"], columns="arm", values="ap")
    kw = ko[ko.condition == "clean"].pivot(index=["drug", "serovar"], columns="arm", values="ap")
    revb = rev[(rev["labels"] == "broth") & (rev.vocab == "a_full")]
    checks = [
        ("sul cu o ngoai", 0.0475, one(conc, "old", family="sul")),
        ("sul va o ngoai", 0.1978, one(conc, "new", family="sul")),
        ("do nhay FIS cu, moi nhan", 0.2032, one(sens, "sens_all", drug="FIS", features="cu")),
        ("do nhay FIS va, moi nhan", 0.9900, one(sens, "sens_all", drug="FIS", features="va_sul")),
        ("do nhay FIS va, broth", 0.9231, one(sens, "sens_broth", drug="FIS", features="va_sul")),
        ("do nhay CHL sau chu giai lai", 0.4867,
         one(sens, "sens_all", drug="CHL", features="va_moi_ho")),
        ("khoang cach hoc - luat cu", 0.6285, (loso.ap_model_cu - loso.ap_rule_cu).mean()),
        ("khoang cach hoc - luat va", 0.0349, (loso.ap_model_va - loso.ap_rule_va).mean()),
        ("R8 VME giam", 0.1178, (loso.vme_model_cu - loso.vme_model_va).mean()),
        ("VME FIS sul cu du", 0.8213, one(fac, "vme", drug="FIS", annotation="sul_cu", vocab="a_full")),
        ("VME FIS sul va du", 0.6280, one(fac, "vme", drug="FIS", annotation="sul_va", vocab="a_full")),
        ("VME FIS sul cu bo3", 0.0725, one(fac, "vme", drug="FIS", annotation="sul_cu", vocab="b_drop3")),
        ("VME FIS sul va bo3", 0.0386, one(fac, "vme", drug="FIS", annotation="sul_va", vocab="b_drop3")),
        ("w sul va", 6.186, one(fw, "w_causal_max", drug="FIS", annotation="sul_va", vocab="a_full")),
        ("he so chan FIS", -6.921, one(fw, "intercept", drug="FIS", annotation="sul_va", vocab="a_full")),
        ("logit sul mot minh", -0.735,
         one(fw, "causal_alone_logit", drug="FIS", annotation="sul_va", vocab="a_full")),
        ("R6 doi AP", 0.0183, one(tr, "ap", drug="FIS", features="va_sul")
         - one(tr, "ap", drug="FIS", features="cu")),
        ("VME AMP bo3", 0.1457, one(vt, "vme", drug="AMP", arm="b_drop3")),
        ("VME AMP du", 0.4573, one(vt, "vme", drug="AMP", arm="a_full")),
        ("VME tb du", 0.1887, vt[vt.arm == "a_full"].vme.mean()),
        ("VME tb bo3", 0.0593, vt[vt.arm == "b_drop3"].vme.mean()),
        ("VME tb nhan qua", 0.0473, vt[vt.arm == "c_causal"].vme.mean()),
        ("gia AP bo3", 0.0046, (wide.a_full - wide.b_drop3).mean()),
        ("gia AP nhan qua", 0.0546, (wide.a_full - wide.c_causal).mean()),
        ("loai bo: VME sach", 0.1189, kom.loc[("a_full", "clean"), "vme"]),
        ("loai bo: VME mat cot", 0.2607, kom.loc[("a_full", "knockout3"), "vme"]),
        ("loai bo: AP doi", 0.0007, abs(kom.loc[("a_full", "knockout3"), "ap"]
                                        - kom.loc[("a_full", "clean"), "ap"])),
        ("loai bo FIS", 0.7616, ko[(ko.arm == "a_full") & (ko.condition == "knockout3")
                                   & (ko.drug == "FIS")].vme.mean()),
        ("che cot AP", 0.9572, kom.loc[("d_masked", "clean"), "ap"]),
        ("che cot hon nhan qua", 0.0581, (kw.d_masked - kw.c_causal).mean()),
        ("duong cong du 175", 0.2978, cm.loc[("a_full", "175")]),
        ("duong cong du all", 0.1189, cm.loc[("a_full", "all")]),
        ("duong cong nhan qua 175", 0.1950, cm.loc[("c_causal", "175")]),
        ("duong cong che 175", 0.1336, cm.loc[("d_masked", "175")]),
        ("duong cong che all", 0.1282, cm.loc[("d_masked", "all")]),
        ("che cot chuyen VME", 0.0514, atm.loc["masked", "vme"]),
        ("can bang chuyen VME", 0.0650, atm.loc["balanced", "vme"]),
        ("can bang chuyen ME", 0.0075, atm.loc["balanced", "me"]),
        ("khong prior chuyen ME", 0.0137, atm.loc["masked_noprior", "me"]),
        ("khong prior mat cot VME", 0.0930, alm.loc[("masked_noprior", "knockout3"), "vme"]),
        ("can bang ME trong", 0.0582, alm.loc[("balanced", "clean"), "me"]),
        ("broth che mat cot", 0.0671, abm.loc[("masked", "knockout3")]),
        ("broth du mat cot", 0.1541, abm.loc[("full", "knockout3")]),
        ("tho du mat cot", 0.1847, rawm.loc[("full", "knockout3")]),
        ("tho che mat cot", 0.1416, rawm.loc[("masked", "knockout3")]),
        ("hat giong max", 0.1051, sw.vme.max()),
        ("hat giong p>=0.5 max", 0.0480, sw[sw.p >= 0.5].vme.max()),
        ("hat giong p>=0.5 min", 0.0452, sw[sw.p >= 0.5].vme.min()),
        ("nguoc FIS cu all", 0.7629, one(rev, "vme", drug="FIS", target_annotation="sul_cu",
                                         vocab="a_full", labels="all")),
        ("nguoc FIS va all", 0.0100, one(rev, "vme", drug="FIS", target_annotation="sul_va",
                                         vocab="a_full", labels="all")),
        ("nguoc broth tb cu", 0.1965, revb[revb.target_annotation == "sul_cu"].vme.mean()),
        ("nguoc broth tb va", 0.0698, revb[revb.target_annotation == "sul_va"].vme.mean()),
        ("nguoc AXO broth", 0.2857, one(revb, "vme", drug="AXO", target_annotation="sul_va")),
        ("it mau sul va n=10", 0.0392, one(few, "vme_median", features="va_sul", n_target=10)),
        ("do gion qac FIS", 0.2483, one(frag, "d_vme", arm="a_full", drug="FIS", family="qac")),
        ("do gion floR AMP", 0.1078, one(frag, "d_vme", arm="a_full", drug="AMP", family="floR")),
        ("ANT hoac aadA", 0.9888, one(excl, "either", serovar="tat_ca")),
        ("ghep vao Typh VME", 0.0438, hm.loc[("vao_Typhimurium", "hybrid"), "vme"]),
        ("luat vao Typh VME", 0.0438, hm.loc[("vao_Typhimurium", "rule"), "vme"]),
        ("ghep nguoc VME", 0.0241, hm.loc[("ra_ngoai_broth", "hybrid"), "vme"]),
        ("ghep trong VME", 0.0756, hm.loc[("trong_cohort_ngoai", "hybrid"), "vme"]),
        ("luat trong VME", 0.0799, hm.loc[("trong_cohort_ngoai", "rule"), "vme"]),
        ("ghep trong AP", 0.9195, hm.loc[("trong_cohort_ngoai", "hybrid"), "ap"]),
    ]
    three = {"w sul va", "he so chan FIS", "logit sul mot minh"}     # viet 3 chu so
    bad = [(n, a, b) for n, a, b in checks
           if abs(a - float(b)) > (5.1e-4 if n in three else 5.1e-5)]
    for n, a, b in bad:
        print(f"LECH: {n}: bao cao {a}, tinh lai {float(b):.5f}")
    assert not bad, f"{len(bad)} con so lech"
    # trong moi phep chuyen, VME cua ban ghep bang dung VME cua luat o moi thuoc
    for test in ("vao_Typhimurium", "ra_ngoai_broth"):
        sub = hyb[hyb.test == test].pivot(index="drug", columns="kind", values="vme")
        assert (abs(sub.hybrid - sub.rule) < 1e-12).all(), test
    print(f"{len(checks)} con so khop, cong 2 kiem tra 'ghep = luat'")


if __name__ == "__main__":
    main()


def extra():
    """Cac con so cua muc 8 va 8c."""
    u = R("unified_transfer.csv")
    into = u[u.direction == "vao_Typhimurium"]
    m = into.groupby("space")[["ap", "vme"]].mean()
    out = u[(u.direction == "ra_ngoai") & (u["labels"] == "broth")]
    c = R("full_proteome_compare.csv").set_index("family")
    checks = [
        ("U3 tb", 0.0645, m.loc["U-AMR", "vme"]), ("U3 moc", 0.1949, m.loc["hai_pipeline_sul_va", "vme"]),
        ("U3 FIS", 0.0435, one(into, "vme", space="U-AMR", drug="FIS")),
        ("U3 AMP", 0.1457, one(into, "vme", space="U-AMR", drug="AMP")),
        ("moc FIS", 0.6473, one(into, "vme", space="hai_pipeline_sul_va", drug="FIS")),
        ("moc AMP", 0.4724, one(into, "vme", space="hai_pipeline_sul_va", drug="AMP")),
        ("U4", 0.9663, m.loc["U-AMR", "ap"]),
        ("U6", 0.0834, out[out.space == "U-AMR"].vme.mean()),
        ("U6 moc", 0.0460, out[out.space == "hai_pipeline_sul_va"].vme.mean()),
        ("U6 AMP", 0.2637, one(out, "vme", space="U-AMR", drug="AMP")),
        ("bo lot max", 0.0, c.leaked.max()), ("dong thuan min", 0.9956, c.agree_ncbi.min()),
        ("dfrA cu", 0.0037, c.loc["dfrA", "ndaro_old"]), ("dfrA day du", 0.0558, c.loc["dfrA", "full"]),
        ("qnr cu", 0.0086, c.loc["qnr", "ndaro_old"]), ("qnr day du", 0.0244, c.loc["qnr", "full"]),
        ("ant cu", 0.7175, c.loc["ant", "ndaro_old"]), ("ant day du", 0.0214, c.loc["ant", "full"]),
        ("sul day du", 0.1975, c.loc["sul", "full"]), ("sul ncbi", 0.1760, c.loc["sul", "ncbi"]),
    ]
    bad = [(n, a, float(b)) for n, a, b in checks if abs(a - float(b)) > 5.1e-5]
    assert not bad, bad
    assert int(c.agree_ncbi.notna().sum()) == 26 and int(c.leaked.notna().sum()) == 15
    print(f"{len(checks)} con so muc 8 va 8c khop")


if __name__ == "__main__":
    extra()
    r = R("a7_reverse.csv"); n9 = R("a7_ninth_serovar.csv")
    rm = r.groupby("kind")[["ap", "vme"]].mean()
    w = n9.pivot(index=["drug", "serovar"], columns="train", values="ap")
    d = w.them_Typh - w.ngoai
    a7 = [(0.0356, rm.loc["masked", "vme"]), (0.0299, rm.loc["rule", "vme"]),
          (0.0832, rm.loc["causal", "vme"]), (0.9638, rm.loc["masked", "ap"]),
          (0.0659, one(r, "vme", drug="AMP", kind="masked")),
          (0.1978, one(r, "vme", drug="AMP", kind="causal")),
          (0.0513, one(r, "vme", drug="AXO", kind="masked")),
          (0.0038, d.mean()), (0.0013, d.xs("FIS", level="drug").mean())]
    assert all(abs(a - float(b)) < 5.1e-5 for a, b in a7), a7
    assert len(d) == 38
    print(f"{len(a7)} con so muc 8d khop")
    sw = R("a8_seed_sweep.csv"); cp = R("a8_copies.csv"); ax = R("a8_axo.csv").set_index("Unnamed: 0")
    sy = R("a8_symbol_space.csv").groupby(["kind", "direction"])[["vme", "me"]].mean()
    a8 = [(0.0703, sw[sw.p == 0.25].vme_ra.max()), (0.0509, sw[sw.p >= 0.5].vme_vao.max()),
          (0.0520, sw[sw.p >= 0.5].vme_ra.max()), (0.0272, sw[sw.p == 0.75].vme_ra.max()),
          (0.0192, max(cp.vme_vao.max() - cp.vme_vao.min(), cp.vme_ra.max() - cp.vme_ra.min())),
          (0.1213, sy.loc[("full", "vao"), "vme"]), (0.0515, sy.loc[("masked", "vao"), "vme"]),
          (0.1066, sy.loc[("full", "ra"), "vme"]), (0.0704, sy.loc[("masked", "ra"), "vme"]),
          (0.0098, sy.loc[("masked", "ra"), "me"])]
    assert all(abs(a - float(b)) < 5.1e-5 for a, b in a8), a8
    assert abs(float(ax.loc["w_ctxm", "masked"]) - 5.622) < 5.1e-4
    assert abs(float(ax.loc["ctxm_alone", "masked"]) + 0.803) < 5.1e-4
    print(f"{len(a8) + 2} con so muc 8e khop")
    n = R("a9_nine_serovar.csv"); c = R("a9_clean_labels.csv")
    nm, cm_ = n.groupby("arm")[["ap", "vme", "me"]].mean(), c.groupby("arm")[["ap", "vme", "me"]].mean()
    a9 = [(0.0737, nm.loc["rule", "vme"]), (0.1001, nm.loc["full", "vme"]),
          (0.0924, nm.loc["masked", "vme"]), (0.8937, nm.loc["rule", "ap"]),
          (0.9443, nm.loc["full", "ap"]), (0.0320, cm_.loc["rule", "vme"]),
          (0.0634, cm_.loc["full", "vme"]), (0.0504, cm_.loc["masked", "vme"]),
          (0.0378, cm_.loc["masked_p75_c50", "vme"]), (0.9561, cm_.loc["rule", "ap"]),
          (0.9692, cm_.loc["masked", "ap"]), (0.0025, cm_.loc["rule", "me"]),
          (0.1051, n[(n.arm == "rule") & (n.serovar == "Infantis")].vme.mean()),
          (0.2304, n[(n.arm == "full") & (n.serovar == "Infantis")].vme.mean()),
          (0.0483, one(c, "vme", drug="AMP", arm="rule"))]
    assert all(abs(a - float(b)) < 5.1e-5 for a, b in a9), a9
    w = c.pivot(index="drug", columns="arm", values="vme")
    assert (w["rule"] <= w["masked"] + 1e-12).all() and (w["rule"] <= w["full"] + 1e-12).all()
    assert n.groupby("arm").size().eq(45).all()
    print(f"{len(a9)} con so muc 8f khop, luat khong thua o thuoc nao")
    di = R("a9_diag_infantis.csv").set_index("drug"); dm = R("a9_diag_amp_missed.csv")
    assert (di.miss_rule_broth == 0).all()
    assert (int(di.loc["AXO", "miss_rule"]), int(di.loc["AXO", "n_R"]),
            int(di.loc["AXO", "miss_rule_not_broth"]), int(di.loc["AXO", "model_only"])) == (31, 85, 30, 36)
    assert (int(di.loc["CHL", "miss_rule"]), int(di.loc["CHL", "n_R"]),
            int(di.loc["AMP", "model_only"])) == (21, 73, 26)
    assert len(dm) == 14 and int((dm.serovar == "Typhimurium").sum()) == 12
    print("so dem muc 8g khop")
    # ---- 21/11: muc 8h toi 8k
    lf = R("a10_lofo.csv"); lm = lf.groupby("arm").miss.mean()
    ex = {("FIS", "sul"), ("TET", "tet"), ("AUG", "blaCMY"), ("FOX", "blaCMY"), ("AXO", "blaCMY")}
    op = lf[[(d, f) not in ex for d, f in zip(lf.drug, lf.family)]].groupby("arm").miss.mean()
    lo = R("a10_loso.csv"); om = lo.groupby("arm")[["ap", "vme", "me"]].mean()
    c12 = R("a12_clean.csv").groupby("arm")[["ap", "vme", "me"]].mean()
    l12 = R("a12_lofo.csv")
    h = [(0.9829, lm["full"]), (0.9187, lm["masked"]), (0.6171, lm["rf"]),
         (0.4993, lm["collapsed"]), (0.7284, one(lf, "miss", drug="AMP", family="blaTEM", arm="rf")),
         (0.0909, om.loc["rf", "vme"]), (0.0737, om.loc["rule", "vme"]),
         (0.0172, om.loc["rf", "vme"] - om.loc["rule", "vme"]), (0.9422, om.loc["rf", "ap"]),
         (0.0568, c12.loc["rf", "vme"]), (0.0357, c12.loc["cm", "vme"]),
         (0.9678, c12.loc["cm", "ap"]), (0.0032, c12.loc["cm", "me"]),
         (0.0446, c12.loc["collapsed", "vme"]), (0.9698, c12.loc["collapsed", "ap"]),
         (0.1027, c12.loc["collapsed_sach", "vme"]), (0.1582, c12.loc["full_sach", "vme"]),
         (0.9622, c12.loc["full_sach", "ap"]), (0.9708, c12.loc["rf", "ap"]),
         (0.0034, l12[~l12.exclusive].miss.mean()), (0.9030, l12[l12.exclusive].miss.mean())]
    assert all(abs(a - float(b)) < 5.1e-5 for a, b in h), h
    assert abs(op["full"] - 0.97) < 5.1e-3 and abs(op["rf"] - 0.30) < 5.1e-3
    assert lf.groupby("arm").size().eq(11).all() and lo.groupby("arm").size().eq(45).all()
    inf = lo[(lo.serovar == "Infantis") & (lo.drug == "AXO")].set_index("arm").n_miss
    assert (int(inf["full"]), int(inf["rf"]), int(inf["rule"])) == (67, 39, 31)
    hei = lo[(lo.serovar == "Heidelberg") & (lo.drug == "AXO")].set_index("arm").n_miss
    l2 = R("a12_loso.csv")
    hei2 = l2[(l2.serovar == "Heidelberg") & (l2.drug == "AXO")].set_index("arm").n_miss
    assert (int(hei["collapsed"]), int(hei2["cm"]), int(hei2["collapsed_sach"])) == (19, 1, 0)
    print(f"{len(h) + 2} con so muc 8h, 8j khop")
    g = R("a11_groups.csv"); ga = g[g.drug == "AMP"].set_index("group")
    assert [int(ga.loc[x, "n"]) for x in "DCS"] == [12, 187, 968]
    assert [int(ga.loc[x, "len_median"]) for x in "DCS"] == [4844877, 5005276, 4873894]
    assert [int(ga.loc[x, "contig_median"]) for x in "DCS"] == [35, 54, 49]
    assert int(g.ncbi_none.sum()) == int(g.n.sum())
    assert int(one(g, "len_median", drug="TET", group="D")) == 4861009
    assert int(one(g, "len_median", drug="FIS", group="D")) == 4839440
    v11 = R("verdicts_A11.csv").set_index("code")
    assert float(v11.loc["A11.2_MW_p", "value"]) < 1.2e-8
    print("so lieu muc 8i khop")
    sw = R("a13_sweep.csv"); bs = R("a13_bootstrap.csv").set_index("quantity")
    tr = R("a13_transfer.csv").groupby(["direction", "arm"])[["vme", "me", "ap"]].mean()
    ct = R("a13_controls.csv").groupby("arm").vme
    ch = R("a13_chl.csv"); ec = R("a13_explore_train_counts.csv")
    k = [(0.0393, sw[sw.p == 0.25].vme.min()), (0.0484, sw[sw.p == 0.25].vme.max()),
         (0.0350, sw[sw.p >= 0.5].vme.min()), (0.0406, sw[sw.p >= 0.5].vme.max()),
         (0.9667, sw[sw.p >= 0.5].ap.min()), (0.0044, bs.loc["ap_cm_minus_rule", "lo"]),
         (0.0206, bs.loc["ap_cm_minus_rule", "hi"]), (-0.0007, bs.loc["vme_cm_minus_rule", "lo"]),
         (0.0083, bs.loc["vme_cm_minus_rule", "hi"]),
         (0.0381, tr.loc[("vao", "rule"), "vme"]), (0.0375, tr.loc[("vao", "cm"), "vme"]),
         (0.0645, tr.loc[("vao", "full"), "vme"]), (0.9703, tr.loc[("vao", "cm"), "ap"]),
         (0.9570, tr.loc[("vao", "rule"), "ap"]), (0.0299, tr.loc[("ra", "rule"), "vme"]),
         (0.0257, tr.loc[("ra", "cm"), "vme"]), (0.0834, tr.loc[("ra", "full"), "vme"]),
         (0.9649, tr.loc[("ra", "cm"), "ap"]), (0.9311, tr.loc[("ra", "rule"), "ap"]),
         (0.0057, tr.loc[("ra", "cm"), "me"]), (0.0818, ct.mean()["full_co"]),
         (0.0914, ct.mean()["full_tp"]),
         (0.0349, one(ch, "me", serovar="Infantis", arm="cm"))]
    assert all(abs(a - float(b)) < 5.1e-5 for a, b in k), k
    assert int(((sw.vme <= 0.045) & (sw.ap >= 0.9611)).sum()) == 11
    assert (sw[sw.vme > 0.045].p == 0.25).all()
    assert abs(ct.min().min() - 0.068) < 5.1e-4 and abs(ct.max().max() - 0.099) < 5.1e-4
    ty = ec[(ec.serovar == "Typhimurium") & (ec.drug == "CHL")].iloc[0]
    assert int(ty.R_clean) == 31 and abs(ty.prev_clean_ext - 0.054) < 5.1e-4 \
        and abs(ty.prev_all_ext - 0.154) < 5.1e-4
    m = l2[l2.arm == "full_sach"].merge(lo[lo.arm == "full"], on=["drug", "serovar"],
                                        suffixes=("_s", "_f")).set_index(["drug", "serovar"])
    got = [(int(m.loc[x, "n_miss_s"]), int(m.loc[x, "n_miss_f"])) for x in
           [("AMP", "Typhimurium"), ("CHL", "Typhimurium"), ("FIS", "Typhimurium"),
            ("AMP", "Infantis")]]
    assert got == [(90, 29), (59, 5), (38, 9), (5, 30)], got
    print(f"{len(k)} con so muc 8k khop")
    ps = R("a14_positives.csv"); cc = R("a13_controls.csv").groupby("arm").mean(numeric_only=True)
    i5 = R("a15_into.csv"); k5 = R("a15_knockout.csv").groupby(["arm", "condition"]).vme.mean()
    o5 = R("a15_old_sul.csv"); r5 = R("a15_reverse.csv")
    rm5 = r5.groupby("arm")[["vme", "ap"]].mean()
    c12d = R("a12_clean.csv")
    lm_ = [(0.1558, ps.vme.mean()), (0.4167, ps.vme_CHL.mean()), (0.3057, ps.vme_AMP.mean()),
           (0.1795, ps.vme_FIS.mean()), (0.0602, cc.loc["full_co", "vme_CHL"]),
           (0.1609, cc.loc["full_co", "vme_AMP"]), (0.1282, cc.loc["full_co", "vme_FIS"]),
           (0.0463, cc.loc["full_tp", "vme_CHL"]), (0.2506, cc.loc["full_tp", "vme_AMP"]),
           (0.1444, cc.loc["full_tp", "vme_FIS"]),
           (0.4167, one(c12d, "vme", drug="CHL", arm="full_sach")),
           (0.3310, one(c12d, "vme", drug="AMP", arm="full_sach")),
           (0.1741, one(c12d, "vme", drug="FIS", arm="full_sach")),
           (0.0445, i5.vme.min()), (0.0501, i5.vme.max()), (0.9600, i5.ap.min()),
           (0.9657, i5.ap.max()), (0.0011, i5.me.min()), (0.0030, i5.me.max()),
           (0.0438, i5.vme_rule.iloc[0]), (0.9559, i5.ap_rule.iloc[0]),
           (0.0009, i5.me_rule.iloc[0]), (0.0386, i5.vme_FIS.min()), (0.0676, i5.vme_FIS.max()),
           (0.0603, i5.vme_AMP.min()), (0.0804, i5.vme_AMP.max()),
           (0.1033, k5[("cm", "sach")]), (0.1133, k5[("cm", "loai_bo")]),
           (0.1189, k5[("full", "sach")]), (0.2607, k5[("full", "loai_bo")]),
           (0.1208, one(o5, "vme", drug="FIS", arm="cm")), (0.0241, rm5.loc["cm", "vme"]),
           (0.0241, rm5.loc["rule", "vme"]), (0.9434, rm5.loc["cm", "ap"]),
           (0.9404, rm5.loc["rule", "ap"]), (0.0698, rm5.loc["full", "vme"])]
    assert all(abs(a - float(b)) < 5.1e-5 for a, b in lm_), lm_
    assert int(ps.short.iloc[0]) == 16 and int(((i5.vme <= 0.0488) & (i5.ap >= 0.9609)).sum()) == 7
    w5 = r5.pivot(index="drug", columns="arm", values="vme")
    assert (abs(w5["cm"] - w5["rule"]) < 1e-12).all()
    print(f"{len(lm_)} con so muc 8l, 8m khop")
    a16 = R("a16_clean.csv"); m16 = a16.groupby("arm")[["vme", "me", "ap"]].mean()
    st = R("a17_strata.csv"); b17 = R("a17_bootstrap.csv").set_index("quantity")
    no = [(0.0733, m16.loc["bal_sach", "vme"]), (0.0058, m16.loc["bal_sach", "me"]),
          (0.9605, m16.loc["bal_sach", "ap"]), (0.0330, m16.loc["cm_sach", "vme"]),
          (0.0029, m16.loc["cm_sach", "me"]), (0.9634, m16.loc["cm_sach", "ap"]),
          (0.3034, one(a16, "vme", drug="AMP", arm="bal_sach")),
          (0.9655, m16.loc["luat_dem", "ap"]), (0.9678, m16.loc["cm", "ap"]),
          (-0.0022, m16.loc["luat_dem", "ap"] - m16.loc["cm", "ap"]),
          (0.5441, st[st.stratum == "luat_am"].auc.mean()),
          (0.4508, one(st, "auc", drug="AMP", stratum="luat_am")),
          (0.4879, one(st, "auc", drug="FIS", stratum="luat_am")),
          (0.3485, one(st, "auc", drug="TET", stratum="luat_am")),
          (0.8893, one(st, "auc", drug="AUG", stratum="luat_am")),
          (0.6226, one(st, "auc", drug="FIS", stratum="luat_duong")),
          (0.6042, one(st, "auc", drug="TET", stratum="luat_duong")),
          (-0.0070, b17.loc["ap_luat_dem_minus_cm", "lo"]),
          (0.0029, b17.loc["ap_luat_dem_minus_cm", "hi"]),
          (0.0025, b17.loc["ap_luat_dem_minus_rule", "lo"]),
          (0.0180, b17.loc["ap_luat_dem_minus_rule", "hi"])]
    assert all(abs(a - float(b)) < 5.1e-5 for a, b in no), no
    assert abs(m16.loc["luat_dem", "vme"] - m16.loc["rule", "vme"]) < 1e-12
    assert abs(m16.loc["luat_dem", "me"] - m16.loc["rule", "me"]) < 1e-12
    assert int(st[st.stratum == "luat_duong"].auc.notna().sum()) == 2
    print(f"{len(no)} con so muc 8n, 8o khop")
    t8 = R("a18_transfer.csv").groupby(["direction", "arm"]).ap.mean()
    l8 = R("a18_loso.csv").groupby("arm").ap.mean(); tb = R("a18_tiebreak.csv").set_index("arm").ap_clean
    l9 = R("a19_loso_all.csv"); b9 = R("a19_bootstrap.csv").set_index("quantity")
    t9 = R("a19_transfer.csv"); m9 = t9.groupby("direction")[["luat_nn", "rule", "cm", "full"]].mean()
    t9["d"] = t9.cm - t9.luat_nn
    pq = [(0.9679, t8[("vao", "luat_dem")]), (0.9283, t8[("ra", "luat_dem")]),
          (0.9311, t8[("ra", "rule")]), (0.9570, t8[("vao", "rule")]),
          (0.9130, l8["luat_dem"]), (0.8937, l8["rule"]), (0.9626, tb["ngau_nhien_tb"]),
          (0.9552, tb["ngau_nhien_min"]), (0.9676, tb["ngau_nhien_max"]),
          (0.9620, tb["dem_tang_am"]), (0.9596, tb["dem_tang_duong"]),
          (0.0366, m9.loc["ra", "cm"] - t8[("ra", "luat_dem")]),
          (0.0024, m9.loc["vao", "cm"] - t8[("vao", "luat_dem")]),
          (0.9633, m9.loc["vao", "luat_nn"]), (0.9420, m9.loc["ra", "luat_nn"]),
          (0.0070, m9.loc["vao", "cm"] - m9.loc["vao", "luat_nn"]),
          (0.0030, m9.loc["vao", "full"] - m9.loc["vao", "luat_nn"]),
          (0.0229, m9.loc["ra", "cm"] - m9.loc["ra", "luat_nn"]),
          (0.0256, m9.loc["ra", "full"] - m9.loc["ra", "luat_nn"]),
          (0.0134, m9.loc["vao", "cm"] - m9.loc["vao", "rule"]),
          (0.9044, l9.luat_nn.mean()), (0.0315, l9.cm.mean() - l9.luat_nn.mean()),
          (0.0399, l9.full.mean() - l9.luat_nn.mean()), (0.9359, l9.cm.mean()),
          (0.0064, b9.loc["ap_cm_minus_luat_nn", "point"]),
          (0.0055, b9.loc["ap_full_minus_luat_nn", "point"]),
          (-0.0037, b9.loc["ap_cm_minus_luat_nn", "lo"]), (0.0172, b9.loc["ap_cm_minus_luat_nn", "hi"]),
          (-0.0048, b9.loc["ap_full_minus_luat_nn", "lo"]),
          (0.0161, b9.loc["ap_full_minus_luat_nn", "hi"])]
    assert all(abs(a - float(b)) < 5.1e-5 for a, b in pq), pq
    ra = t9[t9.direction == "ra"].set_index("drug").d
    assert all(abs(ra[d] - x) < 5.1e-4 for d, x in
               [("CHL", 0.047), ("FIS", 0.049), ("FOX", 0.025), ("AUG", 0.024)]), ra
    print(f"{len(pq) + 4} con so muc 8p, 8q khop")
    r8 = R("a20_r8.csv"); f8 = r8[r8.drug == "FIS"].set_index("serovar")
    rr = [(0.0307, f8.d_nn.mean()), (0.0349, f8.d_rule.mean()),
          (0.0042, f8.d_rule.mean() - f8.d_nn.mean()), (0.1042, f8.loc["Infantis", "d_nn"]),
          (0.0776, f8.loc["Montevideo", "d_nn"]), (0.0680, r8.d_rule.mean()),
          (0.0583, r8.d_nn.mean()),
          (0.125, float(R("verdicts_A20.csv").set_index("code").loc["A20_p", "value"]))]
    assert all(abs(a - float(b)) < 5.1e-5 for a, b in rr), rr
    assert len(r8) == 39 and len(f8) == 6 and int((f8.d_nn > 0.001).sum()) == 3
    tot = ok = 0
    for name in ["A10", "A11", "A12", "A13", "A14_A15", "A16_A17", "A18", "A19", "A20"]:
        vv = R(f"verdicts_{name}.csv")
        tot += len(vv); ok += int((vv.passed.astype(str) == "True").sum())
    assert (tot, ok) == (53, 34), (tot, ok)
    print(f"{len(rr)} con so muc 8r khop, 34/53 dong phan xu dat")
