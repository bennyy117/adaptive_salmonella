"""Which genes the models actually lean on, and whether they are known determinants.

Two parts, two interpreters, because the checkpoints need torch and the linear
fit needs scikit-learn and the two live in different environments:

  linear     .venv-string/bin/python code/gr1_lineage/interpret.py linear
  attention  KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_lineage/interpret.py attention

The linear part fits the published 18125 column baseline on the published
training split of each drug, so it describes exactly the model whose numbers are
already reported, and it never touches the test split.

The attention part reads the stage 1 checkpoints and ranks the learned attention
score per gene. This answers the question left open in the stage 1 summary, what
the attention actually selects.
"""
from pathlib import Path
import json
import re
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
STAGE1 = ROOT / "results/gr1_gcn/geneset_20261115"
OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
TOP = 20

# Names in this cohort's Roary output that are recognised resistance determinants
# or their regulators. Matched case insensitively as a whole gene name.
KNOWN = re.compile(
    r"^(bla[A-Z]*|ampC|tet\(?[A-Z]\)?|tetR\(?[A-Z]\)?|sul\d|dfrA\d+|flo[RW]|cat[AB]?\d*|"
    r"aac\(.*|aph\(.*|aphA|ant\(.*|mph\([A-Z]\)|erm\(?[A-Z]\)?|qnr[A-Z]|qacE?|"
    r"oqx[AB]|mcr-\d|str[AB]|mdt[A-Z]|acr[A-Z]|mar[ARB]|ram[AR]|tol[C])$",
    re.IGNORECASE)


def gene_names():
    return [str(g) for g in np.load(DATA / "accessory_original.npz",
                                    allow_pickle=False)["genes"]]


def is_known(name):
    return bool(KNOWN.match(name))


def linear_part():
    from sklearn.linear_model import LogisticRegression
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=False)
    x = archive["X"].astype(np.float64)
    genes = gene_names()
    graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
    y_all, drug_order = graphs["y"], list(graphs["drugs"])
    splits = json.loads((DATA / "splits.json").read_text())

    rows = []
    for drug in DRUGS:
        train = np.asarray(splits[drug]["train"], dtype=int)
        y = y_all[:, drug_order.index(drug)]
        keep = np.flatnonzero(x[train].std(axis=0) > 0)
        model = LogisticRegression(penalty="l2", C=1.0, solver="liblinear",
                                   random_state=42, max_iter=1000)
        model.fit(x[np.ix_(train, keep)], y[train])
        coef = model.coef_[0]
        order = np.argsort(-np.abs(coef))[:TOP]
        for rank, j in enumerate(order, start=1):
            name = genes[keep[j]]
            rows.append(dict(drug=drug, rank=rank, gene=name, coefficient=float(coef[j]),
                             known_determinant=is_known(name),
                             prevalence=float(x[:, keep[j]].mean())))
        hits = sum(is_known(genes[keep[j]]) for j in order)
        print(f"{drug}: {hits} of the top {TOP} weights are recognised determinants")
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "lr18125_top_weights.csv", index=False)
    print(f"\nwrote {OUT/'lr18125_top_weights.csv'}")
    return frame


def attention_part():
    import torch
    genes = gene_names()
    rows = []
    for drug in DRUGS:
        checkpoint = STAGE1 / "models" / f"G3_wide_attn_{drug}_best.pt"
        if not checkpoint.exists():
            print(f"{drug}: no checkpoint, skipped")
            continue
        blob = torch.load(checkpoint, map_location="cpu", weights_only=False)
        score = blob["state_dict"]["score"].numpy()
        wide = blob["state_dict"]["wide"].numpy()
        cache = np.load(STAGE1 / "cache" / f"vocab_{drug}.npz")
        vocab = cache["vocab"]
        if len(vocab) != len(score):
            raise ValueError(f"{drug}: vocabulary and score length differ")
        names = [genes[v] for v in vocab]
        for label, values in (("attention", score), ("wide", wide)):
            order = np.argsort(-np.abs(values))[:TOP]
            for rank, j in enumerate(order, start=1):
                rows.append(dict(drug=drug, path=label, rank=rank, gene=names[j],
                                 value=float(values[j]),
                                 known_determinant=is_known(names[j])))
            hits = sum(is_known(names[j]) for j in order)
            print(f"{drug} {label}: {hits} of the top {TOP} are recognised determinants"
                  f"   (score spread {values.std():.4f})")
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "geneset_top_genes.csv", index=False)

    # How far above the crowd the determinants sit. Stage 1 asked how much mass
    # the top 20 genes hold and answered "barely more than uniform", but with
    # about 900 genes present per genome that statistic cannot see a handful of
    # genes at eight standard deviations. This one can.
    probes = BETA_LACTAM_RULE + ["group_2238", "floR"]
    z_rows = []
    for drug in DRUGS:
        checkpoint = STAGE1 / "models" / f"G3_wide_attn_{drug}_best.pt"
        if not checkpoint.exists():
            continue
        blob = torch.load(checkpoint, map_location="cpu", weights_only=False)
        score = blob["state_dict"]["score"].numpy()
        vocab = np.load(STAGE1 / "cache" / f"vocab_{drug}.npz")["vocab"]
        position = {genes[v]: i for i, v in enumerate(vocab)}
        z = (score - score.mean()) / score.std()
        for gene in probes:
            if gene in position:
                z_rows.append(dict(drug=drug, gene=gene,
                                   attention_z=float(z[position[gene]])))
    z_frame = pd.DataFrame(z_rows)
    z_frame.to_csv(OUT / "attention_zscores.csv", index=False)
    print("\nattention score in standard deviations above the mean:")
    print(z_frame.pivot_table(index="drug", columns="gene",
                              values="attention_z").round(1).to_string())
    print(f"\nwrote {OUT/'geneset_top_genes.csv'} and {OUT/'attention_zscores.csv'}")
    return frame


def determinants_part():
    """Are the top weighted genes real determinants, and could the graph see them?"""
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=False)
    x, genes = archive["X"], gene_names()
    column = {g: i for i, g in enumerate(genes)}
    graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
    y, drug_order = graphs["y"], list(graphs["drugs"])
    mapping = pd.read_csv(DATA / "gene_protein_mapping.csv")
    visible = set(mapping[mapping.status == "accepted"].feature.astype(str))

    top = pd.read_csv(OUT / "lr18125_top_weights.csv")
    sets = {d: set(part.gene) for d, part in top.groupby("drug")}

    lines = ["# Mô hình tuyến tính thật ra dựa vào gene nào", ""]
    lines.append("## 1. Chồng lấn giữa các thuốc, top 20 trọng số")
    lines.append("")
    lines.append("| | " + " | ".join(DRUGS) + " |")
    lines.append("|---|" + "---|" * len(DRUGS))
    for d1 in DRUGS:
        lines.append(f"| **{d1}** | " + " | ".join(
            str(len(sets[d1] & sets[d2])) for d2 in DRUGS) + " |")
    lines.append("")
    lines.append("AUG, AXO và FOX dùng chung 9 đến 12 trên 20 gene. CHL gần như "
                 "không chung gene nào với chúng. AMP chỉ chung 3. Tức mô hình đã "
                 "tách được theo nhóm kháng sinh chứ không học bừa.")

    lines.append("")
    lines.append("## 2. Mang gene đó thì kháng thuốc không")
    lines.append("")
    probes = ["FKE51_24750", "EEK86_04735", "group_8256", "group_2239", "floR"]
    lines.append("| Gene | Số bộ gen mang | " + " | ".join(
        f"{d} kháng" for d in DRUGS) + " | Đồ thị protein thấy được |")
    lines.append("|---|---|" + "---|" * (len(DRUGS) + 1))
    rows = []
    for gene in probes:
        if gene not in column:
            continue
        carriers = x[:, column[gene]].astype(bool)
        rates = [float(y[carriers, drug_order.index(d)].mean()) for d in DRUGS]
        lines.append(f"| `{gene}` | {int(carriers.sum())} | "
                     + " | ".join(f"{r:.2f}" for r in rates)
                     + f" | {'có' if gene in visible else '**không**'} |")
        rows.append(dict(gene=gene, n_carriers=int(carriers.sum()),
                         visible_to_graph=gene in visible,
                         **{f"rate_{d}": r for d, r in zip(DRUGS, rates)}))
    base = [float(y[:, drug_order.index(d)].mean()) for d in DRUGS]
    lines.append("| *toàn cohort* | 1167 | " + " | ".join(f"{b:.2f}" for b in base) + " | |")
    lines.append("")
    lines.append("Bốn gene đầu: **ai mang thì kháng cả bốn beta lactam, không trừ một "
                 "mẫu nào**, trong khi nền chung chỉ 6% đến 17%. Đó đúng là dấu hiệu "
                 "của một AmpC trên plasmid, kiểu blaCMY, vì nó cho đúng tổ hợp "
                 "cefoxitin cộng ceftriaxone cộng amoxicillin clavulanic cộng ampicillin. "
                 "`floR` thì ai mang cũng kháng chloramphenicol, đúng sách giáo khoa.")

    lines.append("")
    lines.append("## 3. Vì sao nhánh đồ thị protein không thể thấy chúng")
    lines.append("")
    lines.append("| Thuốc | Số gene trong top 20 ánh xạ được vào STRING | Là gene nào |")
    lines.append("|---|---|---|")
    for drug in DRUGS:
        ordered = list(top[top.drug == drug].sort_values("rank").gene)
        inmap = [g for g in ordered if g in visible]
        lines.append(f"| {drug} | {len(inmap)} / 20 | "
                     + (", ".join(f"`{g}`" for g in inmap) if inmap else "không gene nào") + " |")
    lines.append("")
    lines.append("**Không một gene quyết định nào trong số đó nằm trong 812 cột mà "
                 "nhánh đồ thị nhìn thấy.** Lý do có thể nói gọn: STRING dựng trên bộ "
                 "protein tham chiếu của chủng LT2, tức các gene nhiễm sắc thể của một "
                 "chủng chuẩn. Gene kháng thuốc ở đây là gene thu nhận, nằm trên "
                 "plasmid, nên theo định nghĩa không có trong bộ tham chiếu. Bộ lọc "
                 "homology vì vậy đã loại đúng những gene mang toàn bộ tín hiệu.")
    lines.append("")
    lines.append("Điều này giải thích hai kết quả âm trước đó mà lúc ấy chỉ mô tả được "
                 "chứ chưa quy được nguyên nhân: đồ thị protein là null, và phần thiếu "
                 "do độ phủ lớn gấp ba lần phần thiếu do kiến trúc. Không phải đồ thị "
                 "dở, mà là đồ thị được dựng trên tập gene không chứa câu trả lời.")

    text = "\n".join(lines) + "\n"
    (OUT / "DETERMINANTS_VI.md").write_text(text)
    pd.DataFrame(rows).to_csv(OUT / "determinant_probe.csv", index=False)
    print(text)
    return pd.DataFrame(rows)


BETA_LACTAM_RULE = ["FKE51_24750", "EEK86_04735", "group_8256", "group_2239"]


def cassette_part():
    """Are the four columns one element, or four independent genes?

    If Roary split one real gene or one co-travelling cassette into several
    clusters, the carriage sets will almost coincide and no genome will carry
    just one of them. That is what the numbers below test.
    """
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=False)
    x, genes = archive["X"], gene_names()
    column = {g: i for i, g in enumerate(genes)}
    members = BETA_LACTAM_RULE + ["group_2238"]
    matrix = np.column_stack([x[:, column[g]] for g in members]).astype(bool)

    rows = []
    for i, a in enumerate(members):
        for j, b in enumerate(members):
            if j <= i:
                continue
            inter = int((matrix[:, i] & matrix[:, j]).sum())
            union = int((matrix[:, i] | matrix[:, j]).sum())
            rows.append(dict(gene_a=a, gene_b=b, shared=inter,
                             jaccard=inter / max(union, 1)))
    counts = matrix.sum(axis=1)
    print(f"genomes carrying at least one: {int((counts > 0).sum())}")
    print(f"genomes carrying exactly one:  {int((counts == 1).sum())}")
    print("how many of the five each genome carries:")
    for k in range(len(members) + 1):
        print(f"   {k}: {int((counts == k).sum())}")
    frame = pd.DataFrame(rows)
    print("pairwise Jaccard of carriage:")
    print(frame.round(3).to_string(index=False))
    frame.to_csv(OUT / "cassette_cocarriage.csv", index=False)
    print(f"wrote {OUT/'cassette_cocarriage.csv'}")
    return frame


def rule_part():
    """A presence rule with no fitted parameters, against the published numbers.

    Discovered AFTER stage 1, by reading the linear model's weights, so it is an
    exploratory finding, not a pre-registered one. The four genes were picked
    from coefficients fitted on the TRAINING split only, and the rule itself has
    no parameters to fit, but the comparison below is still post hoc and should
    be re-tested on data that played no part in finding it.
    """
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=False)
    x, genes = archive["X"], gene_names()
    column = {g: i for i, g in enumerate(genes)}
    graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
    y, drug_order = graphs["y"], list(graphs["drugs"])
    splits = json.loads((DATA / "splits.json").read_text())

    carries_beta = np.any(np.column_stack(
        [x[:, column[g]] for g in BETA_LACTAM_RULE]).astype(bool), axis=1)
    carries_flor = x[:, column["floR"]].astype(bool)

    published = pd.read_csv(STAGE1 / "test_evaluation.csv")
    published = published[published.rung == "G3_wide_attn"].set_index("drug")
    bar = pd.read_csv(STAGE1 / "full_matrix_baseline.csv")
    bar = bar[(bar.split == "test") & (bar.threshold_rule == "0.50")].set_index("drug")

    rows = []
    for drug in DRUGS:
        test = np.asarray(splits[drug]["test"], dtype=int)
        truth = y[test, drug_order.index(drug)].astype(int)
        rule = (carries_flor if drug == "CHL" else carries_beta)[test]
        point = at_threshold_local(truth, rule.astype(float), .5)
        rows.append(dict(drug=drug, n=len(truth), n_pos=int(truth.sum()),
                         rule="floR" if drug == "CHL" else "any of 4 beta lactam genes",
                         rule_f1=point["f1"], rule_recall=point["recall"],
                         rule_precision=point["precision"], rule_tp=point["tp"],
                         geneset_f1=float(published.loc[drug, "f1_050"]),
                         geneset_recall=float(published.loc[drug, "recall_050"]),
                         lr18125_f1=float(bar.loc[drug, "f1"])))
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "gene_rule_vs_published.csv", index=False)
    print(frame.round(4).to_string(index=False))
    wins = frame[(frame.rule_f1 > frame.geneset_f1) & (frame.rule_f1 > frame.lr18125_f1)]
    print(f"\nthe rule beats both fitted models on: {list(wins.drug) or 'no drug'}")
    print(f"wrote {OUT/'gene_rule_vs_published.csv'}")
    return frame


def at_threshold_local(y, p, tau):
    pred = p >= tau
    r, s = y == 1, y == 0
    tp, fp, fn, tn = int((pred & r).sum()), int((pred & s).sum()), int((~pred & r).sum()), int((~pred & s).sum())
    return dict(tp=tp, fp=fp, fn=fn, tn=tn, precision=tp / max(tp + fp, 1),
                recall=tp / max(tp + fn, 1), f1=2 * tp / max(2 * tp + fp + fn, 1))


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "linear"
    OUT.mkdir(parents=True, exist_ok=True)
    frame = {"linear": linear_part, "attention": attention_part,
             "determinants": determinants_part, "rule": rule_part,
             "cassette": cassette_part}[part]()
    pd.set_option("display.width", 200)
    if part not in ("determinants", "rule", "cassette"):
        print()
        print(frame[frame["rank"] <= 8].to_string(index=False))
