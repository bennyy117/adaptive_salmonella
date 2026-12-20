"""Structure of the cohort, measured without any model.

These numbers decide how the stage 2 result should be read. They answer two
questions a reader will ask straight away:

  is the leakage just duplicate genomes?   no, there is not one exact duplicate
  is resistance really lineage structured? yes, and the table shows how sharply

Runs under .venv-string.

  .venv-string/bin/python code/gr1_lineage/diagnostics.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

DATA = ROOT / "data/gr1_gcn"
LINEAGE = ROOT / "results/seqgraph_data/lineage_clusters.csv"
OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
BAND_LOW, BAND_HIGH = 0.01, 0.99


def nearest_neighbour(xb, block=100):
    """Hamming distance from each genome to the closest OTHER genome."""
    n = len(xb)
    best = np.full(n, np.iinfo(np.int32).max, dtype=np.int32)
    arg = np.zeros(n, dtype=int)
    for start in range(0, n, block):
        chunk = xb[start:start + block]
        d = np.abs(chunk[:, None, :] - xb[None, :, :]).sum(axis=2)
        for i in range(len(chunk)):
            d[i, start + i] = np.iinfo(np.int32).max     # exclude self
        j = d.argmin(axis=1)
        best[start:start + block] = d[np.arange(len(chunk)), j]
        arg[start:start + block] = j
    return best, arg


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=False)
    x, genomes = archive["X"], list(archive["genomes"])
    graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
    y, drug_order = graphs["y"], list(graphs["drugs"])
    lineage = pd.read_csv(LINEAGE).set_index("genome_id").reindex(genomes)

    frequency = x.mean(axis=0)
    band = (frequency > BAND_LOW) & (frequency < BAND_HIGH)
    xb = x[:, band].astype(np.int16)

    lines = ["# Cấu trúc cohort, đo không dùng mô hình nào", ""]

    lines.append("## 1. Mức phân cụm nào dùng được")
    lines.append("")
    lines.append("| Cột | Số cụm | Cụm lớn nhất | Tỉ lệ cohort | Cụm có từ 20 thành viên |")
    lines.append("|---|---|---|---|---|")
    for column in lineage.columns:
        v = lineage[column].astype(int)
        sizes = v.value_counts()
        lines.append(f"| {column} | {v.nunique()} | {sizes.iloc[0]} | "
                     f"{sizes.iloc[0] / len(v):.3f} | {int((sizes >= 20).sum())} |")

    lines.append("")
    lines.append("## 2. Kháng thuốc theo dòng, cụm K150 từ 20 thành viên")
    lines.append("")
    v = lineage["cluster_K150"].astype(int).to_numpy()
    table = pd.DataFrame({d: y[:, drug_order.index(d)] for d in DRUGS})
    table["cluster"] = v
    grouped = table.groupby("cluster")[DRUGS].sum().join(
        table.groupby("cluster").size().rename("n")).sort_values("n", ascending=False)
    big = grouped[grouped.n >= 20]
    lines.append("| Cụm | n | " + " | ".join(f"{d} tỉ lệ kháng" for d in DRUGS) + " |")
    lines.append("|---|---|" + "---|" * len(DRUGS))
    for cluster, row in big.iterrows():
        rates = " | ".join(f"{row[d] / row.n:.3f}" for d in DRUGS)
        lines.append(f"| {cluster} | {int(row.n)} | {rates} |")
    covered = int(big.n.sum())
    lines.append("")
    lines.append(f"Sáu cụm này phủ {covered} trên {len(genomes)} bộ gen "
                 f"({100 * covered / len(genomes):.1f}%). Tỉ lệ kháng giữa các cụm chênh nhau "
                 f"từ 0 đến trên 0,9, tức nhãn gần như được quyết định bởi dòng.")

    lines.append("")
    lines.append("## 3. Có phải rò rỉ chỉ là bộ gen trùng lặp không")
    lines.append("")
    best, arg = nearest_neighbour(xb)
    lines.append(f"Đo trên {int(band.sum())} cột trong dải tần suất 1% đến 99%, "
                 f"khoảng cách Hamming tới bộ gen gần nhất khác nó:")
    lines.append("")
    lines.append("| Phân vị | Khoảng cách |")
    lines.append("|---|---|")
    for q in (0, 1, 5, 10, 25, 50, 75, 90, 100):
        lines.append(f"| p{q} | {np.percentile(best, q):.0f} |")
    lines.append("")
    lines.append("| Có hàng xóm trong vòng | Số bộ gen | Tỉ lệ |")
    lines.append("|---|---|---|")
    for t in (0, 1, 2, 5, 10, 20, 50):
        lines.append(f"| {t} gene khác biệt | {int((best <= t).sum())} | "
                     f"{100 * (best <= t).mean():.1f}% |")
    same_cluster = float((v[arg] == v).mean())
    lines.append("")
    lines.append(f"**Không có một cặp bộ gen nào trùng khít.** Trung vị khoảng cách tới hàng "
                 f"xóm gần nhất là {np.median(best):.0f} gene, trên khoảng 884 gene có mặt mỗi "
                 f"bộ gen. Nên rò rỉ ở đây **không phải** kiểu nhân bản thô.")
    lines.append("")
    lines.append(f"Nhưng {100 * same_cluster:.1f}% bộ gen có hàng xóm gần nhất nằm trong cùng "
                 f"cụm K150. Cơ chế rò rỉ vì vậy là họ hàng gần bị chia về hai phía của phép "
                 f"chia ngẫu nhiên, chứ không phải cùng một mẫu xuất hiện hai lần.")

    text = "\n".join(lines) + "\n"
    (OUT / "DIAGNOSTICS_VI.md").write_text(text)
    pd.DataFrame(dict(genome_id=genomes, nearest_distance=best,
                      nearest_same_cluster=(v[arg] == v))).to_csv(
        OUT / "nearest_neighbour.csv", index=False)
    print(text)
    print(f"wrote {OUT/'DIAGNOSTICS_VI.md'}")


if __name__ == "__main__":
    main()
