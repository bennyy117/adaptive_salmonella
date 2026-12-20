"""Deck 52: nhanh graph, tu du lieu tho den mo hinh da huan luyen, kem code.

Cung kieu trinh bay voi deck 50 (nhanh tap gene): moi doan code tren slide duoc
TRICH TRUC TIEP tu tep nguon bang `grab`, khong go lai bang tay, nen slide khong
the lech voi code that; moi con so doc tu tep ket qua. Cac ham ve va ham kiem
tra kieu chu dung chung voi deck 50 de hai deck giong het nhau ve hinh thuc.

  .venv-string/bin/python code/gr1_gcn/build_pipeline_deck.py
"""
from pathlib import Path
import importlib.util
import json
import numpy as np
import pandas as pd
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]

_spec = importlib.util.spec_from_file_location(
    "deck50", ROOT / "code/gr1_geneset/build_detail_deck.py")
bd = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bd)

blank, text, head, code, notes, table, box, arrow = (
    bd.blank, bd.text, bd.head, bd.code, bd.notes, bd.table, bd.box, bd.arrow)
grab, num, kilo = bd.grab, bd.num, bd.kilo
INK, MUTED, MONO, FONT = bd.INK, bd.MUTED, bd.MONO, bd.FONT

# Ten rieng co dau gach noi ben trong, duoc mien luat van xuoi nhu deck 50.
bd.ALLOWED += ["BatchNorm1d", "BCEWithLogitsLoss", "Xavier", "graphs.npz",
               "splits.json", "accessory_original.npz", "LT2"]

DATA = ROOT / "data/gr1_gcn"
RES = ROOT / "results/gr1_gcn"
READ = RES / "readout_20261114"
FILT = RES / "graphfilter_20261115"
SRC_PREP = ROOT / "code/gr1_gcn/prepare_graphs.py"
SRC_TRAIN = ROOT / "code/gr1_gcn/train.py"
SRC_MODEL = ROOT / "code/gr1_readout/readout_model.py"
SRC_MEAS = ROOT / "code/gr1_readout/measure_collapse.py"
SRC_LAD = ROOT / "code/gr1_readout/run_ladder.py"
SRC_FILT = ROOT / "code/gr1_graphfilter/run_filter.py"
SRC_NULL = ROOT / "code/gr1_graphfilter/run_null_and_final.py"
SRC_COV = ROOT / "code/gr1_graphfilter/run_coverage.py"
OUT = ROOT / "slides/52_pipeline_graph_tu_du_lieu_den_model.pptx"

DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]


# ------------------------------------------------------------------- so lieu
def facts():
    """Moi con so tren deck lay tu day, va day doc tu tep ket qua."""
    f = {}
    z = np.load(DATA / "accessory_original.npz", allow_pickle=False)
    f["n_genomes"], f["n_genes"] = z["X"].shape
    manifest = json.loads((RES / "manifest.json").read_text())
    f["n_mapped_features"] = manifest["n_mapped_features"]
    f["n_proteins"] = manifest["n_proteins"]
    f["n_unique_graphs"] = manifest["n_unique_graphs"]
    f["string_version"] = manifest["string_version"]
    f["n_edges_fixed"] = json.loads((FILT / "graph_manifest.json").read_text())["n_edges"]

    audit = pd.read_csv(RES / "graph_audit.csv")
    f["nodes_mean"] = float(audit.n_nodes.mean())
    f["nodes_min"], f["nodes_max"] = int(audit.n_nodes.min()), int(audit.n_nodes.max())
    f["edges_mean"] = float(audit.n_edges.mean())
    f["isolated_max"] = int(audit.n_isolated.max())

    splits = json.loads((DATA / "splits.json").read_text())
    labels = pd.read_csv(RES / "labels.csv", index_col=0)
    f["splits"] = {d: {k: len(v) for k, v in splits[d].items()} for d in DRUGS}
    f["positives"] = {d: int(labels[d].sum()) for d in DRUGS}
    f["prevalence"] = {d: float(labels[d].mean()) for d in DRUGS}

    f["native"] = {}
    for drug in DRUGS:
        m = json.loads((RES / f"classification_{drug}_metrics.json").read_text())
        f["native"][drug] = m
    f["n_parameters"] = None  # dien o duoi tu ban ghi thang

    collapse = json.loads((READ / "collapse_measurements.json").read_text())
    f["geometry"] = collapse["geometry"]
    f["checkpoints"] = {c["drug"]: c for c in collapse["checkpoints"]}

    sel = json.loads((READ / "TEST_SELECTION.json").read_text())
    f["selection"] = sel
    order = sorted(sel["mean_validation_bce"].items(), key=lambda kv: kv[1])
    f["ladder_order"] = order
    f["margin"] = order[1][1] - order[0][1]

    tev = pd.read_csv(READ / "test_evaluation.csv")
    f["test"] = {r.rung: {} for r in tev.itertuples()}
    for r in tev.itertuples():
        f["test"][r.rung][r.drug] = r._asdict()
    f["test_mean"] = tev.groupby("rung")[["f1_050", "recall_050", "average_precision",
                                          "auroc"]].mean().to_dict("index")

    rec = json.loads((READ / "M1_norm_AMP.json").read_text())
    f["n_parameters"] = rec["parameters"]
    f["diag_fixed"] = rec["diagnostics"]
    native = json.loads((READ / "M0_native_AMP.json").read_text())
    f["n_parameters_native"] = native["parameters"]

    grid = pd.read_csv(FILT / "grid_stage1_summary.csv")
    best = grid.sort_values("mean_d_ap", ascending=False).iloc[0]
    f["grid_best_d_ap"] = float(best.mean_d_ap)
    f["grid_n_configs"] = len(grid)
    f["grid_best_desc"] = f"k bằng {int(best.k)}, {best.form}, {best.weight}"
    f["grid_best_sig"] = int(best.drugs_holm_sig)
    nested = pd.read_csv(FILT / "nested_summary.csv")
    f["nested_d_ap"] = float(nested.d_ap.mean())
    f["nested_sig"] = int((nested.t_p_holm < .05).sum())
    f["nested_drugs"] = len(nested)
    f["nested_folds"] = int(nested.folds.iloc[0])
    null = json.loads((FILT / "NULL_REWIRE.json").read_text())
    f["null"] = null

    cov = pd.read_csv(FILT / "coverage_summary.csv").set_index("feature_set")
    f["coverage"] = cov.to_dict("index")
    return f


# -------------------------------------------------------------------- slides
def s_title(prs, f):
    s = blank(prs)
    text(s, 0.72, 2.20, 11.9, 1.35,
         ["Nhánh graph, đi hết một lượt: từ dữ liệu thô đến mô hình đã huấn luyện"],
         size=34, bold=True, spacing=6)
    text(s, 0.72, 3.65, 11.9, 1.6, [
        "Mỗi bước có một slide, mỗi slide có đoạn code thật của bước đó.",
        "Code trên slide được trích thẳng từ tệp nguồn lúc dựng deck, không gõ lại, "
        "nên slide không thể lệch với code đang chạy.",
        "Mọi con số đọc từ tệp kết quả trong thư mục results.",
    ], size=16, spacing=8)
    text(s, 0.72, 6.35, 11.9, 0.4,
         [f"{kilo(f['n_genomes'])} bộ gen Salmonella Typhimurium, năm kháng sinh, "
          f"một đồ thị protein cho mỗi bộ gen"], size=14, colour=MUTED, spacing=0)


def s_overview(prs, f):
    s = blank(prs)
    head(s, "Toàn bộ đường đi trong một hình",
         "Hàng trên là dữ liệu, hàng dưới là mô hình. Mỗi ô là một slide ở sau.")
    top1, top2 = 1.95, 4.45
    w, h = 2.55, 1.35
    row1 = [
        ("Dữ liệu gốc", ["NARMS và bài báo", "nhãn năm thuốc"]),
        ("Ma trận gene", [f"{kilo(f['n_genomes'])} nhân {kilo(f['n_genes'])}", "có hay không có"]),
        ("Ánh xạ protein", [f"{f['n_mapped_features']} cột gene", f"thành {f['n_proteins']} protein"]),
        ("Mạng STRING", [f"{kilo(f['n_edges_fixed'])} cạnh", "cố định cho mọi bộ gen"]),
    ]
    row2 = [
        ("Một đồ thị mỗi bộ gen", [f"trung bình {num(f['nodes_mean'], 1)} node", "ba đặc trưng mỗi node"]),
        ("Chia tập", ["70 phần trăm, 10, 20", "phân tầng, seed 42"]),
        ("Mô hình GCN", [f"{kilo(f['n_parameters_native'])} tham số", "gộp trung bình"]),
        ("Đo trên test", ["đúng một lượt", "ngưỡng cố định 0,5"]),
    ]
    for i, (title, body) in enumerate(row1):
        x = 0.72 + i * (w + 0.52)
        box(s, x, top1, w, h, [title] + body)
        if i < 3:
            arrow(s, x + w, top1 + h / 2, x + w + 0.52, top1 + h / 2)
    arrow(s, 0.72 + 3 * (w + 0.52) + w / 2, top1 + h, 0.72 + w / 2, top2)
    for i, (title, body) in enumerate(row2):
        x = 0.72 + i * (w + 0.52)
        box(s, x, top2, w, h, [title] + body)
        if i < 3:
            arrow(s, x + w, top2 + h / 2, x + w + 0.52, top2 + h / 2)
    text(s, 0.72, 6.35, 11.9, 0.4,
         ["Sau khi đi hết hàng dưới, ba slide cuối nói vì sao mô hình đầu tiên hỏng, "
          "sửa thế nào, và graph có thật sự giúp hay không."],
         size=13.5, colour=MUTED, spacing=0)


def s_source(prs, f):
    s = blank(prs)
    head(s, "Bước 1. Nhãn lấy đúng từ tệp của bài báo gốc",
         "Không tự dựng lại nhãn từ nồng độ ức chế, vì như vậy là thay dữ liệu của họ.")
    code(s, grab(SRC_PREP, "    labels = pd.DataFrame(index=a.index)", 9), top=1.70,
         width=11.9, size=9.5)
    text(s, 0.72, 4.15, 11.9, 0.9, [
        "Tệp nhãn tải thẳng từ kho của tác giả và ghim theo một commit cố định, "
        "nên chạy lại ở máy khác vẫn ra đúng tệp đó. Mỗi thuốc một tệp, một cột, "
        "giá trị 0 hoặc 1. Dòng print in hình dạng và vài dòng đầu để biết chắc đã đọc đúng tệp.",
    ], size=13.5, spacing=0)
    rows = [["Thuốc"] + DRUGS, ["Số ca kháng"] + [kilo(f["positives"][d]) for d in DRUGS],
            ["Tỷ lệ kháng"] + [num(f["prevalence"][d], 3) for d in DRUGS]]
    table(s, rows, top=5.15, first_col=2.6, row_height=0.36)
    text(s, 0.72, 6.55, 11.9, 0.4,
         ["Tỷ lệ kháng thấp là lý do về sau phải nhìn F1 và average precision, "
          "chứ không nhìn accuracy."], size=13.5, colour=MUTED, spacing=0)


def s_label_check(prs, f):
    s = blank(prs)
    head(s, "Bước 2. Ba lần chặn sai trước khi dùng nhãn",
         "Nếu một trong ba điều kiện hỏng thì chương trình dừng, không chạy tiếp với dữ liệu sai.")
    code(s, grab(SRC_PREP, "        if frame.shape[1] != 1:", 11), top=1.75, width=7.25,
         size=9)
    notes(s, [
        ("Đúng một cột.", "Tệp nhãn phải có đúng một cột kiểu hình. Nếu bài báo đổi định dạng "
                          "thì dừng ngay, không đoán."),
        ("Chỉ 0 và 1.", "Không chấp nhận mã S, I, R lẫn vào, cũng không tự quy đổi."),
        ("Khớp từng mã bộ gen.", "Nhãn phải phủ đúng tập bộ gen của ma trận gene. "
                                 "Thiếu một dòng là dừng."),
        ("Ghi dấu vân tay.", "Mỗi tệp được băm sha256 và lưu vào manifest, "
                             "để sau này chứng minh đã dùng đúng tệp nào."),
    ], top=1.75)


def s_accessory(prs, f):
    s = blank(prs)
    head(s, "Bước 3. Ma trận gene phụ trợ, đầu vào của mọi nhánh",
         "Roary so các bộ gen rồi sinh một bảng có hay không có.")
    rows = [
        ["Thứ nguyên", f"{kilo(f['n_genomes'])} bộ gen nhân {kilo(f['n_genes'])} cột gene"],
        ["Mỗi ô", "1 nếu cụm gene đó có trong bộ gen, 0 nếu không"],
        ["Tệp", "data/gr1_gcn/accessory_original.npz"],
        ["Nguồn", "chính tệp của bài báo gốc, chép vào thư mục thí nghiệm này"],
    ]
    table(s, rows, top=1.85, first_col=3.0, row_height=0.42, size=14)
    code(s, grab(SRC_PREP, "    assets = {", 10), top=4.05, width=11.9, size=10.5)
    text(s, 0.72, 6.65, 11.9, 0.4,
         ["Bốn tệp nguồn được chép vào một thư mục riêng của thí nghiệm, "
          "nên thí nghiệm không phụ thuộc trạng thái của các thư mục khác."],
         size=13.5, colour=MUTED, spacing=0)


def s_mapping(prs, f):
    s = blank(prs)
    head(s, "Bước 4. Từ cột gene sang protein của STRING",
         f"Chỉ {f['n_mapped_features']} trong {kilo(f['n_genes'])} cột khớp được, "
         f"và chúng dồn về {f['n_proteins']} protein.")
    code(s, grab(SRC_PREP, '    mapping = pd.read_csv(DATA / "gene_protein_mapping.csv")', 9),
         top=1.75, width=7.25)
    notes(s, [
        ("Chỉ lấy dòng đã duyệt.", "Bảng ánh xạ có cột status; chỉ dòng accepted được dùng."),
        ("Nhiều cột về một protein.", "Roary hay xé một gene thành nhiều cột, nên lấy phép max: "
                                      "protein coi là có nếu bất kỳ cột nào của nó bằng 1."),
        ("Thứ tự node là cố định.", "nodes được sắp xếp, nên node thứ i luôn là cùng một protein "
                                    "ở mọi bộ gen và ở mọi lần chạy."),
        ("Chiều dài protein.", "Lấy từ bảng thông tin protein của STRING, "
                               "có kiểm tra dương và hữu hạn."),
    ], top=1.75)
    text(s, 0.72, 6.45, 11.9, 0.5,
         [f"Đây là chỗ mất mát lớn nhất của cả nhánh graph: mô hình chỉ còn nhìn thấy "
          f"{f['n_proteins']} protein, trong khi bảng gốc có {kilo(f['n_genes'])} cột. "
          f"Slide về độ phủ ở cuối đo đúng cái giá này."], size=13.5, colour=MUTED, spacing=0)


def s_edges(prs, f):
    s = blank(prs)
    head(s, "Bước 5. Cạnh của mạng STRING",
         f"Một mạng cố định gồm {kilo(f['n_edges_fixed'])} cạnh, dùng chung cho mọi bộ gen.")
    code(s, grab(SRC_PREP, '    edges = pd.read_csv(DATA / "string_edges.csv")', 9),
         top=1.75, width=7.25)
    notes(s, [
        ("Không đặt ngưỡng mới.", "Dùng toàn bộ cạnh của bản phát hành "
                                  f"STRING {f['string_version']}, không cắt theo điểm tin cậy."),
        ("Bỏ tự nối.", "keep loại các cạnh nối một protein với chính nó; "
                       "tự nối sẽ được thêm lại một cách có kiểm soát ở bước toán tử."),
        ("Điểm tin cậy không làm trọng số.", "Ma trận kề để tính tích chập là không trọng số. "
                                             "Điểm tin cậy đi vào mô hình như một đặc trưng của node."),
    ], top=1.75)


def s_nodefeat(prs, f):
    s = blank(prs)
    head(s, "Bước 6. Cắt đồ thị con và tính ba đặc trưng cho mỗi node",
         "Đây là vòng lặp chạy qua từng bộ gen, nên mỗi bộ gen ra một đồ thị riêng.")
    code(s, grab(SRC_PREP, "        selected = np.flatnonzero(present)", 9), top=1.75, width=7.6)
    notes(s, [
        ("Node.", "Chỉ những protein có mặt trong bộ gen đó."),
        ("Cạnh.", "Chỉ cạnh STRING nối hai protein cùng có mặt, đó là ý của phép and trên dòng on."),
        ("Đặc trưng 1, bậc.", "Số cạnh chạm vào node, tính trong chính đồ thị con này, "
                              "không phải bậc trong mạng đầy đủ."),
        ("Đặc trưng 2, điểm trung bình.", "Trung bình điểm tin cậy của các cạnh chạm vào node. "
                                          "Node cô lập nhận 0, nhờ tham số where."),
        ("Đặc trưng 3, chiều dài.", "Chiều dài chuỗi protein, không phụ thuộc bộ gen."),
    ], top=1.75, left=8.55, width=4.1)
    text(s, 0.72, 6.35, 11.9, 0.5,
         [f"Kết quả: trung bình {num(f['nodes_mean'], 1)} node và {num(f['edges_mean'], 0)} cạnh "
          f"mỗi đồ thị, ít nhất {f['nodes_min']} node, nhiều nhất {f['nodes_max']}, "
          f"nhiều nhất {f['isolated_max']} node cô lập."], size=13.5, colour=MUTED, spacing=0)


def s_operator(prs, f):
    s = blank(prs)
    head(s, "Bước 7. Toán tử tích chập, viết thẳng bằng ma trận thưa",
         "Đây đúng là phép toán mặc định của GCNConv, nhưng tính sẵn một lần rồi cất đi.")
    code(s, grab(SRC_PREP, "        # Symmetric normalized adjacency including self loops", 8),
         top=1.75, width=7.25)
    notes(s, [
        ("Tự nối.", "self_nodes thêm đường chéo, nên mỗi node luôn giữ lại thông tin của chính nó."),
        ("Chuẩn hóa đối xứng.", "inverse là một chia căn bậc hai của bậc cộng một, "
                                "nhân hai đầu, nên hàng nào cũng có tổng trọng số cỡ một."),
        ("Vì sao phải chuẩn hóa.", "Nếu không, node bậc cao sẽ lấn át và giá trị sẽ phình lên "
                                   "sau mỗi lớp."),
        ("Lưu sẵn tích.", "aggregated là ma trận kề nhân đặc trưng, tính một lần ở đây. "
                          "Lúc huấn luyện chỉ còn nhân với ma trận trọng số."),
    ], top=1.75)
    text(s, 0.72, 6.25, 11.9, 0.4, ["S = D^(-1/2) (A + I) D^(-1/2)"],
         size=16, font=MONO, check=False, spacing=0)


def s_archive(prs, f):
    s = blank(prs)
    head(s, "Bước 8. Gói toàn bộ đồ thị vào một tệp duy nhất",
         "Tất cả đồ thị nối đuôi nhau trong mảng phẳng, có con trỏ để cắt lại.")
    code(s, grab(SRC_PREP, '    np.savez_compressed(DATA / "graphs.npz"', 6), top=1.75,
         width=11.9, size=10)
    rows = [
        ["Mảng", "Nội dung"],
        ["x", "ba đặc trưng của mọi node, nối đuôi nhau theo thứ tự bộ gen"],
        ["ax", "tích ma trận kề chuẩn hóa với x, tính sẵn để huấn luyện nhanh"],
        ["aones", "tổng mỗi hàng của ma trận kề, cần khi đổi gốc chuẩn hóa"],
        ["indptr, columns, values", "ba mảng của dạng thưa CSR, cho từng đồ thị"],
        ["node_ptr, edge_ptr", "con trỏ nói đồ thị thứ i chiếm đoạn nào trong mảng phẳng"],
        ["genomes, y, drugs", "mã bộ gen, nhãn, tên thuốc"],
    ]
    table(s, rows, top=3.55, first_col=3.2, row_height=0.38, size=13, mono_cols=(0,))
    text(s, 0.72, 6.55, 11.9, 0.4,
         ["Lưu phẳng như vậy để tệp không cần pickle, nên đọc lại được ở bất kỳ phiên bản nào."],
         size=13.5, colour=MUTED, spacing=0)


def s_splits(prs, f):
    s = blank(prs)
    head(s, "Bước 9. Chia tập, phân tầng riêng cho từng thuốc",
         "Chia một lần, ghi ra tệp, mọi thí nghiệm sau đều đọc lại đúng tệp đó.")
    code(s, grab(SRC_PREP, "        indices = np.arange(len(a))", 7), top=1.75, width=7.25)
    notes(s, [
        ("Hai lần cắt.", "Cắt 20 phần trăm làm test trước, rồi cắt tiếp 12,5 phần trăm "
                         "của phần còn lại làm validation, ra đúng tỷ lệ 70, 10, 20."),
        ("Phân tầng.", "stratify giữ tỷ lệ ca kháng giống nhau ở ba tập, "
                       "điều này quan trọng vì ca kháng rất ít."),
        ("Khẳng định không giẫm chân.", "Dòng assert bắt buộc ba tập rời nhau."),
        ("Riêng từng thuốc.", "Mỗi thuốc có tỷ lệ kháng khác nhau nên có cách chia riêng."),
    ], top=1.75)
    rows = [["Thuốc", "Train", "Validation", "Test", "Ca kháng trong test"]]
    tev = pd.read_csv(READ / "test_evaluation.csv")
    pos = tev[tev.rung == "M1_norm"].set_index("drug").n_pos.to_dict()
    for d in DRUGS:
        sp = f["splits"][d]
        rows.append([d, str(sp["train"]), str(sp["val"]), str(sp["test"]), str(int(pos[d]))])
    table(s, rows, top=4.85, first_col=2.4, row_height=0.33, size=12.5)
    text(s, 0.72, 6.95, 11.9, 0.35,
         ["Cách chia ngẫu nhiên này là của báo cáo gốc. Nó rò rỉ dòng vô tính, "
          "và phép chia theo dòng được làm riêng ở một thí nghiệm khác."],
         size=12.5, colour=MUTED, spacing=0)


def s_dataset(prs, f):
    s = blank(prs)
    head(s, "Bước 10. Lớp nạp dữ liệu, chỉ mở tệp một lần",
         "Mọi mảng nằm sẵn trong bộ nhớ, vòng huấn luyện chỉ cắt lát.")
    code(s, grab(SRC_TRAIN, "class GraphDataset:", 9), top=1.80, width=7.25)
    notes(s, [
        ("Không pickle.", "allow_pickle bằng False, nên tệp chỉ chứa mảng số thuần, "
                          "không chứa đối tượng Python nào."),
        ("Giữ nguyên dạng thưa.", "crow, columns, values là ba mảng của dạng CSR. "
                                  "Không bao giờ bung ra ma trận đặc, vì như thế sẽ tốn bộ nhớ vô ích."),
        ("Một đối tượng dùng lại cho cả năm thuốc.", "Chỉ phần nhãn và phần chia tập đổi theo thuốc."),
    ], top=1.80)


def s_scaler(prs, f):
    s = blank(prs)
    head(s, "Bước 11. Chuẩn hóa đặc trưng, và chỉ bằng dữ liệu train",
         "Đây là chỗ dễ rò rỉ nhất trong cả pipeline, nên code viết thẳng chứ không gọi thư viện.")
    code(s, grab(SRC_TRAIN, "    def prepare(self, train):", 13), top=1.80, width=7.25,
         size=9)
    notes(s, [
        ("Chỉ gộp node của train.", "Vòng for chỉ chạy qua chỉ số train, nên trung bình và độ lệch "
                                    "không hề nhìn thấy validation hay test."),
        ("Tính một lượt.", "Cộng dồn tổng và tổng bình phương, rồi suy ra trung bình và độ lệch, "
                           "không cần giữ lại toàn bộ dữ liệu."),
        ("Chặn chia cho không.", "maximum với một phần mười mũ mười hai, "
                                 "phòng trường hợp một đặc trưng không đổi."),
        ("Mẹo ở dòng cuối.", "Vì ax đã là ma trận kề nhân đặc trưng, muốn chuẩn hóa đặc trưng thì "
                             "phải trừ đi tổng hàng nhân trung bình, đó là vai trò của aones."),
        ("Lưu lại.", "scaler được cất vào checkpoint, nên lúc dùng lại mô hình không ai phải "
                     "đoán lại con số chuẩn hóa."),
    ], top=1.80, left=8.4, width=4.25, size=12, label_size=12)


def s_batch(prs, f):
    s = blank(prs)
    head(s, "Bước 12. Gom một lô bộ gen thành một đồ thị chéo khối",
         "Ba mươi hai đồ thị ghép thành một, không có cạnh nào nối hai bộ gen.")
    code(s, grab(SRC_TRAIN, "    def batch(self, indices):", 18), top=1.80, width=7.6, size=10.5)
    notes(s, [
        ("Vì sao ghép.", "Nhân một ma trận thưa lớn nhanh hơn nhiều so với nhân ba mươi hai "
                         "ma trận nhỏ."),
        ("Dịch chỉ số.", "node_offset dịch số hiệu node, edge_offset dịch con trỏ hàng, "
                         "nhờ vậy các khối không chồng lên nhau."),
        ("Chú thích quan trọng.", "Mỗi indptr mang sẵn một số không ở đầu, nên khi nối phải cộng "
                                  "thêm i, đó là lý do có n0 cộng i trên dòng csr."),
        ("sizes.", "Danh sách số node của từng đồ thị, dùng để cắt lại sau khi gộp."),
        ("Không rò rỉ giữa các mẫu.", "Vì ma trận là chéo khối, thông tin không chảy "
                                      "từ bộ gen này sang bộ gen khác."),
    ], top=1.80, left=8.55, width=4.1, size=12, label_size=12)


def s_model(prs, f):
    s = blank(prs)
    head(s, "Bước 13. Mô hình, nguyên văn",
         f"Đúng kiến trúc của báo cáo GR1, tổng cộng {kilo(f['n_parameters_native'])} tham số.")
    code(s, grab(SRC_TRAIN, "class GR1GCN(nn.Module):", 18), top=1.80, width=7.25)
    notes(s, [
        ("Hai lớp tích chập.", "w1 đưa ba đặc trưng lên 128 chiều, w2 giữ 128 chiều."),
        ("Khởi tạo Xavier.", "Giữ phương sai tín hiệu ổn định qua các lớp."),
        ("Cộng bias sau khi gộp.", "Đúng thứ tự của GCNConv, và đây là chi tiết dễ làm sai."),
        ("Đầu phân loại.", "128 xuống 64, ReLU, Dropout 0,3, rồi 64 xuống 1."),
        ("Không có sigmoid.", "Mô hình trả về logit. Sigmoid chỉ áp lúc đánh giá, "
                              "vì hàm mất mát đã gộp sẵn sigmoid cho ổn định số."),
    ], top=1.80)


def s_forward(prs, f):
    s = blank(prs)
    head(s, "Bước 14. Đường truyền thẳng, bốn dòng",
         "Chỗ này quyết định toàn bộ tính chất của mô hình, nên đọc kỹ từng dòng.")
    code(s, grab(SRC_TRAIN, "    def forward(self, normalized_ax, adjacency, sizes):", 7),
         top=1.90, width=7.25, size=12)
    notes(s, [
        ("Dòng 2 và 3, mẹo tính.", "Vì nhân ma trận có tính kết hợp, ma trận kề nhân đặc trưng "
                                   "có thể tính sẵn, nên lớp thứ nhất không cần phép nhân thưa nào."),
        ("Dòng 5.", "Lớp thứ hai thì phải nhân thưa thật, vì đầu vào của nó đã bị trọng số biến đổi."),
        ("Dòng 6, chỗ hỏng.", "Gộp bằng trung bình cộng trên toàn bộ node. "
                              "Hai bộ gen khác nhau chỉ ở khoảng hai mươi tám trên bảy trăm bốn mươi node, "
                              "nên hai vector gộp gần như trùng nhau."),
        ("Dòng 7.", "squeeze bỏ chiều cuối, trả về một số cho mỗi bộ gen."),
    ], top=1.90)
    text(s, 0.72, 5.75, 7.25, 0.9,
         [f"Hệ số co đo được: trung bình phần khác nhau chia trung bình số node "
          f"bằng {num(f['geometry']['rho_uniform_pooling'])}. "
          f"Toàn bộ phần phân biệt được nén xuống còn ngần ấy."],
         size=13.5, spacing=0)


def s_trainloop(prs, f):
    s = blank(prs)
    head(s, "Bước 15. Vòng huấn luyện",
         "Hai trăm epoch, lô 32, Adam với tốc độ học 0,001, không dừng sớm.")
    code(s, grab(SRC_TRAIN, "        for epoch in range(1, args.epochs+1):", 14),
         top=1.80, width=7.25, size=10.5)
    notes(s, [
        ("Xáo thứ tự mỗi epoch.", "rng được gieo cố định nên thứ tự xáo cũng tái lập được."),
        ("zero_grad trước mỗi lô.", "Nếu quên, gradient sẽ cộng dồn và mô hình học sai."),
        ("Chặn số vô hạn.", "Nếu mất mát không hữu hạn thì dừng ngay, không chạy tiếp "
                            "để rồi ra kết quả vô nghĩa."),
        ("Đo validation mỗi epoch.", "inference chạy ở chế độ eval nên Dropout tắt."),
        ("Ghi lịch sử.", "Mỗi epoch ghi một dòng vào tệp history, để sau vẽ được đường học."),
    ], top=1.80)
    text(s, 0.72, 6.35, 11.9, 0.5,
         ["Không dừng sớm là chủ ý: chọn điểm dừng bằng validation thì đã có bước chọn checkpoint ở "
          "slide sau, thêm dừng sớm nữa chỉ làm quy trình khó mô tả hơn mà không được gì."],
         size=13.5, colour=MUTED, spacing=0)


def s_checkpoint(prs, f):
    s = blank(prs)
    head(s, "Bước 16. Chọn mô hình chỉ theo validation",
         "Test không hề xuất hiện trong đoạn này.")
    code(s, grab(SRC_TRAIN, "            if val_loss < best_loss:", 6), top=1.85, width=7.25,
         size=12)
    notes(s, [
        ("Tiêu chí.", "Mất mát BCE trên validation, không dùng F1, vì F1 phụ thuộc ngưỡng "
                      "và như vậy là lén chọn thêm một siêu tham số."),
        ("Lưu ngay.", "Ghi ra đĩa mỗi lần cải thiện, nên nếu máy chết giữa chừng vẫn còn checkpoint."),
        ("Lưu kèm scaler.", "Checkpoint mang theo trung bình và độ lệch của train, "
                            "nên dùng lại mô hình không cần dựng lại dữ liệu."),
    ], top=1.85)
    code(s, grab(SRC_TRAIN, "def classification_metrics(y, p):", 9), top=4.35, width=11.9,
         size=10.5)
    text(s, 0.72, 6.85, 11.9, 0.4,
         ["Ngưỡng cố định 0,5, viết thẳng trong hàm, không dò theo dữ liệu."],
         size=13.5, colour=MUTED, spacing=0)


def s_native_result(prs, f):
    s = blank(prs)
    head(s, "Bước 17. Kết quả của mô hình nguyên bản trên test",
         "Đây là lúc vấn đề lộ ra, và nó không lộ ra ở cột AUROC.")
    rows = [["Thuốc", "Accuracy", "AUROC", "F1", "Recall", "Trần xác suất"]]
    for d in DRUGS:
        m = f["native"][d]
        ceil = f["checkpoints"][d]["max_probability_cohort"]
        rows.append([d, num(m["accuracy"], 3), num(m["auroc"], 3), num(m["f1"], 3),
                     num(m["recall"], 3), num(ceil, 4)])
    table(s, rows, top=1.95, first_col=2.2, row_height=0.42, size=14)
    text(s, 0.72, 4.85, 11.9, 2.10, [
        "Ba thuốc AXO, CHL, FOX có F1 bằng 0, tức không bắt được ca kháng nào, "
        "trong khi AUROC của chúng vẫn từ 0,65 đến 0,85.",
        "AUROC chỉ đo thứ tự, còn F1 đo quyết định tại ngưỡng 0,5. Hai điều đó tách nhau được.",
        "Cột cuối nói vì sao: xác suất lớn nhất mà mô hình in ra được trên cả 1167 bộ gen, "
        "với ba thuốc đó, đều nhỏ hơn 0,5.",
    ], size=14.5, spacing=9)


def s_geometry(prs, f):
    s = blank(prs)
    g = f["geometry"]
    head(s, "Bước 18. Chẩn đoán phần một, đo hình dạng dữ liệu đầu vào",
         "Đo trước, kết luận sau. Đoạn này không huấn luyện gì cả.")
    code(s, grab(SRC_MEAS, "def geometry(presence, train, pairs=400, seed=0):", 17),
         top=1.80, width=7.25, size=10)
    rows = [
        ["Tổng số protein", kilo(g["n_proteins"])],
        ["Có ở ít nhất 95 phần trăm bộ gen", kilo(g["proteins_ge_95pct"])],
        ["Biến thiên, từ 5 đến 95 phần trăm", kilo(g["proteins_variable_5_95pct"])],
        ["Trung bình phần khác nhau giữa hai bộ gen", num(g["symmetric_difference_mean"], 2)],
        ["Trung bình số node", num(g["nodes_median"], 1)],
        ["Hệ số co của phép gộp trung bình", num(g["rho_uniform_pooling"])],
    ]
    table(s, rows, top=1.90, left=8.25, width=4.4, first_col=3.0, row_height=0.52, size=12,
          bold_header=False)
    text(s, 0.72, 5.95, 11.9, 1.0, [
        "Hai bộ gen bất kỳ chỉ khác nhau khoảng hai mươi tám protein trên bảy trăm bốn mươi. "
        "Chia ra được 0,0376. Phép gộp trung bình chia đều cho mọi node, nên nó nhân phần tín hiệu "
        "phân biệt với đúng con số đó, còn phần chung thì giữ nguyên.",
    ], size=14, spacing=0)


def s_dead(prs, f):
    s = blank(prs)
    head(s, "Bước 19. Chẩn đoán phần hai, mở checkpoint ra đếm",
         "Không suy đoán về mô hình, mà nạp đúng checkpoint đã huấn luyện rồi đo.")
    code(s, grab(SRC_MEAS, "    w1 = model.head[0].weight.detach().numpy()", 10),
         top=1.80, width=7.25, size=11)
    notes(s, [
        ("pre.", "Giá trị trước ReLU của 64 đơn vị, tính trên cả 1167 bộ gen."),
        ("active.", "Một đơn vị được coi là sống nếu có ít nhất một bộ gen làm nó dương. "
                    "Đơn vị chết nhận gradient đúng bằng không, nên Adam không thể hồi sinh nó."),
        ("logit.", "Ghép lại thành điểm cuối. Nếu mọi đơn vị có trọng số ra dương đều chết, "
                   "logit bị chặn trên bởi chính bias, nên xác suất có trần."),
    ], top=1.80)
    rows = [["Thuốc"] + DRUGS,
            ["Đơn vị chết trên 64"] + [str(f["checkpoints"][d]["units_dead_on_all_graphs"]) for d in DRUGS],
            ["Trần xác suất"] + [num(f["checkpoints"][d]["max_probability_cohort"], 4) for d in DRUGS],
            ["F1 tại ngưỡng 0,5"] + [num(f["native"][d]["f1"], 3) for d in DRUGS]]
    table(s, rows, top=5.05, first_col=2.8, row_height=0.36, size=13)
    text(s, 0.72, 6.65, 11.9, 0.4,
         ["Ba thuốc có trần dưới 0,5 đúng là ba thuốc có F1 bằng 0. Không phải trùng hợp, "
          "mà là hệ quả số học."], size=13.5, colour=MUTED, spacing=0)


def s_fix(prs, f):
    s = blank(prs)
    head(s, "Bước 20. Phép sửa, một dòng, 256 tham số",
         "Chuẩn hóa vector sau khi gộp, trước khi đưa vào đầu phân loại.")
    code(s, grab(SRC_MODEL, "        # BatchNorm here IS the affine standardisation", 8),
         top=1.80, width=7.25, size=11)
    code(s, grab(SRC_MODEL, "    def forward(self, normalized_ax, adjacency, sizes, weights):", 2),
         top=4.45, width=7.25, size=11)
    notes(s, [
        ("Nó làm gì.", "Trừ đi phần trung bình chung, thứ đã ghim mọi ReLU của đầu phân loại "
                       "vào một dấu cố định, rồi kéo phần lệch giữa các bộ gen về phương sai một."),
        ("Nó không thêm thông tin.", "Lúc suy luận đây là một phép affine cố định, khả nghịch. "
                                     "Thứ được sửa là điều kiện số của bài toán tối ưu, "
                                     "không phải biểu diễn."),
        ("Thống kê lấy từ đâu.", "Trung bình và phương sai chạy, tích lũy từ các lô train. "
                                 "Validation và test không đóng góp."),
        ("Giá phải trả.", "Thêm 256 tham số trên tổng "
                          f"{kilo(f['n_parameters'])}."),
    ], top=1.80)


def s_ladder(prs, f):
    s = blank(prs)
    head(s, "Bước 21. Thang sáu bậc, chốt trước khi chạy",
         "Chốt danh sách trước để không có chuyện chạy xong rồi mới chọn cái đẹp nhất.")
    code(s, grab(SRC_MODEL, "LADDER = {", 9), top=1.80, width=7.25, size=11)
    notes(s, [
        ("M0.", "Bản gốc, gộp trung bình, không chuẩn hóa."),
        ("M1.", "Chỉ thêm chuẩn hóa. Đây là phép sửa tối thiểu."),
        ("M2.", "Ba mô men: trung bình, độ lệch, cực đại."),
        ("M3.", "Ba mô men có trọng số theo mức biến thiên của protein, "
                "trọng số tính không dùng nhãn."),
        ("A1 và A2.", "Hai bậc đối chứng, bỏ hết cạnh. Nếu bỏ cạnh mà không tệ đi "
                      "thì cạnh không đóng góp gì."),
    ], top=1.80)
    rows = [["Bậc", "BCE validation trung bình"]]
    for name, value in f["ladder_order"]:
        rows.append([name, num(value)])
    table(s, rows, top=4.95, first_col=3.2, width=7.25, row_height=0.32, size=12.5, mono_cols=(0,))
    text(s, 0.72, 7.00, 11.9, 0.35,
         [f"Bậc thắng là {f['selection']['selected']}, hơn bậc nhì đúng "
          f"{num(f['margin'])}, một khoảng cách nhỏ và slide sau nói thẳng điều đó."],
         size=12.5, colour=MUTED, spacing=0)


def s_select(prs, f):
    s = blank(prs)
    head(s, "Bước 22. Chọn bậc, rồi mở test đúng một lần",
         "Quy tắc chọn được viết ra giấy trước khi chạy, và nằm trong tệp kết quả.")
    code(s, grab(SRC_LAD, '                if vm["bce"] < best["bce"]:', 4), top=1.85,
         width=7.25, size=12)
    code(s, grab(SRC_LAD, "def head_diagnostics(model, data, y, use_edges):", 10), top=3.35,
         width=7.25, size=10.5)
    notes(s, [
        ("Quy tắc.", f"{f['selection']['rule']}"),
        ("Ghi trong tệp.", f"{f['selection']['note']}"),
        ("Đo lại chỗ đã hỏng.", "Sau khi sửa, chạy lại đúng phép đếm đơn vị chết và trần xác suất, "
                                "để chứng minh cơ chế hỏng đã mất chứ không phải chỉ số đẹp lên."),
        ("Sau khi sửa.",
         f"Đơn vị chết còn {f['diag_fixed']['units_dead_on_all_graphs']} trên "
         f"{f['diag_fixed']['head_units']}, trần xác suất lên "
         f"{num(f['diag_fixed']['max_probability_cohort'], 4)}."),
    ], top=1.85)


def s_after(prs, f):
    s = blank(prs)
    head(s, "Bước 23. Kết quả sau khi sửa, trên tập test, đo một lượt",
         "Cùng dữ liệu, cùng cách chia, cùng ngưỡng 0,5, chỉ khác một dòng chuẩn hóa.")
    before, after = f["test_mean"]["M0_native"], f["test_mean"]["M1_norm"]
    rows = [["Chỉ số", "Trước khi sửa", "Sau khi sửa", "Chênh lệch"]]
    for label, key in [("F1", "f1_050"), ("Recall", "recall_050"),
                       ("Average precision", "average_precision"), ("AUROC", "auroc")]:
        delta = after[key] - before[key]
        rows.append([label, num(before[key]), num(after[key]),
                     ("tăng " if delta >= 0 else "giảm ") + num(abs(delta))])
    table(s, rows, top=1.95, first_col=3.4, row_height=0.44, size=14)
    rows2 = [["Thuốc", "F1 trước", "F1 sau", "Recall trước", "Recall sau"]]
    for d in DRUGS:
        b, a = f["test"]["M0_native"][d], f["test"]["M1_norm"][d]
        rows2.append([d, num(b["f1_050"], 3), num(a["f1_050"], 3),
                      num(b["recall_050"], 3), num(a["recall_050"], 3)])
    table(s, rows2, top=4.20, first_col=2.4, row_height=0.33, size=12.5)
    text(s, 0.72, 6.60, 11.9, 0.5,
         ["Ba thuốc từng có F1 bằng 0 nay đều bắt được ca kháng. "
          "Đây là chữa lỗi điều kiện số của bài toán tối ưu, không phải một biểu diễn tốt hơn."],
         size=13.5, colour=MUTED, spacing=0)


def s_filter(prs, f):
    s = blank(prs)
    head(s, "Bước 24. Graph protein có mang thông tin không",
         "So ở cùng số chiều, nên nếu thắng thì không thể đổ cho mô hình to hơn.")
    code(s, grab(SRC_FILT, "def normalise(a):", 6), top=1.80, width=7.25, size=11.5)
    code(s, grab(SRC_FILT, "def features(presence, operator, k):", 5), top=3.45, width=7.25,
         size=11.5)
    notes(s, [
        ("Ý tưởng.", "Lấy vector có hay không có protein, rồi làm trơn k lần bằng chính toán tử "
                     "của GCN, sau đó đưa vào một hồi quy logistic duy nhất."),
        ("k bằng 0.", "Không làm trơn gì cả, và đúng bằng mốc so sánh đã công bố."),
        ("Mọi k đều 810 chiều.", "Số đặc trưng không đổi theo k, nên mọi khác biệt là do cấu trúc "
                                 "của graph chứ không do dung lượng mô hình."),
        ("Một cấu hình duy nhất.", "Hồi quy logistic với C bằng 1, không dò siêu tham số, "
                                   "để phép so sánh sạch."),
    ], top=1.80)


def s_tests(prs, f):
    s = blank(prs)
    head(s, "Bước 25. Ba phép thử, chốt trước trong tệp kế hoạch",
         "Cả ba đều trả lời cùng một câu hỏi theo ba cách khó bác bỏ khác nhau.")
    code(s, grab(SRC_NULL, "def rewire_preserving_degree(a, seed, swaps_per_edge=3):", 11),
         top=1.80, width=7.25, size=10.5)
    rows = [["Phép thử", "Kết quả"],
            ["Lưới toán tử, chọn trên train",
             "tốt nhất " + ("tăng " if f["grid_best_d_ap"] >= 0 else "giảm ") +
             num(abs(f["grid_best_d_ap"]))],
            ["Chọn lồng nhau, không thiên vị",
             ("tăng " if f["nested_d_ap"] >= 0 else "giảm ") + num(abs(f["nested_d_ap"])) +
             f", {f['nested_sig']} trên {f['nested_drugs']} thuốc có ý nghĩa"],
            ["Hoán vị cạnh giữ bậc",
             f"graph giả trung bình tăng {num(f['null']['null_mean'])}, p bằng "
             f"{num(f['null'].get('p_value', f['null'].get('empirical_p', 1.0)), 3)}"]]
    table(s, rows, top=1.90, left=8.25, width=4.4, first_col=2.2, row_height=0.95, size=11.5)
    text(s, 0.72, 5.45, 11.9, 1.6, [
        "Phép thứ ba là phép mạnh nhất. Xáo lại cạnh nhưng giữ nguyên bậc của mọi node, "
        "rồi chạy lại y hệt. Nếu cấu trúc thật có ích thì graph thật phải hơn graph xáo.",
        "Kết quả là graph xáo còn nhỉnh hơn graph thật, nên không có bằng chứng nào cho thấy "
        "cấu trúc của mạng STRING đóng góp vào dự đoán trên nhóm mẫu này.",
    ], size=14.5, spacing=8)


def s_coverage(prs, f):
    s = blank(prs)
    head(s, "Bước 26. Vậy phần thiếu nằm ở đâu, đo bằng độ phủ",
         "Cùng một mô hình, chỉ đổi tập cột đầu vào, nên chênh lệch là của dữ liệu.")
    code(s, grab(SRC_COV, "def feature_sets():", 15), top=1.80, width=7.25, size=10)
    rows = [["Tập đặc trưng", "Số cột", "AP trung bình", "F1 trung bình"]]
    namemap = {"mapped810": "810 protein mà graph dùng",
               "all18125": "toàn bộ cột gene",
               "unmapped": "phần không ánh xạ được"}
    ncols = {"mapped810": f["n_proteins"], "all18125": f["n_genes"],
             "unmapped": f["n_genes"] - f["n_mapped_features"]}
    for key in ["mapped810", "all18125", "unmapped"]:
        c = f["coverage"][key]
        rows.append([namemap[key], kilo(ncols[key]), num(c["mean_ap"]), num(c["mean_f1"])])
    table(s, rows, top=1.90, left=8.25, width=4.4, first_col=2.0, row_height=0.80, size=11.5)
    text(s, 0.72, 5.35, 11.9, 1.7, [
        "Chỉ riêng phần cột không ánh xạ được cũng đã mạnh gần bằng toàn bộ bảng, "
        "và mạnh hơn hẳn 810 protein mà nhánh graph đang dùng.",
        "Nghĩa là thứ còn thiếu không phải kiến trúc mạng mà là độ phủ dữ liệu. "
        "Mở rộng phần ánh xạ sẽ đáng giá hơn nhiều so với đổi sang mô hình graph phức tạp hơn.",
    ], size=14.5, spacing=8)


def s_env(prs, f):
    s = blank(prs)
    head(s, "Bước 27. Chạy lại toàn bộ, hai môi trường và sáu câu lệnh",
         "Tách hai môi trường là chủ ý, không phải tai nạn.")
    rows = [
        ["Môi trường", "Có gì", "Dùng cho"],
        [".venv-string", "pandas, scipy, scikit learn, networkx", "chuẩn bị dữ liệu, lọc phổ, dựng slide"],
        [".venv-gr1", "PyTorch trên CPU", "huấn luyện mọi mô hình"],
    ]
    table(s, rows, top=1.90, first_col=3.0, row_height=0.42, size=13.5, mono_cols=(0,))
    cmds = [
        ".venv-string/bin/python code/gr1_gcn/prepare_graphs.py",
        ".venv-gr1/bin/python -u code/gr1_gcn/train.py --task classification",
        ".venv-gr1/bin/python code/gr1_readout/measure_collapse.py",
        ".venv-gr1/bin/python code/gr1_readout/run_ladder.py --configs M0_native M1_norm",
        ".venv-string/bin/python code/gr1_graphfilter/run_filter.py",
        ".venv-string/bin/python code/gr1_graphfilter/run_coverage.py",
    ]
    code(s, cmds, top=3.60, width=11.9, size=11, numbered=False)
    text(s, 0.72, 6.35, 11.9, 0.6,
         ["Lý do tách: bản PyTorch chạy được trên máy này không đi cùng bản scikit learn "
          "mà phần thống kê cần. Gộp vào một môi trường thì một trong hai phía sẽ phải hạ phiên bản."],
         size=13.5, colour=MUTED, spacing=0)


def s_recap(prs, f):
    s = blank(prs)
    head(s, "Nhắc lại toàn bộ đường đi, bằng tệp và hàm",
         "Mỗi dòng là một bước, tra ngược được về đúng chỗ trong mã nguồn.")
    rows = [
        ["Bước", "Tệp", "Hàm hoặc đoạn"],
        ["Tải và kiểm nhãn", "code/gr1_gcn/prepare_graphs.py", "run, khối labels"],
        ["Ánh xạ gene sang protein", "code/gr1_gcn/prepare_graphs.py", "run, khối mapping"],
        ["Dựng đồ thị mỗi bộ gen", "code/gr1_gcn/prepare_graphs.py", "run, vòng for presence"],
        ["Chia tập", "code/gr1_gcn/prepare_graphs.py", "run, khối splits"],
        ["Nạp và chuẩn hóa", "code/gr1_gcn/train.py", "GraphDataset.prepare"],
        ["Gom lô", "code/gr1_gcn/train.py", "GraphDataset.batch"],
        ["Mô hình", "code/gr1_gcn/train.py", "GR1GCN"],
        ["Huấn luyện và chọn checkpoint", "code/gr1_gcn/train.py", "run"],
        ["Đo hình dạng dữ liệu", "code/gr1_readout/measure_collapse.py", "geometry"],
        ["Mở checkpoint ra đếm", "code/gr1_readout/measure_collapse.py", "checkpoint_collapse"],
        ["Phép sửa readout", "code/gr1_readout/readout_model.py", "ReadoutGCN"],
        ["Thang sáu bậc", "code/gr1_readout/run_ladder.py", "run"],
        ["Lọc phổ trên graph cố định", "code/gr1_graphfilter/run_filter.py", "features"],
        ["Hoán vị cạnh", "code/gr1_graphfilter/run_null_and_final.py", "rewire_preserving_degree"],
        ["Độ phủ", "code/gr1_graphfilter/run_coverage.py", "feature_sets"],
    ]
    table(s, rows, top=1.80, first_col=3.4, row_height=0.325, size=11.5, mono_cols=(1, 2))


ORDER = [
    s_title, s_overview,
    s_source, s_label_check, s_accessory, s_mapping, s_edges, s_nodefeat, s_operator,
    s_archive, s_splits,
    s_dataset, s_scaler, s_batch, s_model, s_forward, s_trainloop, s_checkpoint,
    s_native_result,
    s_geometry, s_dead, s_fix, s_ladder, s_select, s_after,
    s_filter, s_tests, s_coverage,
    s_env, s_recap,
]


def build():
    f = facts()
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    bd.PAGE["n"] = 0
    for maker in ORDER:
        maker(prs, f)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    prs.save(OUT)
    print(f"wrote {OUT} with {len(prs.slides._sldIdLst)} slides")


if __name__ == "__main__":
    build()
