"""English version of deck 52, made by replacing text run by run in the built deck.

Layout, fonts, tables and code blocks are left untouched; only prose runs are
translated and number formats switched (0,171 -> 0.171, 18.125 -> 18,125).

    python code/gr1_gcn/translate_pipeline_deck_en.py
"""
import re
import sys
from pathlib import Path

from pptx import Presentation
from pptx.enum.shapes import MSO_SHAPE_TYPE

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "slides" / "52_pipeline_graph_tu_du_lieu_den_model.pptx"
DST = ROOT / "slides" / "52_pipeline_graph_from_data_to_model_english.pptx"

T = {
    # 1
    "Nhánh graph, đi hết một lượt: từ dữ liệu thô đến mô hình đã huấn luyện":
        "The graph branch, end to end: from raw data to the trained model",
    "Mỗi bước có một slide, mỗi slide có đoạn code thật của bước đó.":
        "Each step has one slide, and each slide shows the real code for that step.",
    "Code trên slide được trích thẳng từ tệp nguồn lúc dựng deck, không gõ lại, nên slide không thể lệch với code đang chạy.":
        "The code on the slides is extracted straight from the source files when the deck is built, not retyped, so the slides cannot drift from the code that actually runs.",
    "Mọi con số đọc từ tệp kết quả trong thư mục results.":
        "Every number is read from the result files in the results folder.",
    "1.167 bộ gen Salmonella Typhimurium, năm kháng sinh, một đồ thị protein cho mỗi bộ gen":
        "1,167 Salmonella Typhimurium genomes, five antibiotics, one protein graph per genome",
    # 2
    "Toàn bộ đường đi trong một hình": "The whole path in one picture",
    "Hàng trên là dữ liệu, hàng dưới là mô hình. Mỗi ô là một slide ở sau.":
        "The top row is data, the bottom row is the model. Each box is a slide later on.",
    "Dữ liệu gốc": "Source data",
    "NARMS và bài báo": "NARMS and the paper",
    "nhãn năm thuốc": "labels for five drugs",
    "Ma trận gene": "Gene matrix",
    "1.167 nhân 18.125": "1,167 by 18,125",
    "có hay không có": "presence or absence",
    "Ánh xạ protein": "Protein mapping",
    "812 cột gene": "812 gene columns",
    "thành 810 protein": "onto 810 proteins",
    "Mạng STRING": "STRING network",
    "19.461 cạnh": "19,461 edges",
    "cố định cho mọi bộ gen": "fixed for every genome",
    "Một đồ thị mỗi bộ gen": "One graph per genome",
    "trung bình 740,5 node": "740.5 nodes on average",
    "ba đặc trưng mỗi node": "three features per node",
    "Chia tập": "Data split",
    "70 phần trăm, 10, 20": "70 percent, 10, 20",
    "phân tầng, seed 42": "stratified, seed 42",
    "Mô hình GCN": "GCN model",
    "25.345 tham số": "25,345 parameters",
    "gộp trung bình": "mean pooling",
    "Đo trên test": "Test evaluation",
    "đúng một lượt": "exactly once",
    "ngưỡng cố định 0,5": "fixed threshold 0.5",
    "Sau khi đi hết hàng dưới, ba slide cuối nói vì sao mô hình đầu tiên hỏng, sửa thế nào, và graph có thật sự giúp hay không.":
        "After the bottom row, the last three slides explain why the first model failed, how it was fixed, and whether the graph really helps.",
    # 3
    "Bước 1. Nhãn lấy đúng từ tệp của bài báo gốc":
        "Step 1. Labels taken exactly from the original paper",
    "Không tự dựng lại nhãn từ nồng độ ức chế, vì như vậy là thay dữ liệu của họ.":
        "The labels are not rebuilt from inhibitory concentrations, because that would replace their data.",
    "Tệp nhãn tải thẳng từ kho của tác giả và ghim theo một commit cố định, nên chạy lại ở máy khác vẫn ra đúng tệp đó. Mỗi thuốc một tệp, một cột, giá trị 0 hoặc 1. Dòng print in hình dạng và vài dòng đầu để biết chắc đã đọc đúng tệp.":
        "The label files are downloaded straight from the authors' repository and pinned to a fixed commit, so a rerun on another machine yields exactly the same files. One file per drug, one column, values 0 or 1. The print line shows the shape and the first rows to confirm the right file was read.",
    "Thuốc": "Drug",
    "Số ca kháng": "Resistant cases",
    "Tỷ lệ kháng": "Resistance rate",
    "Tỷ lệ kháng thấp là lý do về sau phải nhìn F1 và average precision, chứ không nhìn accuracy.":
        "The low resistance rate is why we later look at F1 and average precision rather than accuracy.",
    # 4
    "Bước 2. Ba lần chặn sai trước khi dùng nhãn":
        "Step 2. Three guards before the labels are used",
    "Nếu một trong ba điều kiện hỏng thì chương trình dừng, không chạy tiếp với dữ liệu sai.":
        "If any of the three conditions fails, the program stops rather than continue with wrong data.",
    "Đúng một cột.": "Exactly one column.",
    "  Tệp nhãn phải có đúng một cột kiểu hình. Nếu bài báo đổi định dạng thì dừng ngay, không đoán.":
        "  The label file must have exactly one phenotype column. If the paper changes the format, stop at once, no guessing.",
    "Chỉ 0 và 1.": "Only 0 and 1.",
    "  Không chấp nhận mã S, I, R lẫn vào, cũng không tự quy đổi.":
        "  No S, I, R codes may slip in, and nothing is converted automatically.",
    "Khớp từng mã bộ gen.": "Every genome ID matches.",
    "  Nhãn phải phủ đúng tập bộ gen của ma trận gene. Thiếu một dòng là dừng.":
        "  The labels must cover exactly the genome set of the gene matrix. One missing row and it stops.",
    "Ghi dấu vân tay.": "Fingerprint recorded.",
    "  Mỗi tệp được băm sha256 và lưu vào manifest, để sau này chứng minh đã dùng đúng tệp nào.":
        "  Each file is hashed with sha256 and stored in the manifest, to prove later exactly which file was used.",
    # 5
    "Bước 3. Ma trận gene phụ trợ, đầu vào của mọi nhánh":
        "Step 3. The accessory gene matrix, input to every branch",
    "Roary so các bộ gen rồi sinh một bảng có hay không có.":
        "Roary compares the genomes and produces a presence or absence table.",
    "Thứ nguyên": "Dimensions",
    "1.167 bộ gen nhân 18.125 cột gene": "1,167 genomes by 18,125 gene columns",
    "Mỗi ô": "Each cell",
    "1 nếu cụm gene đó có trong bộ gen, 0 nếu không":
        "1 if the gene cluster is present in the genome, 0 otherwise",
    "Tệp": "File",
    "Nguồn": "Source",
    "chính tệp của bài báo gốc, chép vào thư mục thí nghiệm này":
        "the original paper's own file, copied into this experiment folder",
    "Bốn tệp nguồn được chép vào một thư mục riêng của thí nghiệm, nên thí nghiệm không phụ thuộc trạng thái của các thư mục khác.":
        "The four source files are copied into a folder dedicated to the experiment, so it does not depend on the state of any other folder.",
    # 6
    "Bước 4. Từ cột gene sang protein của STRING":
        "Step 4. From gene columns to STRING proteins",
    "Chỉ 812 trong 18.125 cột khớp được, và chúng dồn về 810 protein.":
        "Only 812 of the 18,125 columns can be matched, and they collapse onto 810 proteins.",
    "Chỉ lấy dòng đã duyệt.": "Accepted rows only.",
    "  Bảng ánh xạ có cột status; chỉ dòng accepted được dùng.":
        "  The mapping table has a status column; only accepted rows are used.",
    "Nhiều cột về một protein.": "Several columns, one protein.",
    "  Roary hay xé một gene thành nhiều cột, nên lấy phép max: protein coi là có nếu bất kỳ cột nào của nó bằng 1.":
        "  Roary often splits one gene into several columns, so we take the max: a protein counts as present if any of its columns equals 1.",
    "Thứ tự node là cố định.": "Node order is fixed.",
    "  nodes được sắp xếp, nên node thứ i luôn là cùng một protein ở mọi bộ gen và ở mọi lần chạy.":
        "  nodes is sorted, so node i is always the same protein in every genome and in every run.",
    "Chiều dài protein.": "Protein length.",
    "  Lấy từ bảng thông tin protein của STRING, có kiểm tra dương và hữu hạn.":
        "  Taken from the STRING protein info table, checked to be positive and finite.",
    "Đây là chỗ mất mát lớn nhất của cả nhánh graph: mô hình chỉ còn nhìn thấy 810 protein, trong khi bảng gốc có 18.125 cột. Slide về độ phủ ở cuối đo đúng cái giá này.":
        "This is the biggest loss in the whole graph branch: the model only sees 810 proteins, while the original table has 18,125 columns. The coverage slide near the end measures exactly this cost.",
    # 7
    "Bước 5. Cạnh của mạng STRING": "Step 5. Edges of the STRING network",
    "Một mạng cố định gồm 19.461 cạnh, dùng chung cho mọi bộ gen.":
        "One fixed network of 19,461 edges, shared by every genome.",
    "Không đặt ngưỡng mới.": "No new cutoff.",
    "  Dùng toàn bộ cạnh của bản phát hành STRING 12.0, không cắt theo điểm tin cậy.":
        "  All edges of the STRING 12.0 release are used, with no cut on the confidence score.",
    "Bỏ tự nối.": "Self loops removed.",
    "  keep loại các cạnh nối một protein với chính nó; tự nối sẽ được thêm lại một cách có kiểm soát ở bước toán tử.":
        "  keep drops edges that join a protein to itself; self loops are added back in a controlled way at the operator step.",
    "Điểm tin cậy không làm trọng số.": "Confidence is not an edge weight.",
    "  Ma trận kề để tính tích chập là không trọng số. Điểm tin cậy đi vào mô hình như một đặc trưng của node.":
        "  The adjacency matrix used for convolution is unweighted. The confidence score enters the model as a node feature.",
    # 8
    "Bước 6. Cắt đồ thị con và tính ba đặc trưng cho mỗi node":
        "Step 6. Cut the subgraph, compute three node features",
    "Đây là vòng lặp chạy qua từng bộ gen, nên mỗi bộ gen ra một đồ thị riêng.":
        "This loop runs over each genome, so every genome gets its own graph.",
    "Node.": "Nodes.",
    "  Chỉ những protein có mặt trong bộ gen đó.":
        "  Only the proteins present in that genome.",
    "Cạnh.": "Edges.",
    "  Chỉ cạnh STRING nối hai protein cùng có mặt, đó là ý của phép and trên dòng on.":
        "  Only STRING edges joining two proteins that are both present, which is what the and on the on line means.",
    "Đặc trưng 1, bậc.": "Feature 1, degree.",
    "  Số cạnh chạm vào node, tính trong chính đồ thị con này, không phải bậc trong mạng đầy đủ.":
        "  Number of edges touching the node, counted within this subgraph, not the degree in the full network.",
    "Đặc trưng 2, điểm trung bình.": "Feature 2, mean score.",
    "  Trung bình điểm tin cậy của các cạnh chạm vào node. Node cô lập nhận 0, nhờ tham số where.":
        "  Mean confidence score of the edges touching the node. Isolated nodes get 0, thanks to the where argument.",
    "Đặc trưng 3, chiều dài.": "Feature 3, length.",
    "  Chiều dài chuỗi protein, không phụ thuộc bộ gen.":
        "  Protein sequence length, independent of the genome.",
    "Kết quả: trung bình 740,5 node và 17416 cạnh mỗi đồ thị, ít nhất 663 node, nhiều nhất 757, nhiều nhất 2 node cô lập.":
        "Result: on average 740.5 nodes and 17,416 edges per graph, at least 663 nodes, at most 757, and at most 2 isolated nodes.",
    # 9
    "Bước 7. Toán tử tích chập, viết thẳng bằng ma trận thưa":
        "Step 7. The convolution operator, in sparse matrices",
    "Đây đúng là phép toán mặc định của GCNConv, nhưng tính sẵn một lần rồi cất đi.":
        "This is exactly the default GCNConv operation, but computed once and stored.",
    "Tự nối.": "Self loops.",
    "  self_nodes thêm đường chéo, nên mỗi node luôn giữ lại thông tin của chính nó.":
        "  self_nodes adds the diagonal, so each node always keeps its own information.",
    "Chuẩn hóa đối xứng.": "Symmetric normalization.",
    "  inverse là một chia căn bậc hai của bậc cộng một, nhân hai đầu, nên hàng nào cũng có tổng trọng số cỡ một.":
        "  inverse is one over the square root of degree plus one, applied at both ends, so every row has a total weight of about one.",
    "Vì sao phải chuẩn hóa.": "Why normalize.",
    "  Nếu không, node bậc cao sẽ lấn át và giá trị sẽ phình lên sau mỗi lớp.":
        "  Otherwise high degree nodes would dominate and values would blow up after each layer.",
    "Lưu sẵn tích.": "Product cached.",
    "  aggregated là ma trận kề nhân đặc trưng, tính một lần ở đây. Lúc huấn luyện chỉ còn nhân với ma trận trọng số.":
        "  aggregated is the adjacency matrix times the features, computed once here. Training only has to multiply by the weight matrix.",
    # 10
    "Bước 8. Gói toàn bộ đồ thị vào một tệp duy nhất":
        "Step 8. Pack all graphs into a single file",
    "Tất cả đồ thị nối đuôi nhau trong mảng phẳng, có con trỏ để cắt lại.":
        "All graphs are concatenated into flat arrays, with pointers to slice them back.",
    "Mảng": "Array",
    "Nội dung": "Contents",
    "ba đặc trưng của mọi node, nối đuôi nhau theo thứ tự bộ gen":
        "the three features of every node, concatenated in genome order",
    "tích ma trận kề chuẩn hóa với x, tính sẵn để huấn luyện nhanh":
        "product of the normalized adjacency with x, precomputed for fast training",
    "tổng mỗi hàng của ma trận kề, cần khi đổi gốc chuẩn hóa":
        "row sums of the adjacency matrix, needed when the features are recentred",
    "ba mảng của dạng thưa CSR, cho từng đồ thị":
        "the three arrays of the sparse CSR format, for each graph",
    "con trỏ nói đồ thị thứ i chiếm đoạn nào trong mảng phẳng":
        "pointers telling which segment of the flat arrays graph i occupies",
    "mã bộ gen, nhãn, tên thuốc": "genome IDs, labels, drug names",
    "Lưu phẳng như vậy để tệp không cần pickle, nên đọc lại được ở bất kỳ phiên bản nào.":
        "Storing it flat means the file needs no pickle, so it can be read back under any version.",
    # 11
    "Bước 9. Chia tập, phân tầng riêng cho từng thuốc":
        "Step 9. Data split, stratified separately for each drug",
    "Chia một lần, ghi ra tệp, mọi thí nghiệm sau đều đọc lại đúng tệp đó.":
        "Split once, written to a file, and every later experiment reads that same file.",
    "Hai lần cắt.": "Two cuts.",
    "  Cắt 20 phần trăm làm test trước, rồi cắt tiếp 12,5 phần trăm của phần còn lại làm validation, ra đúng tỷ lệ 70, 10, 20.":
        "  First cut 20 percent as test, then cut 12.5 percent of the remainder as validation, giving exactly 70, 10, 20.",
    "Phân tầng.": "Stratified.",
    "  stratify giữ tỷ lệ ca kháng giống nhau ở ba tập, điều này quan trọng vì ca kháng rất ít.":
        "  stratify keeps the share of resistant cases equal across the three sets, which matters because resistant cases are rare.",
    "Khẳng định không giẫm chân.": "No overlap, asserted.",
    "  Dòng assert bắt buộc ba tập rời nhau.":
        "  The assert line forces the three sets to be disjoint.",
    "Riêng từng thuốc.": "Per drug.",
    "  Mỗi thuốc có tỷ lệ kháng khác nhau nên có cách chia riêng.":
        "  Each drug has a different resistance rate, so each gets its own split.",
    "Ca kháng trong test": "Resistant in test",
    "Cách chia ngẫu nhiên này là của báo cáo gốc. Nó rò rỉ dòng vô tính, và phép chia theo dòng được làm riêng ở một thí nghiệm khác.":
        "This random split comes from the original report. It leaks clonal lineages, and the lineage based split is done in a separate experiment.",
    # 12
    "Bước 10. Lớp nạp dữ liệu, chỉ mở tệp một lần":
        "Step 10. The data loader, opening the file only once",
    "Mọi mảng nằm sẵn trong bộ nhớ, vòng huấn luyện chỉ cắt lát.":
        "Every array already sits in memory; the training loop only slices.",
    "Không pickle.": "No pickle.",
    "  allow_pickle bằng False, nên tệp chỉ chứa mảng số thuần, không chứa đối tượng Python nào.":
        "  allow_pickle is False, so the file holds only plain numeric arrays and no Python objects.",
    "Giữ nguyên dạng thưa.": "Stays sparse.",
    "  crow, columns, values là ba mảng của dạng CSR. Không bao giờ bung ra ma trận đặc, vì như thế sẽ tốn bộ nhớ vô ích.":
        "  crow, columns, values are the three CSR arrays. They are never expanded into a dense matrix, which would waste memory.",
    "Một đối tượng dùng lại cho cả năm thuốc.": "One object reused for all five drugs.",
    "  Chỉ phần nhãn và phần chia tập đổi theo thuốc.":
        "  Only the labels and the split change with the drug.",
    # 13
    "Bước 11. Chuẩn hóa đặc trưng, và chỉ bằng dữ liệu train":
        "Step 11. Feature scaling, using training data only",
    "Đây là chỗ dễ rò rỉ nhất trong cả pipeline, nên code viết thẳng chứ không gọi thư viện.":
        "This is the easiest place to leak in the whole pipeline, so the code is written out rather than calling a library.",
    "Chỉ gộp node của train.": "Training nodes only.",
    "  Vòng for chỉ chạy qua chỉ số train, nên trung bình và độ lệch không hề nhìn thấy validation hay test.":
        "  The for loop runs over training indices only, so the mean and standard deviation never see validation or test.",
    "Tính một lượt.": "Single pass.",
    "  Cộng dồn tổng và tổng bình phương, rồi suy ra trung bình và độ lệch, không cần giữ lại toàn bộ dữ liệu.":
        "  Accumulate the sum and the sum of squares, then derive the mean and standard deviation, with no need to hold all the data.",
    "Chặn chia cho không.": "Guard against division by zero.",
    "  maximum với một phần mười mũ mười hai, phòng trường hợp một đặc trưng không đổi.":
        "  maximum with one over ten to the twelfth, in case a feature is constant.",
    "Mẹo ở dòng cuối.": "The trick on the last line.",
    "  Vì ax đã là ma trận kề nhân đặc trưng, muốn chuẩn hóa đặc trưng thì phải trừ đi tổng hàng nhân trung bình, đó là vai trò của aones.":
        "  Since ax is already adjacency times features, scaling the features means subtracting the row sum times the mean, which is the role of aones.",
    "Lưu lại.": "Saved.",
    "  scaler được cất vào checkpoint, nên lúc dùng lại mô hình không ai phải đoán lại con số chuẩn hóa.":
        "  The scaler is stored in the checkpoint, so nobody has to guess the scaling numbers when the model is reused.",
    # 14
    "Bước 12. Gom một lô bộ gen thành một đồ thị chéo khối":
        "Step 12. Batch genomes into one block diagonal graph",
    "Ba mươi hai đồ thị ghép thành một, không có cạnh nào nối hai bộ gen.":
        "Thirty two graphs are merged into one, with no edge joining two genomes.",
    "Vì sao ghép.": "Why merge.",
    "  Nhân một ma trận thưa lớn nhanh hơn nhiều so với nhân ba mươi hai ma trận nhỏ.":
        "  One large sparse multiplication is much faster than thirty two small ones.",
    "Dịch chỉ số.": "Index shifting.",
    "  node_offset dịch số hiệu node, edge_offset dịch con trỏ hàng, nhờ vậy các khối không chồng lên nhau.":
        "  node_offset shifts node numbers and edge_offset shifts row pointers, so the blocks never overlap.",
    "Chú thích quan trọng.": "An important comment.",
    "  Mỗi indptr mang sẵn một số không ở đầu, nên khi nối phải cộng thêm i, đó là lý do có n0 cộng i trên dòng csr.":
        "  Each indptr carries a leading zero, so concatenation must add i, which is why n0 plus i appears on the csr line.",
    "  Danh sách số node của từng đồ thị, dùng để cắt lại sau khi gộp.":
        "  The node count of each graph, used to slice the batch apart again afterwards.",
    "Không rò rỉ giữa các mẫu.": "No leakage between samples.",
    "  Vì ma trận là chéo khối, thông tin không chảy từ bộ gen này sang bộ gen khác.":
        "  Because the matrix is block diagonal, information cannot flow from one genome to another.",
    # 15
    "Bước 13. Mô hình, nguyên văn": "Step 13. The model, verbatim",
    "Đúng kiến trúc của báo cáo GR1, tổng cộng 25.345 tham số.":
        "Exactly the architecture of the GR1 report, 25,345 parameters in total.",
    "Hai lớp tích chập.": "Two convolution layers.",
    "  w1 đưa ba đặc trưng lên 128 chiều, w2 giữ 128 chiều.":
        "  w1 lifts the three features to 128 dimensions, w2 keeps 128 dimensions.",
    "Khởi tạo Xavier.": "Xavier initialization.",
    "  Giữ phương sai tín hiệu ổn định qua các lớp.":
        "  Keeps the signal variance stable across layers.",
    "Cộng bias sau khi gộp.": "Bias added after aggregation.",
    "  Đúng thứ tự của GCNConv, và đây là chi tiết dễ làm sai.":
        "  The same order as GCNConv, and a detail that is easy to get wrong.",
    "Đầu phân loại.": "Classification head.",
    "  128 xuống 64, ReLU, Dropout 0,3, rồi 64 xuống 1.":
        "  128 down to 64, ReLU, Dropout 0.3, then 64 down to 1.",
    "Không có sigmoid.": "No sigmoid.",
    "  Mô hình trả về logit. Sigmoid chỉ áp lúc đánh giá, vì hàm mất mát đã gộp sẵn sigmoid cho ổn định số.":
        "  The model returns a logit. Sigmoid is applied only at evaluation, because the loss already folds in the sigmoid for numerical stability.",
    # 16
    "Bước 14. Đường truyền thẳng, bốn dòng": "Step 14. The forward pass, four lines",
    "Chỗ này quyết định toàn bộ tính chất của mô hình, nên đọc kỹ từng dòng.":
        "This part determines every property of the model, so each line deserves a careful read.",
    "Dòng 2 và 3, mẹo tính.": "Lines 2 and 3, the trick.",
    "  Vì nhân ma trận có tính kết hợp, ma trận kề nhân đặc trưng có thể tính sẵn, nên lớp thứ nhất không cần phép nhân thưa nào.":
        "  Because matrix multiplication is associative, adjacency times features can be precomputed, so the first layer needs no sparse multiplication.",
    "Dòng 5.": "Line 5.",
    "  Lớp thứ hai thì phải nhân thưa thật, vì đầu vào của nó đã bị trọng số biến đổi.":
        "  The second layer does need a real sparse multiplication, because its input has already been transformed by the weights.",
    "Dòng 6, chỗ hỏng.": "Line 6, where it breaks.",
    "  Gộp bằng trung bình cộng trên toàn bộ node. Hai bộ gen khác nhau chỉ ở khoảng hai mươi tám trên bảy trăm bốn mươi node, nên hai vector gộp gần như trùng nhau.":
        "  Pooling is a plain mean over all nodes. Two genomes differ in only about twenty eight of seven hundred and forty nodes, so the two pooled vectors nearly coincide.",
    "Dòng 7.": "Line 7.",
    "  squeeze bỏ chiều cuối, trả về một số cho mỗi bộ gen.":
        "  squeeze drops the last dimension, returning one number per genome.",
    "Hệ số co đo được: trung bình phần khác nhau chia trung bình số node bằng 0,0376. Toàn bộ phần phân biệt được nén xuống còn ngần ấy.":
        "Measured shrinkage factor: the mean difference divided by the mean node count is 0.0376. All of the discriminative part is squeezed down to that.",
    # 17
    "Bước 15. Vòng huấn luyện": "Step 15. The training loop",
    "Hai trăm epoch, lô 32, Adam với tốc độ học 0,001, không dừng sớm.":
        "Two hundred epochs, batch size 32, Adam with learning rate 0.001, no early stopping.",
    "Xáo thứ tự mỗi epoch.": "Reshuffled every epoch.",
    "  rng được gieo cố định nên thứ tự xáo cũng tái lập được.":
        "  rng has a fixed seed, so the shuffle order is reproducible too.",
    "zero_grad trước mỗi lô.": "zero_grad before each batch.",
    "  Nếu quên, gradient sẽ cộng dồn và mô hình học sai.":
        "  If forgotten, gradients accumulate and the model learns the wrong thing.",
    "Chặn số vô hạn.": "Guard against infinities.",
    "  Nếu mất mát không hữu hạn thì dừng ngay, không chạy tiếp để rồi ra kết quả vô nghĩa.":
        "  If the loss is not finite, stop at once rather than run on to a meaningless result.",
    "Đo validation mỗi epoch.": "Validation every epoch.",
    "  inference chạy ở chế độ eval nên Dropout tắt.":
        "  inference runs in eval mode, so Dropout is off.",
    "Ghi lịch sử.": "History logged.",
    "  Mỗi epoch ghi một dòng vào tệp history, để sau vẽ được đường học.":
        "  Each epoch writes one row to the history file, so learning curves can be drawn later.",
    "Không dừng sớm là chủ ý: chọn điểm dừng bằng validation thì đã có bước chọn checkpoint ở slide sau, thêm dừng sớm nữa chỉ làm quy trình khó mô tả hơn mà không được gì.":
        "No early stopping is deliberate: the stopping point is already chosen on validation by the checkpoint selection on the next slide, and early stopping on top would only make the procedure harder to describe for no gain.",
    # 18
    "Bước 16. Chọn mô hình chỉ theo validation": "Step 16. Model selection on validation only",
    "Test không hề xuất hiện trong đoạn này.": "Test never appears in this code.",
    "Tiêu chí.": "Criterion.",
    "  Mất mát BCE trên validation, không dùng F1, vì F1 phụ thuộc ngưỡng và như vậy là lén chọn thêm một siêu tham số.":
        "  BCE loss on validation, not F1, because F1 depends on the threshold and that would quietly tune one more hyperparameter.",
    "Lưu ngay.": "Saved at once.",
    "  Ghi ra đĩa mỗi lần cải thiện, nên nếu máy chết giữa chừng vẫn còn checkpoint.":
        "  Written to disk on every improvement, so a checkpoint survives if the machine dies midway.",
    "Lưu kèm scaler.": "Scaler saved alongside.",
    "  Checkpoint mang theo trung bình và độ lệch của train, nên dùng lại mô hình không cần dựng lại dữ liệu.":
        "  The checkpoint carries the training mean and standard deviation, so the model can be reused without rebuilding the data.",
    "Ngưỡng cố định 0,5, viết thẳng trong hàm, không dò theo dữ liệu.":
        "A fixed threshold of 0.5, hard coded in the function, not tuned on the data.",
    # 19
    "Bước 17. Kết quả của mô hình nguyên bản trên test":
        "Step 17. Results of the original model on test",
    "Đây là lúc vấn đề lộ ra, và nó không lộ ra ở cột AUROC.":
        "This is where the problem shows up, and it does not show up in the AUROC column.",
    "Trần xác suất": "Probability ceiling",
    "Ba thuốc AXO, CHL, FOX có F1 bằng 0, tức không bắt được ca kháng nào, trong khi AUROC của chúng vẫn từ 0,65 đến 0,85.":
        "Three drugs, AXO, CHL and FOX, have F1 equal to 0, meaning not a single resistant case is caught, while their AUROC is still between 0.65 and 0.85.",
    "AUROC chỉ đo thứ tự, còn F1 đo quyết định tại ngưỡng 0,5. Hai điều đó tách nhau được.":
        "AUROC measures only ranking, whereas F1 measures the decision at the 0.5 threshold. The two can come apart.",
    "Cột cuối nói vì sao: xác suất lớn nhất mà mô hình in ra được trên cả 1167 bộ gen, với ba thuốc đó, đều nhỏ hơn 0,5.":
        "The last column says why: the largest probability the model can output across all 1,167 genomes is, for those three drugs, below 0.5.",
    # 20
    "Bước 18. Chẩn đoán phần một, đo hình dạng dữ liệu đầu vào":
        "Step 18. Diagnosis part one, the geometry of the input",
    "Đo trước, kết luận sau. Đoạn này không huấn luyện gì cả.":
        "Measure first, conclude later. Nothing is trained in this code.",
    "Tổng số protein": "Total proteins",
    "Có ở ít nhất 95 phần trăm bộ gen": "Present in at least 95 percent of genomes",
    "Biến thiên, từ 5 đến 95 phần trăm": "Variable, from 5 to 95 percent",
    "Trung bình phần khác nhau giữa hai bộ gen": "Mean difference between two genomes",
    "Trung bình số node": "Mean node count",
    "Hệ số co của phép gộp trung bình": "Shrinkage factor of mean pooling",
    "Hai bộ gen bất kỳ chỉ khác nhau khoảng hai mươi tám protein trên bảy trăm bốn mươi. Chia ra được 0,0376. Phép gộp trung bình chia đều cho mọi node, nên nó nhân phần tín hiệu phân biệt với đúng con số đó, còn phần chung thì giữ nguyên.":
        "Any two genomes differ by only about twenty eight proteins out of seven hundred and forty. The ratio is 0.0376. Mean pooling divides evenly over all nodes, so it multiplies the discriminative signal by exactly that number, while the shared part is kept intact.",
    # 21
    "Bước 19. Chẩn đoán phần hai, mở checkpoint ra đếm":
        "Step 19. Diagnosis part two, inspect the checkpoint",
    "Không suy đoán về mô hình, mà nạp đúng checkpoint đã huấn luyện rồi đo.":
        "No guessing about the model: load the actual trained checkpoint and measure.",
    "  Giá trị trước ReLU của 64 đơn vị, tính trên cả 1167 bộ gen.":
        "  The value before ReLU of the 64 units, computed over all 1,167 genomes.",
    "  Một đơn vị được coi là sống nếu có ít nhất một bộ gen làm nó dương. Đơn vị chết nhận gradient đúng bằng không, nên Adam không thể hồi sinh nó.":
        "  A unit counts as alive if at least one genome makes it positive. A dead unit receives a gradient of exactly zero, so Adam cannot revive it.",
    "  Ghép lại thành điểm cuối. Nếu mọi đơn vị có trọng số ra dương đều chết, logit bị chặn trên bởi chính bias, nên xác suất có trần.":
        "  Combined into the final score. If every unit with a positive output weight is dead, the logit is bounded above by the bias itself, so the probability has a ceiling.",
    "Đơn vị chết trên 64": "Dead units out of 64",
    "F1 tại ngưỡng 0,5": "F1 at threshold 0.5",
    "Ba thuốc có trần dưới 0,5 đúng là ba thuốc có F1 bằng 0. Không phải trùng hợp, mà là hệ quả số học.":
        "The three drugs with a ceiling below 0.5 are exactly the three with F1 equal to 0. Not a coincidence, but an arithmetic consequence.",
    # 22
    "Bước 20. Phép sửa, một dòng, 256 tham số": "Step 20. The fix, one line, 256 parameters",
    "Chuẩn hóa vector sau khi gộp, trước khi đưa vào đầu phân loại.":
        "Normalize the vector after pooling, before it enters the classification head.",
    "Nó làm gì.": "What it does.",
    "  Trừ đi phần trung bình chung, thứ đã ghim mọi ReLU của đầu phân loại vào một dấu cố định, rồi kéo phần lệch giữa các bộ gen về phương sai một.":
        "  Subtracts the common mean, which had pinned every ReLU of the head to a fixed sign, then rescales the deviation between genomes to unit variance.",
    "Nó không thêm thông tin.": "It adds no information.",
    "  Lúc suy luận đây là một phép affine cố định, khả nghịch. Thứ được sửa là điều kiện số của bài toán tối ưu, không phải biểu diễn.":
        "  At inference it is a fixed, invertible affine map. What gets fixed is the conditioning of the optimization problem, not the representation.",
    "Thống kê lấy từ đâu.": "Where the statistics come from.",
    "  Trung bình và phương sai chạy, tích lũy từ các lô train. Validation và test không đóng góp.":
        "  Running mean and variance, accumulated from training batches. Validation and test contribute nothing.",
    "Giá phải trả.": "The cost.",
    "  Thêm 256 tham số trên tổng 25.601.":
        "  256 extra parameters, for a total of 25,601.",
    # 23
    "Bước 21. Thang sáu bậc, chốt trước khi chạy": "Step 21. A six rung ladder, fixed before running",
    "Chốt danh sách trước để không có chuyện chạy xong rồi mới chọn cái đẹp nhất.":
        "The list is fixed in advance, so nobody can pick the best looking one after the runs.",
    "  Bản gốc, gộp trung bình, không chuẩn hóa.":
        "  The original, mean pooling, no normalization.",
    "  Chỉ thêm chuẩn hóa. Đây là phép sửa tối thiểu.":
        "  Adds normalization only. This is the minimal fix.",
    "  Ba mô men: trung bình, độ lệch, cực đại.":
        "  Three moments: mean, standard deviation, maximum.",
    "  Ba mô men có trọng số theo mức biến thiên của protein, trọng số tính không dùng nhãn.":
        "  Three moments weighted by how variable each protein is, with weights computed without labels.",
    "A1 và A2.": "A1 and A2.",
    "  Hai bậc đối chứng, bỏ hết cạnh. Nếu bỏ cạnh mà không tệ đi thì cạnh không đóng góp gì.":
        "  Two control rungs with all edges removed. If removing the edges does not hurt, the edges contribute nothing.",
    "Bậc": "Rung",
    "BCE validation trung bình": "Mean validation BCE",
    "Bậc thắng là M1_norm, hơn bậc nhì đúng 0,0051, một khoảng cách nhỏ và slide sau nói thẳng điều đó.":
        "The winning rung is M1_norm, ahead of the runner up by just 0.0051, a small margin, and the next slide says so plainly.",
    # 24
    "Bước 22. Chọn bậc, rồi mở test đúng một lần": "Step 22. Pick the rung, then open test exactly once",
    "Quy tắc chọn được viết ra giấy trước khi chạy, và nằm trong tệp kết quả.":
        "The selection rule was written down before running, and it is stored in the result file.",
    "Quy tắc.": "The rule.",
    "Ghi trong tệp.": "Recorded in the file.",
    "Đo lại chỗ đã hỏng.": "Remeasure what was broken.",
    "  Sau khi sửa, chạy lại đúng phép đếm đơn vị chết và trần xác suất, để chứng minh cơ chế hỏng đã mất chứ không phải chỉ số đẹp lên.":
        "  After the fix, rerun the same dead unit count and probability ceiling, to prove the failure mechanism is gone and not merely that the metrics look better.",
    "Sau khi sửa.": "After the fix.",
    "  Đơn vị chết còn 0 trên 64, trần xác suất lên 0,9991.":
        "  Dead units are down to 0 out of 64, and the probability ceiling rises to 0.9991.",
    # 25
    "Bước 23. Kết quả sau khi sửa, trên tập test, đo một lượt":
        "Step 23. Results after the fix, on test, measured once",
    "Cùng dữ liệu, cùng cách chia, cùng ngưỡng 0,5, chỉ khác một dòng chuẩn hóa.":
        "Same data, same split, same 0.5 threshold; only one normalization line differs.",
    "Chỉ số": "Metric",
    "Trước khi sửa": "Before the fix",
    "Sau khi sửa": "After the fix",
    "Chênh lệch": "Change",
    "F1 trước": "F1 before",
    "F1 sau": "F1 after",
    "Recall trước": "Recall before",
    "Recall sau": "Recall after",
    "Ba thuốc từng có F1 bằng 0 nay đều bắt được ca kháng. Đây là chữa lỗi điều kiện số của bài toán tối ưu, không phải một biểu diễn tốt hơn.":
        "The three drugs that had F1 equal to 0 now all catch resistant cases. This repairs the numerical conditioning of the optimization problem; it is not a better representation.",
    # 26
    "Bước 24. Graph protein có mang thông tin không":
        "Step 24. Does the protein graph carry information",
    "So ở cùng số chiều, nên nếu thắng thì không thể đổ cho mô hình to hơn.":
        "Compared at equal dimension, so a win could not be put down to a bigger model.",
    "Ý tưởng.": "The idea.",
    "  Lấy vector có hay không có protein, rồi làm trơn k lần bằng chính toán tử của GCN, sau đó đưa vào một hồi quy logistic duy nhất.":
        "  Take the protein presence or absence vector, smooth it k times with the GCN operator itself, then feed it to a single logistic regression.",
    "k bằng 0.": "k equals 0.",
    "  Không làm trơn gì cả, và đúng bằng mốc so sánh đã công bố.":
        "  No smoothing at all, which is exactly the published baseline.",
    "Mọi k đều 810 chiều.": "Every k has 810 dimensions.",
    "  Số đặc trưng không đổi theo k, nên mọi khác biệt là do cấu trúc của graph chứ không do dung lượng mô hình.":
        "  The number of features does not change with k, so any difference comes from the graph structure and not from model capacity.",
    "Một cấu hình duy nhất.": "A single configuration.",
    "  Hồi quy logistic với C bằng 1, không dò siêu tham số, để phép so sánh sạch.":
        "  Logistic regression with C equal to 1 and no hyperparameter search, to keep the comparison clean.",
    # 27
    "Bước 25. Ba phép thử, chốt trước trong tệp kế hoạch":
        "Step 25. Three tests, fixed in advance in the plan file",
    "Cả ba đều trả lời cùng một câu hỏi theo ba cách khó bác bỏ khác nhau.":
        "All three answer the same question, in three different ways that are hard to dismiss.",
    "Phép thử": "Test",
    "Kết quả": "Result",
    "Lưới toán tử, chọn trên train": "Operator grid, selected on train",
    "tốt nhất tăng 0,0196": "best is up 0.0196",
    "Chọn lồng nhau, không thiên vị": "Nested selection, unbiased",
    "giảm 0,0020, 0 trên 5 thuốc có ý nghĩa": "down 0.0020, significant for 0 of 5 drugs",
    "Hoán vị cạnh giữ bậc": "Degree preserving edge rewiring",
    "graph giả trung bình tăng 0,0494, p bằng 1,000":
        "rewired graphs up 0.0494 on average, p equals 1.000",
    "Phép thứ ba là phép mạnh nhất. Xáo lại cạnh nhưng giữ nguyên bậc của mọi node, rồi chạy lại y hệt. Nếu cấu trúc thật có ích thì graph thật phải hơn graph xáo.":
        "The third test is the strongest. Rewire the edges while keeping the degree of every node, then rerun everything identically. If the real structure helped, the real graph should beat the rewired ones.",
    "Kết quả là graph xáo còn nhỉnh hơn graph thật, nên không có bằng chứng nào cho thấy cấu trúc của mạng STRING đóng góp vào dự đoán trên nhóm mẫu này.":
        "In fact the rewired graphs come out slightly ahead of the real one, so there is no evidence that the structure of the STRING network contributes to prediction on this cohort.",
    # 28
    "Bước 26. Vậy phần thiếu nằm ở đâu, đo bằng độ phủ":
        "Step 26. What is missing, measured by coverage",
    "Cùng một mô hình, chỉ đổi tập cột đầu vào, nên chênh lệch là của dữ liệu.":
        "Same model, only the set of input columns changes, so the gap belongs to the data.",
    "Tập đặc trưng": "Feature set",
    "Số cột": "Columns",
    "AP trung bình": "Mean AP",
    "F1 trung bình": "Mean F1",
    "810 protein mà graph dùng": "the 810 proteins the graph uses",
    "toàn bộ cột gene": "all gene columns",
    "phần không ánh xạ được": "the unmapped part",
    "Chỉ riêng phần cột không ánh xạ được cũng đã mạnh gần bằng toàn bộ bảng, và mạnh hơn hẳn 810 protein mà nhánh graph đang dùng.":
        "The unmapped columns alone are almost as strong as the whole table, and clearly stronger than the 810 proteins the graph branch uses.",
    "Nghĩa là thứ còn thiếu không phải kiến trúc mạng mà là độ phủ dữ liệu. Mở rộng phần ánh xạ sẽ đáng giá hơn nhiều so với đổi sang mô hình graph phức tạp hơn.":
        "So what is missing is not network architecture but data coverage. Extending the mapping would be worth far more than switching to a more complex graph model.",
    # 29
    "Bước 27. Chạy lại toàn bộ, hai môi trường và sáu câu lệnh":
        "Step 27. Full rerun, two environments and six commands",
    "Tách hai môi trường là chủ ý, không phải tai nạn.":
        "Splitting into two environments is deliberate, not an accident.",
    "Môi trường": "Environment",
    "Có gì": "Contains",
    "Dùng cho": "Used for",
    "chuẩn bị dữ liệu, lọc phổ, dựng slide": "data preparation, spectral filtering, building slides",
    "PyTorch trên CPU": "PyTorch on CPU",
    "huấn luyện mọi mô hình": "training every model",
    "Lý do tách: bản PyTorch chạy được trên máy này không đi cùng bản scikit learn mà phần thống kê cần. Gộp vào một môi trường thì một trong hai phía sẽ phải hạ phiên bản.":
        "Why split: the PyTorch build that runs on this machine does not coexist with the scikit learn version the statistics need. Merging them into one environment would force one side to downgrade.",
    # 30
    "Nhắc lại toàn bộ đường đi, bằng tệp và hàm": "Recap of the whole path, by file and function",
    "Mỗi dòng là một bước, tra ngược được về đúng chỗ trong mã nguồn.":
        "Each row is one step, traceable back to the exact place in the source code.",
    "Bước": "Step",
    "Hàm hoặc đoạn": "Function or block",
    "Tải và kiểm nhãn": "Download and check labels",
    "run, khối labels": "run, labels block",
    "Ánh xạ gene sang protein": "Map genes to proteins",
    "run, khối mapping": "run, mapping block",
    "Dựng đồ thị mỗi bộ gen": "Build one graph per genome",
    "run, vòng for presence": "run, for loop over presence",
    "run, khối splits": "run, splits block",
    "Nạp và chuẩn hóa": "Load and scale",
    "Gom lô": "Batching",
    "Mô hình": "Model",
    "Huấn luyện và chọn checkpoint": "Train and select checkpoint",
    "Đo hình dạng dữ liệu": "Measure data geometry",
    "Mở checkpoint ra đếm": "Open the checkpoint and count",
    "Phép sửa readout": "The readout fix",
    "Thang sáu bậc": "Six rung ladder",
    "Lọc phổ trên graph cố định": "Spectral filtering on a fixed graph",
    "Hoán vị cạnh": "Edge rewiring",
    "Độ phủ": "Coverage",
}

DECIMAL = re.compile(r"^\d+,\d+$")
THOUSANDS = re.compile(r"^\d{1,3}\.\d{3}$")
DELTA = re.compile(r"^(tăng|giảm) (\d+),(\d+)$")
VIETNAMESE = re.compile(r"[À-ỹ]")


def convert(text):
    if text in T:
        return T[text]
    if DECIMAL.match(text):
        return text.replace(",", ".")
    if THOUSANDS.match(text):
        return text.replace(".", ",")
    m = DELTA.match(text)
    if m:
        return f"{'up' if m.group(1) == 'tăng' else 'down'} {m.group(2)}.{m.group(3)}"
    return text


def is_code(shape):
    return shape.shape_type == MSO_SHAPE_TYPE.AUTO_SHAPE and shape.name.startswith("Rectangle")


def frames(shape):
    if shape.shape_type == MSO_SHAPE_TYPE.GROUP:
        for child in shape.shapes:
            yield from frames(child)
    elif getattr(shape, "has_table", False) and shape.has_table:
        for row in shape.table.rows:
            for cell in row.cells:
                yield cell.text_frame
    elif shape.has_text_frame and not is_code(shape):
        yield shape.text_frame


def main():
    deck = Presentation(SRC)
    used, left = set(), []
    for number, slide in enumerate(deck.slides, 1):
        for shape in slide.shapes:
            for frame in frames(shape):
                for paragraph in frame.paragraphs:
                    for run in paragraph.runs:
                        new = convert(run.text)
                        if run.text in T:
                            used.add(run.text)
                        run.text = new
                        if VIETNAMESE.search(new):
                            left.append((number, new))
    deck.save(DST)
    unused = [k for k in T if k not in used]
    print("saved", DST.relative_to(ROOT))
    print("untranslated runs:", left)
    print("unused keys:", unused)
    return 1 if left or unused else 0


if __name__ == "__main__":
    sys.exit(main())
