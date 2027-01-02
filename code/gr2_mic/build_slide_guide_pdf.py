import os
import re
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SUB = ROOT / "submission_final_unimic"
SLIDE_PDF = SUB / "Slide_Bao_cao_Cuoi_ky_UniMIC_ESM2.pdf"
OUT_PDF = SUB / "Giai_thich_Chi_tiet_Slide_Bao_cao_UniMIC_ESM2.pdf"
WORK = Path(r"C:\Users\naryl\.gemini\antigravity\brain\d3bf0202-c0fc-4c38-a397-39ecfa2b74d5\scratch\slide_guide_latex")
IMG_DIR = WORK / "slides"
MIKTEX = r"C:\Users\naryl\AppData\Local\Programs\MiKTeX\miktex\bin\x64"


# thực hiện xử lý cho hàm render slide images
def render_slide_images():
    if IMG_DIR.exists():
        shutil.rmtree(IMG_DIR)
    IMG_DIR.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["PATH"] = MIKTEX + ";" + env.get("PATH", "")
    prefix = str(IMG_DIR / "slide")
    subprocess.run(
        ["pdftoppm", "-png", "-r", "140", str(SLIDE_PDF), prefix],
        check=True, env=env,
    )
    imgs = sorted(IMG_DIR.glob("slide-*.png"))
    assert len(imgs) == 23, f"Expected 23 slide images, got {len(imgs)}"
    return imgs


# lấy và chuyển đổi giá trị cho phần get slide guides
def get_slide_guides():
    return [
        dict(
            num=1,
            title="Slide 1: Trang bìa (Title Slide)",
            goal="Giới thiệu bản thân, giảng viên hướng dẫn, tên đề tài và đường dẫn mã nguồn công khai.",
            items=[
                ("UniMIC-ESM2", "Tên hệ thống của mình: UniMIC (một mô hình thống nhất dự báo MIC cho nhiều loài vi khuẩn) kết hợp ESM-2 (mô hình ngôn ngữ protein của Meta AI)."),
                ("Drug-Catalog-Free (không dùng bảng tra gen thuốc thủ công)", "Các công cụ cũ phải có chuyên gia ngồi lập bảng 'gen A gây kháng thuốc B'. Hệ thống của mình bỏ 100% bảng tra đó, tự học hoàn toàn từ hình học protein."),
                ("Conformal MIC Prediction (dự báo MIC kèm khoảng tin cậy Conformal)", "Thay vì đoán bừa 1 con số, mô hình trả về một khoảng nồng độ thuốc đảm bảo xác suất chứa đáp án thật tối thiểu 90%."),
                ("Across Bacterial Orders and Continents (xuyên bộ vi khuẩn và xuyên châu lục)", "Không chỉ thử trên 1 loài ở 1 nơi, mà chứng minh chạy tốt qua 3 bộ vi khuẩn khác nhau (Enterobacterales, Moraxellales, Pseudomonadales) và nhiều châu lục (Bắc Mỹ, Châu Âu, Đông Nam Á)."),
                ("GitHub link", "Khẳng định toàn bộ mã nguồn, dữ liệu đã lọc và script tự kiểm toán đều mở công khai để thầy kiểm tra lại."),
            ],
            script=(
                "Kính chào thầy cô trong hội đồng. Em là Nguyễn Bích Loan, sinh viên Global ICT, Trường CNTT và TT, "
                "ĐHBK Hà Nội. Hôm nay em xin trình bày kết quả đồ án Graduation Research II dưới sự hướng dẫn của TS. Nguyễn Hồng Quang: "
                "hệ thống UniMIC-ESM2 dự báo nồng độ ức chế tối thiểu MIC kèm khoảng tin cậy Conformal, không cần bảng tra gen kháng thuốc thủ công, "
                "và đã được kiểm chứng xuyên nhiều bộ vi khuẩn và nhiều châu lục."
            ),
            qa=(
                "Thầy hỏi: Tại sao em lại đặt tên là Drug-Catalog-Free (không bảng tra)?",
                "Trả lời: Vì nhiều công cụ cũ (như ResFinder hay CARD) cần chuyên gia quy định sẵn gen nào kháng thuốc nào. Nếu xuất hiện họ gen mới chưa có trong bảng thì công cụ cũ bó tay. Hệ thống của em chỉ lấy danh sách chuỗi protein tự động rồi dùng ESM-2 tự hiểu protein nào giống nhau về cấu trúc, không dùng bất kỳ bảng nối gen sang thuốc nào."
            ),
        ),
        dict(
            num=2,
            title="Slide 2: Executive Summary at a Glance (Tóm tắt 4 con số vàng)",
            goal="Tạo ấn tượng mạnh ngay trong 40 giây đầu tiên bằng 4 KPI (chỉ số then chốt) dễ nhớ nhất của cả đồ án.",
            items=[
                ("26,780 MICs | 4,503 genomes | 5 genera, 3 orders", "Quy mô tập kiểm thử mù (mô hình không được nhìn lúc học): 26.780 phép đo nồng độ thuốc trên 4.503 bộ gen, phủ 5 chi và 3 bộ vi khuẩn."),
                ("2.12% VME (20 to 23x lower than fair trees)", "VME (Very Major Error, lỗi nghiêm trọng nhất: vi khuẩn kháng thuốc nhưng máy lại đoán là nhạy cảm). Mình chỉ sót 2,12%, thấp hơn gấp 20 đến 23 lần so với các mô hình cây quyết định không gán trọng số lớp."),
                ("225 / 225 (100% core precision, 0% target labels)", "Mô đun SelfCoreDecouple tự nhận diện đúng 225 trên 225 gen lõi tự nhiên qua 3 bộ vi khuẩn mà không cần 1 nhãn kháng thuốc nào của loài đích."),
                ("104 / 104 (Automated CPU audit, ~20s laptop run)", "Chạy 1 lệnh Python trên CPU laptop thường mất khoảng 20 giây là tự kiểm tra khớp 104 trên 104 bảng, hình và con số trong báo cáo."),
                ("Problem / Method / Rigor / Positioning", "4 dòng tóm tắt mạch bài: Bài toán lâm sàng (nuôi cấy mất 24 đến 72 giờ) -> Phương pháp (5 mô đun lõi + 1 nhánh QRDR/Porin) -> Tính chặt chẽ (96 giả thuyết chốt trước, 64 đạt, 32 trượt minh bạch) -> Định vị trung thực (công cụ hỗ trợ phân tầng rủi ro, không thay thế hoàn toàn nuôi cấy)."),
            ],
            script=(
                "Slide này tóm tắt nhanh bốn con số quan trọng nhất của đồ án. Thứ nhất, quy mô kiểm thử mù là 26.780 phép đo MIC "
                "trên 4.503 bộ gen thuộc 5 chi và 3 bộ vi khuẩn. Thứ hai, tỉ lệ bỏ sót ca kháng nguy hiểm VME trên 10 serovar Salmonella mới "
                "chỉ còn 2,12%, giảm 20 đến 23 lần so với mô hình cây quyết định công bằng. Thứ ba, bộ tách gen lõi đạt chính xác 225 trên 225 "
                "mà không cần nhãn. Thứ tư, toàn bộ 104 phép kiểm toán tự động đều khớp trên CPU laptop trong 20 giây."
            ),
            qa=(
                "Thầy hỏi: Tại sao có 32 giả thuyết trượt trong 96 phép thử?",
                "Trả lời: Vì em áp dụng quy trình chốt giả thuyết trước khi chạy (preregistration) và tự đặt độ tin cậy trước cho mỗi giả thuyết (dự báo trượt khoảng 23,55). Các phép thử trượt không bị giấu đi mà chính là manh mối chỉ ra lỗi thật (như va chạm gen lõi blaEC hay sụp đổ ngưỡng thẻ đo) để em thiết kế mô đun sửa lỗi ở giai đoạn sau."
            ),
        ),
        dict(
            num=3,
            title="Slide 3: Clinical Problem (Tại sao cần MIC kiểm duyệt và độ bất định)",
            goal="Giải thích ngắn gọn cho hội đồng CNTT hiểu bài toán y sinh và lý do không thể chỉ dùng phân loại nhị phân 0/1.",
            items=[
                ("AMR links to 4.95M deaths/year (Lancet 2022)", "AMR (kháng kháng sinh) liên quan đến 4,95 triệu ca tử vong mỗi năm theo nghiên cứu trên tạp chí The Lancet."),
                ("Culture AST takes 24 to 72 hours", "AST (kháng sinh đồ: nuôi cấy vi khuẩn với nhiều nồng độ thuốc để xem thuốc nào diệt được) mất 1 đến 3 ngày, quá chậm cho bệnh nhân nặng."),
                ("Hospital panels censor up to 91% of MICs", "Censoring (dữ liệu bị kiểm duyệt/cắt ngưỡng): máy đo chỉ ghi '<= 0.25' hoặc '> 32' mg/L chứ không cho số chính xác '='. Ở nhiều tập bệnh viện, có tới 91% bản ghi là kiểu này."),
                ("Binary S/R drops dilution steps and bounds", "S/R (Nhạy cảm / Kháng thuốc): nếu gom hết thành 0/1 thì vứt bỏ toàn bộ thông tin về bậc nồng độ thuốc (0.5, 1, 2, 4, 8...) và không xử lý được dấu '<=' hay '>'."),
                ("VME (True R called S) & FDA bar (VME <= 1.5%, EA >= 90%)", "VME là đoán nhầm vi khuẩn kháng thành nhạy -> bác sĩ kê nhầm thuốc vô tác dụng, rất nguy hiểm. Chuẩn FDA cho thiết bị xét nghiệm độc lập đòi VME <= 1,5% và EA (tỉ lệ đoán đúng trong phạm vi +-1 bậc nồng độ) >= 90%."),
                ("Clear safe S; defer uncertain cases to culture", "Chiến lược an toàn: chỉ kết luận nhanh là 'nhạy cảm an toàn' khi cận trên của khoảng tin cậy 90% vẫn nằm dưới ngưỡng nhạy; còn ca nào giáp ranh thì đẩy đi nuôi cấy phòng lab."),
            ],
            script=(
                "Về bài toán thực tế, kháng sinh đồ nuôi cấy chuẩn mất 24 đến 72 giờ. Khi dự báo từ bộ gen, ta gặp hai khó khăn lớn: "
                "một là dữ liệu bệnh viện có tới 91% giá trị bị kiểm duyệt kiểu nhỏ hơn bằng hoặc lớn hơn ngưỡng; hai là sai sót bỏ sót ca kháng VME "
                "có thể gây thất bại điều trị. Do đó thay vì đoán nhị phân 0/1, hệ thống cần dự báo phân phối MIC kiểm duyệt và xuất khoảng tin cậy 90% "
                "để chỉ chốt nhanh các ca thật sự an toàn."
            ),
            qa=(
                "Thầy hỏi: MIC (nồng độ ức chế tối thiểu) là gì, hiểu nôm na thế nào?",
                "Trả lời: MIC là nồng độ kháng sinh thấp nhất đủ để ngăn vi khuẩn mọc (đo theo thang gấp đôi: 0.5, 1, 2, 4, 8, 16, 32 mg/L). MIC càng nhỏ nghĩa là vi khuẩn càng dễ diệt (nhạy cảm S), MIC càng lớn nghĩa là vi khuẩn càng lì thuốc (kháng R)."
            ),
        ),
        dict(
            num=4,
            title="Slide 4: Baseline Critique (So sánh bài gốc You et al. 2025 và UniMIC-ESM2)",
            goal="Nêu bật 5 đóng góp vượt trội của đề tài so với bài báo gốc SARPLLM (tạp chí Engineering 2025).",
            items=[
                ("Target (Mục tiêu dự báo)", "Bài gốc chỉ đoán nhị phân S/R (mất hết bậc MIC và không có khoảng tin cậy). Mình dự báo cả phân phối xác suất MIC kiểm duyệt + khoảng tin cậy Conformal 90%."),
                ("Scope (Phạm vi dữ liệu)", "Bài gốc chỉ thử trên 1.167 bộ gen thuộc duy nhất 1 serovar (kiểu huyết thanh) của Salmonella. Mình kiểm thử mù trên 26.780 MIC, 5 chi và 3 bộ vi khuẩn khác nhau."),
                ("Encoding (Biểu diễn gen)", "Bài gốc chọn gen bằng chi2 + CMIM trên toàn tập (rất dễ rò rỉ dữ liệu nếu làm trước khi chia train/test) rồi fine-tune (tinh chỉnh) LLM Qwen2 bằng LoRA. Mình dùng ESM-2 150M đóng băng (không huấn luyện lại) dựng đồ thị protein, 0 bảng tra thuốc."),
                ("Novel Genes (Gen kháng mới chưa thấy)", "Bài gốc không kiểm tra họ gen mới. Mình kiểm tra LOFO (giấu trọn 1 họ gen lúc học) đạt 4/5 họ mới và chuyển sang bộ vi khuẩn thứ 2 đạt AUROC 0,920 mà chưa cần nhãn."),
                ("Hardware (Phần cứng)", "Bài gốc cần GPU lớn để fine-tune Qwen2-7B. Hệ thống của mình chạy gọn trên CPU laptop thường, chỉ mất khoảng 0,004 giây cho mỗi loại kháng sinh."),
            ],
            script=(
                "Đề tài cải tiến trực tiếp trên bài báo gốc SARPLLM của You và cộng sự đăng trên tạp chí Engineering năm 2025. "
                "Như bảng so sánh, bài gốc chỉ phân loại nhị phân trên một serovar Salmonella và đòi hỏi GPU lớn để fine-tune Qwen2. "
                "UniMIC-ESM2 nâng cấp trên cả năm mặt: dự báo định lượng MIC kiểm duyệt kèm khoảng tin cậy 90%, mở rộng lên 3 bộ vi khuẩn, "
                "chuyển giao được cho 4 trên 5 họ gen mới chưa từng thấy, và chạy chỉ 4 mili giây trên CPU laptop."
            ),
            qa=(
                "Thầy hỏi: Tại sao dùng mô hình tuyến tính + ESM-2 đóng băng lại tốt hơn fine-tune hẳn LLM Qwen2?",
                "Trả lời: Vì Qwen2 là mô hình ngôn ngữ văn bản, không học cấu trúc tiến hóa 3D của protein; còn ESM-2 được huấn luyện trên hàng chục triệu chuỗi protein tự nhiên nên hiểu trực tiếp sự tương đồng chức năng giữa các enzyme kháng thuốc. Hơn nữa đầu ra hồi quy thứ tự kiểm duyệt tối ưu chính xác phân phối MIC và chạy nhẹ hơn hàng nghìn lần."
            ),
        ),
        dict(
            num=5,
            title="Slide 5: System Architecture Overview (Sơ đồ tổng quan 4 góc a-b-c-d)",
            goal="Cho hội đồng nhìn toàn cảnh luồng dữ liệu từ DNA đầu vào đến quyết định lâm sàng cuối cùng trong 1 bức tranh duy nhất.",
            items=[
                ("Góc a (WGS & Censored MICs)", "Hình xoắn kép DNA đại diện 4.503 bộ gen (669 chuỗi protein FASTA); 7 vòng tròn nồng độ 0.5 đến 32 đại diện phép đo pha loãng MIC với ngưỡng nhạy S_max (vòng đỏ) và 26.780 nhãn kiểm duyệt (<=, =, >)."),
                ("Góc b (ESM-2 Graph & SelfCoreDecouple)", "669 protein đi qua ESM-2 150M cho ma trận 669 x 640 -> dựng đồ thị tương đồng A_hom. Các chấm đỏ (blaEC, Core) là gen lõi tự nhiên, chấm xanh (blaCMY, blaFOX, blaKPC) là gen plasmid kháng thuốc. Hai dấu X đỏ thể hiện SelfCoreDecouple cắt đứt cạnh nối cos 0,95 giữa lõi và plasmid (đạt 225/225). Dải 8 ô 0/1 bên dưới là nhánh QRDR/Porin tùy chọn. Tất cả gộp qua Max-Pool thành ma trận đặc trưng X_ft."),
                ("Góc c (Censored MIC & SelfTau)", "X_ft đi vào AdaptiveTransfer (chọn tiên nghiệm qua 3-fold CV) rồi vào hàm mất mát Censored NLL (=, <=, >). Hai trục ngang bên phải minh họa trực quan: NoTau (các vạch đỏ dính chụm gap -> 0 nên LL tụt còn -13,85) đối lập với SelfTau (các vạch xanh t0..t4 cách đều 1 logit mỗi bậc -> LL lên -1,355)."),
                ("Góc d (90% Conformal & Clinical Call)", "Điểm dự báo (eta, P) đi qua w_prog_ess (ép sàn ESS >= 15%) và lấy phân vị 90% (90,5% độ phủ). Biểu đồ 7 cột là phân phối xác suất MIC của 1 chủng: vùng tô xanh là khoảng tin cậy 90% [L, U], vạch đứt đỏ là ngưỡng S_max. Nếu U <= S_max thì gọi chắc S (VME 2,12%), nếu U > S_max thì gửi đi cấy AST."),
            ],
            script=(
                "Đây là kiến trúc tổng thể của UniMIC-ESM2 gồm bốn bước mạch lạc. Ở góc a, đầu vào là bộ gen WGS và các phép đo MIC kiểm duyệt. "
                "Ở góc b, ESM-2 150M dựng đồ thị tương đồng protein, SelfCoreDecouple tự động cắt các cạnh nối giả giữa gen lõi màu đỏ và gen plasmid màu xanh "
                "mà không cần nhãn, rồi gộp cực đại cùng nhánh QRDR/Porin thành ma trận X_ft. Ở góc c, AdaptiveTransfer và hàm mất mát kiểm duyệt kết hợp SelfTau "
                "giữ đều khoảng cách các ngưỡng MIC. Cuối cùng ở góc d, hiệu chuẩn Conformal có trọng số xuất ra khoảng 90% [L, U] để so với ngưỡng S_max và ra quyết định."
            ),
            qa=(
                "Thầy hỏi: Nhìn góc d, tại sao khi U > S_max mình không kết luận luôn là Kháng (R) mà lại ghi Defer AST (chuyển đi cấy)?",
                "Trả lời: Vì khi khoảng tin cậy 90% cắt ngang qua ranh giới S_max (tức là vẫn có khả năng nhạy hoặc trung gian hoặc kháng), việc gửi ca giáp ranh đi nuôi cấy phòng lab giúp giữ VME cực thấp mà không lạm dụng thuốc dự trữ đắt tiền."
            ),
        ),
        dict(
            num=6,
            title="Slide 6: Stage 1 Architecture (3 luồng trích xuất đặc trưng)",
            goal="Phân tách chi tiết Giai đoạn 1 (khối 1 đến khối 4) thành từng bước nguyên tử để thấy rõ đầu vào, đầu ra và chốt chống rò rỉ.",
            items=[
                ("Track A: ESM-2 Graph", "RefSeq (669 FASTA) -> ESM-2 150M (669 x 640) -> Centering (Train only: trừ vector trung bình chỉ tính trên tập train để khử hiện tượng mọi vector đều chụm về một hướng, gọi là anisotropy) -> Cosine (chỉ giữ cạnh có độ tương đồng >= 0,85) -> Deg Scale (chia căn bậc hai của bậc đỉnh d^(-1/2) để protein có nhiều hàng xóm không bị lấn át)."),
                ("Track B: SelfCoreDecouple (0% Labels)", "Target DNA (bộ gen chưa gán nhãn của loài đích) -> Core Cluster (gom nhóm chặt cos >= 0,97 và tìm cụm xuất hiện ở >= 80% chủng) -> Cut Edges (cắt cạnh nối chéo giữa lõi và phụ kiện trên A_hom thành A_dec) -> Max-Pool (lấy giá trị lớn nhất thay vì cộng dồn để ra X_tilde)."),
                ("Track C: QRDR & Porin (Optional)", "4 PGFams (4 họ gen bảo tồn gyrA, parC, ompF, ompC) -> QRDR Scan (quét đột biến điểm tại vị trí S83, D87... ra 5 bit) -> Porin Loss (kiểm tra kênh màng bị cụt < 85% chiều dài chuẩn, ra 3 bit) -> ghép X_qp (N x 8) cùng X_tilde thành đầu ra cuối X_ft (N x P_ft)."),
            ],
            script=(
                "Đi sâu vào Giai đoạn 1, toàn bộ quá trình biểu diễn gen gồm ba luồng song song. Luồng A mã hóa 669 protein bằng ESM-2 150M đóng băng, "
                "tâm hóa chỉ trên tập train để chống rò rỉ, lọc cạnh cosine từ 0,85 trở lên và chuẩn hóa bậc. Luồng B dùng dữ liệu chưa gán nhãn của loài đích "
                "để tách gen lõi rồi cắt cạnh chéo trước khi gộp cực đại. Luồng C là nhánh tùy chọn trích 8 bit đột biến điểm QRDR và mất porin rồi ghép nối vào X_ft."
            ),
            qa=(
                "Thầy hỏi: Tại sao bước Centering (tâm hóa) lại ghi 'Train only'?",
                "Trả lời: Vì nếu tính vector trung bình trên cả protein của tập test thì vô tình để thông tin phân bố tập test lọt vào bước tiền xử lý (data leakage). Chỉ tính vector trung bình trên protein của tập train đảm bảo kiểm thử mù tuyệt đối."
            ),
        ),
        dict(
            num=7,
            title="Slide 7: Stage 2 Architecture (Hồi quy MIC & Conformal có trọng số)",
            goal="Giải thích cơ chế học trọng số (beta, tau) và cách tính khoảng tin cậy Conformal chịu dịch chuyển phân bố.",
            items=[
                ("Stage 2A: Censored Ordinal Model", "Features (X_ft cùng chỉ số bậc MIC j và loại kiểm duyệt k) -> Transfer (AdaptiveTransfer chọn hệ số tiên nghiệm qua 3-fold CV trong tập train) -> Cens. NLL (hàm mất mát xử lý đồng thời dấu =, <=, >) -> SelfTau (phạt giãn cách ngưỡng với lam_d = 2) -> L-BFGS-B (thuật toán tối ưu bậc hai dùng đạo hàm giải tích chính xác để tìm beta, tau)."),
                ("Stage 2B: Weighted Conformal", "Từ điểm tuyến tính eta và phân phối xác suất P, tạo vector đặc trưng tiên lượng phi = [eta, P] (chiều rất nhỏ K+1) -> OOF Ratio (dùng hồi quy logistic out-of-fold không cần nhãn test để ước lượng tỉ số mật độ w giữa tập test và tập hiệu chuẩn) -> ESS Floor (chia đôi 60 bước nâng lũy thừa w^b sao cho Kish ESS >= 15%) -> Quantile (lấy phân vị có trọng số mức 90% ra [L, U]) -> Decision (gọi chắc S hoặc gửi cấy AST)."),
            ],
            script=(
                "Ở Giai đoạn 2, nửa trên là mô hình hồi quy thứ tự kiểm duyệt: ma trận X_ft đi qua AdaptiveTransfer, hàm mất mát NLL kiểm duyệt và "
                "tiên nghiệm giãn cách SelfTau, được tối ưu nhanh bằng L-BFGS-B để ra điểm eta và xác suất P. Nửa dưới đưa [eta, P] vào bộ ước lượng tỉ số mật độ "
                "OOF không dùng nhãn test, sau đó ép sàn kích thước mẫu hiệu dụng ESS tối thiểu 15% rồi tính phân vị 90% để ra quyết định lâm sàng."
            ),
            qa=(
                "Thầy hỏi: Tại sao ước lượng tỉ số mật độ trên [eta, P] mà không ước lượng trực tiếp trên 669 cột gen?",
                "Trả lời: Vì trên không gian 669 chiều rất thưa, bộ phân loại miền sẽ dễ dàng phân biệt tuyệt đối hai bệnh viện, làm trọng số w bị nổ lên vô cực và chỉ còn 1 đến 2 mẫu gánh toàn bộ trọng số (Kish ESS sụp về 1). Thu gọn về không gian tiên lượng K+1 chiều giữ đúng thông tin rủi ro mà trọng số rất ổn định."
            ),
        ),
        dict(
            num=8,
            title="Slide 8: Key Innovation 1 & 2 (ESM-2 HomGraph & SelfCoreDecouple)",
            goal="Nhấn mạnh hai đóng góp khoa học quan trọng nhất ở tầng đặc trưng kèm ví dụ sinh học thật.",
            items=[
                ("Frozen 640-d embeddings, zero drug catalogs", "Mỗi protein được nén thành vector 640 chiều từ ESM-2 đóng băng, không cần bất kỳ bảng quy tắc thuốc thủ công nào."),
                ("Train-only centering removes anisotropy", "Trừ trung bình tập train gỡ bỏ độ lệch hình nón của transformer; sau khi tâm hóa, cặp enzyme đồng đẳng thật đạt cos >= 0,85 còn chuỗi xáo trộn ngẫu nhiên rơi dưới 0,35."),
                ("Max-pool keeps signal of novel alleles", "Nếu dùng trung bình (mean-pool), 1 gen kháng mạnh bị pha loãng bởi 10 gen yếu; dùng max-pool giữ nguyên vẹn tín hiệu kháng của họ gen lạ -> chuyển giao 4/5 họ gen LOFO."),
                ("E. coli core blaEC (95.5%) mimics blaCMY-2", "95,5% chủng E. coli đều mang sẵn gen lõi blaEC lành tính trên nhiễm sắc thể, nhưng cấu trúc protein lại giống tới 95,4% với gen plasmid blaCMY-2 gây kháng cefoxitin."),
                ("Clusters cos >= 0.97 & prevalence >= 80%", "Gom nhóm các phiên bản gần giống hệt nhau (cos >= 0,97) mà xuất hiện ở >= 80% chủng đích chưa gán nhãn -> đánh dấu đó là gen lõi, rồi chỉ cắt cạnh nối chéo (Core <-> Accessory), KHÔNG xóa cột gen lõi đó -> đạt 225/225 chính xác qua 3 bộ vi khuẩn."),
            ],
            script=(
                "Hai cải tiến cốt lõi ở tầng đặc trưng là đồ thị tương đồng ESM-2 và bộ tách lõi SelfCoreDecouple. Đồ thị ESM-2 dùng max-pooling "
                "giúp giữ trọn tín hiệu gen kháng lạ, chuyển giao thành công 4 trên 5 họ gen bị giấu. Trong khi đó, SelfCoreDecouple giải quyết lỗi va chạm "
                "giữa gen lõi lành tính blaEC và gen plasmid blaCMY-2 bằng cách tự gom cụm tương đồng từ 0,97 có độ phổ biến từ 80% trở lên rồi cắt cạnh chéo, "
                "đạt độ chính xác tuyệt đối 225 trên 225 mà không dùng nhãn."
            ),
            qa=(
                "Thầy hỏi: Tại sao ngưỡng độ phổ biến lại là 80% chứ không phải 50% hay 95%?",
                "Trả lời: Vì gen lõi tự nhiên của loài thường có mặt ở 90% đến 99% chủng, còn gen kháng mắc phải rất phổ biến (như blaKPC ở K. pneumoniae bệnh viện) có thể lên tới 72%. Mốc 80% nằm an toàn giữa 72% và 95%, và ở Slide 13 em chứng minh cả vùng từ 75% đến 85% đều cho kết quả giống hệt nhau đến 4 chữ số thập phân."
            ),
        ),
        dict(
            num=9,
            title="Slide 9: Key Innovation 3 & 4 (AdaptiveTransfer & SelfTau)",
            goal="Giải thích cách mô hình thích nghi khi đổi loài/bệnh viện mà không bị chuyển giao âm và không bị sụp đổ ngưỡng thẻ đo.",
            items=[
                ("Empirical Bayes prior centered at Salmonella", "Khi học trên loài đích mới với ít mẫu, trọng số được kéo nhẹ về trọng số đã học từ Salmonella (tiên nghiệm) để tận dụng kiến thức chung."),
                ("Inner 3-fold CV selects (alpha0, lam0) blindly", "Cường độ kéo về tiên nghiệm (lam0) và tỉ lệ co giãn (alpha0) được chọn hoàn toàn tự động bằng kiểm chứng chéo 3 fold bên trong tập train đích, không nhìn tập test."),
                ("K. pn. GEN (lam0 = 5.60) vs K. pn. FOX (tắt 90%)", "Minh chứng cơ chế thông minh: trên gentamicin (cơ chế giống Salmonella), mô hình giữ tiên nghiệm mạnh; trên cefoxitin (bệnh viện chuyển sang carbapenemase khác hẳn), mô hình tự tắt tiên nghiệm 90% số lần để học blaKPC, blaNDM-1, blaOXA-48."),
                ("Narrow hospital panels leave empty MIC bins -> -13.85 nats", "Khi thẻ đo bệnh viện Châu Âu cắt ngưỡng chặt (ví dụ chỉ đo <= 4), các bậc 1, 2 bị trống rỗng -> hàm cực đại hợp lý MLE đẩy hai ngưỡng kẹp sát nhau thành 0 -> sang Mỹ gặp mẫu thật ở bậc 2 thì xác suất bằng 0, điểm LL sập xuống -13,85 nats."),
                ("SelfTau anchors spacing to 1 logit/step (lam_d = 2.0)", "SelfTau đặt một lực lò xo nhẹ kéo khoảng cách giữa các bậc khuyết về chuẩn 1 logit mỗi bậc pha loãng hai lần (không cần mượn ngưỡng từ loài khác), nhờ đó thắng cả phiên bản dùng ngưỡng Salmonella (SalTau)."),
            ],
            script=(
                "Ở tầng mô hình hóa, AdaptiveTransfer chống chuyển giao âm bằng kiểm chứng chéo lồng 3 fold: thuốc nào chung cơ chế như gentamicin thì giữ "
                "tiên nghiệm mạnh, thuốc nào khác cơ chế như cefoxitin trên K. pneumoniae thì tự tắt tiên nghiệm 90% số lần để học đúng carbapenemase. "
                "Bên cạnh đó, SelfTau neo khoảng cách các bậc MIC bị khuyết về 1 logit mỗi bậc, chữa dứt điểm lỗi sụp đổ -13,85 nats khi đổi thẻ đo giữa các châu lục."
            ),
            qa=(
                "Thầy hỏi: Tại sao SelfTau không mượn ngưỡng từ Salmonella lại thắng được SalTau (có mượn ngưỡng Salmonella)?",
                "Trả lời: Vì mỗi loài vi khuẩn có mức MIC nền khác nhau (ví dụ E. coli và K. pneumoniae có độ nhạy nền khác Salmonella). Ép ngưỡng của loài mới giống Salmonella gây lệch hệ thống, còn SelfTau chỉ giữ khoảng cách đều 1 logit tại những bậc bị khuyết và để các bậc có dữ liệu tự do khớp theo loài đích."
            ),
        ),
        dict(
            num=10,
            title="Slide 10: Key Innovation 5 & Extension (w_prog_ess & QRDR/Porin)",
            goal="Trình bày cơ chế bảo toàn độ phủ Conformal 90% dưới dịch chuyển dữ liệu và nhánh mở rộng đột biến điểm nhiễm sắc thể.",
            items=[
                ("Density ratio in prognostic space [eta, P] (0% test labels)", "Dùng vector dự báo [eta, P] (không dùng nhãn thật của tập test) để đo xem một chủng hiệu chuẩn giống tập test đến mức nào, từ đó gán trọng số w."),
                ("60-step bisection enforces Kish ESS >= 15%", "Kish ESS (Effective Sample Size, số mẫu có hiệu lực thực sự sau khi nhân trọng số). Nếu trọng số quá lệch làm ESS tụt dưới 15%, thuật toán chia đôi 60 bước tìm số mũ b trong (0, 1) để làm mềm trọng số thành w^b sao cho ESS đạt đúng 15%."),
                ("Restores 4-continent coverage: 76.5% -> 90.5%", "Giúp độ phủ 90% của khoảng tin cậy hồi phục chuẩn xác từ 76,5% lên 90,5% trên cả 4 chiều chuyển giao xuyên lục địa."),
                ("8 unsupervised features: gyrA, parC, OmpF/C", "Đột biến điểm đơn (đổi 1 chữ cái axit amin trong chuỗi 875 chữ) làm vector trung bình ESM-2 hầu như không đổi. Nhánh tùy chọn quét trực tiếp vùng QRDR (5 bit đột biến gyrA/parC) và kiểm tra kênh màng porin bị cụt dưới 85% chiều dài chuẩn (3 bit), hoàn toàn không cần nhãn."),
                ("gyrA_S83 enriches CIP-R 149x; +0.404 nats; 0.00% CIP VME", "Chủng mang đột biến gyrA_S83 có tỉ lệ kháng ciprofloxacin cao gấp 149 lần ở E. coli; thêm 8 bit này tăng +0,404 nats trên dữ liệu tương lai 2013 đến 2022 và đưa VME ciprofloxacin về 0,00%."),
            ],
            script=(
                "Hai mảnh ghép cuối giải quyết dịch chuyển phân bố và đột biến điểm. Mô đun w_prog_ess ước lượng tỉ số mật độ trong không gian tiên lượng "
                "và ép sàn Kish ESS tối thiểu 15% bằng thuật toán chia đôi 60 bước, kéo độ phủ xuyên lục địa từ 76,5% về chuẩn 90,5% mà không dùng nhãn test. "
                "Song song đó, nhánh mở rộng QRDR và Porin trích 8 đặc trưng không giám sát từ gyrA, parC và hai kênh porin, nâng điểm dự báo E. coli tương lai thêm +0,404 nats "
                "và giảm VME ciprofloxacin xuống 0,00%."
            ),
            qa=(
                "Thầy hỏi: Nhánh QRDR/Porin có bắt buộc phải có không, hay bỏ đi mô hình vẫn chạy?",
                "Trả lời: Nhánh này thiết kế dạng mô đun tùy chọn (plug-in). Không có nó, 5 mô đun lõi đã chạy rất tốt cho phần lớn kháng sinh; khi gắn thêm 8 cột này vào cho các họ thuốc phụ thuộc đột biến điểm như fluoroquinolone thì hiệu năng tăng vọt mà không cần sửa bất kỳ mô đun lõi nào."
            ),
        ),
        dict(
            num=11,
            title="Slide 11: 3A. Data Sources & All 5 Data Types Used (5 loại dữ liệu & nguồn gốc)",
            goal="Giải thích tường minh tất cả 5 loại dữ liệu hệ thống sử dụng, định dạng cụ thể và nguồn công khai lấy từ đâu.",
            items=[
                ("1. Broth MICs (Nhãn nồng độ MIC nuôi cấy pha loãng)", "Lấy từ bảng genome_amr trên cơ sở dữ liệu công khai BV-BRC (https://www.bv-brc.org, tiền thân là PATRIC, Olson et al., Nucleic Acids Research 2023). Gồm 16.650 MIC huấn luyện nguồn và 26.780 MIC kiểm thử mù (đơn vị mg/L), mã hóa thành cặp (chỉ số bậc j, loại kiểm duyệt k thuộc {=, <=, >})."),
                ("2. Gene Matrix (Ma trận nhị phân 0/1 sự có mặt của gen kháng)", "Lấy tự động từ chú giải gen đặc hiệu NCBI NDARO tích hợp trên BV-BRC, tạo ma trận X_raw kích thước N x 669 (mỗi cột là một mã protein NCBI RefSeq WP_*, tuyệt đối không dùng bảng tra gen nào kháng thuốc nào)."),
                ("3. Protein FASTA (Chuỗi axit amin của 669 protein)", "Tải chuỗi axit amin gốc từ NCBI RefSeq / BV-BRC cho đúng 669 protein duy nhất, đưa 1 lần qua mô hình ESM-2 150M tiền huấn luyện trên UniRef50 (Meta AI, Lin et al., Science 2023) để ra ma trận 669 x 640 và lưu đệm (cache) có kiểm tra mã băm SHA-256."),
                ("4. PGFam Seqs (Chuỗi 4 họ protein nhiễm sắc thể cho QRDR/Porin)", "Lấy trực tiếp từ BV-BRC cho 4 họ protein bảo tồn: gyrA (PGF_03272313), parC (PGF_00057270), ompF/ompK35 (PGF_00027887), ompC/ompK36 (PGF_05544637). Quét không giám sát thành 8 cột nhị phân N x 8."),
                ("5. Metadata (Siêu dữ liệu dịch tễ & mã BioSample)", "Gồm Serovar (kiểu huyết thanh), Quốc gia/Châu lục, Năm thu thập (2001 đến 2022) và mã định danh NCBI BioSample. Loại dữ liệu này CHỈ dùng để loại bỏ trùng lặp toàn cục (0 trùng giữa train và test) và tạo các phép chia mù khắc nghiệt, KHÔNG BAO GIỜ đưa làm đặc trưng đầu vào cho mô hình."),
                ("Strict Hygiene (Bộ lọc làm sạch 100%)", "100% Laboratory Method (chỉ giữ thí nghiệm thật), 100% mg/L, 0% Disk Diffusion (bỏ hết khoanh giấy), 0 bảng tra gen thuốc thủ công, 0 BioSample trùng lặp."),
            ],
            script=(
                "Trước khi xem quy mô từng loài, slide này tổng hợp đầy đủ năm loại dữ liệu dùng trong bài và nguồn gốc công khai của từng loại. "
                "Toàn bộ bảng đo MIC pha loãng mg/L, chuỗi 4 họ protein PGFam và siêu dữ liệu dịch tễ được lấy từ cơ sở dữ liệu công khai BV-BRC. "
                "Ma trận nhị phân 669 protein và chuỗi axit amin FASTA được trích tự động từ NCBI NDARO và RefSeq rồi mã hóa một lần qua ESM-2 150M "
                "của Meta AI. Đặc biệt, siêu dữ liệu châu lục, năm và mã BioSample chỉ dùng để loại bỏ trùng lặp và chia tập kiểm thử mù, tuyệt đối không đưa vào mô hình."
            ),
            qa=(
                "Thầy hỏi: Dữ liệu này em tự đo hay lấy ở đâu, có tin cậy không?",
                "Trả lời: Toàn bộ dữ liệu được tải trực tiếp từ BV-BRC (trung tâm dữ liệu vi sinh công khai do Viện Dị ứng và Bệnh truyền nhiễm Quốc gia Mỹ NIAID tài trợ, công bố trên Nucleic Acids Research 2023) và NCBI NDARO/RefSeq. Em lọc bỏ 100% các bản ghi suy đoán bằng máy tính, chỉ giữ các kết quả đo pha loãng phòng thí nghiệm chuẩn mg/L và loại bỏ trùng lặp theo mã NCBI BioSample."
            ),
        ),
        dict(
            num=12,
            title="Slide 12: 3B. Concrete Real Data Examples (Ví dụ dữ liệu thật BV-BRC & RefSeq)",
            goal="Minh họa trực quan bằng bản ghi thật lấy trực tiếp từ dữ liệu dự án cho cả 5 loại dữ liệu để hội đồng thấy ngay hình thù input và output.",
            items=[
                ("1. Broth MICs (3 bản ghi thật đủ cả 3 dấu =, >, <=)", "Chủng 562.144621 (E. coli, Canada) đo cefoxitin = 4.0 mg/L -> mã hóa (j=2, k=0, chính xác); chủng 562.546600 (Mỹ, máy Sensititre) đo nalidixic acid > 32 mg/L -> (j=5, k=2, kiểm duyệt phải); chủng 562.141307 (Đan Mạch, thẻ đo hẹp Châu Âu) đo nalidixic acid <= 4 mg/L -> (j=2, k=1, kiểm duyệt trái)."),
                ("2. Gene Matrix (Vector nhị phân X_raw)", "Chủng E. coli 562.12961 mang gen lõi blaEC-15 (= 1) và không mang plasmid blaCMY-2 (= 0), được biểu diễn thành vector nhị phân 669 chiều X_raw[i] thuộc {0,1}^669."),
                ("3. Protein FASTA (>WP_000018321.1)", "Chuỗi axit amin thô MSHIQRETSCSRPRLNSNLDADLY... đưa qua ESM-2 150M đóng băng thành vector số thực 640 chiều (lưu đệm và kiểm tra mã băm SHA-256)."),
                ("4. PGFam Seqs (Motif QRDR & chiều dài Porin)", "Đoạn motif gyrA nguyên bản là HPHGDSAVYD (gyrA_S83 = 0); khi chữ S ở vị trí +5 đột biến thành L (HPHGDLAVYD) thì bật bit gyrA_S83 = 1; kênh ompF dài 362 axit amin (>= 85% chuẩn) nên ompF_loss = 0."),
                ("5. Metadata (BioSample, Quốc gia, Năm)", "Ví dụ SAMN03177624 (USA, 2011) và SAMEA104205900 (Denmark, 2016): chỉ dùng để loại bỏ trùng lặp toàn cục và chia tách mù NA <-> EU hoặc quá khứ -> tương lai, không làm đặc trưng đầu vào."),
            ],
            script=(
                "Để minh họa trực quan, slide này trích năm ví dụ thật trực tiếp từ dữ liệu BV-BRC và RefSeq của đồ án. "
                "Ở dòng đầu, nhãn MIC có đủ cả ba dạng bằng, lớn hơn và nhỏ hơn bằng giữa thẻ đo Mỹ và Đan Mạch. "
                "Ma trận gen là vector nhị phân 669 chiều theo mã RefSeq; chuỗi FASTA là chuỗi axit amin thô được ESM-2 nén thành vector 640 chiều; "
                "nhánh QRDR bắt trực tiếp đột biến điểm S83L trong motif gyrA; còn mã BioSample, quốc gia và năm chỉ dùng để loại bỏ trùng lặp và chia tập mù."
            ),
            qa=(
                "Thầy hỏi: Tại sao bản ghi Đan Mạch lại có dấu <= 4 còn bản ghi Mỹ có dấu > 32 trên cùng thuốc nalidixic acid?",
                "Trả lời: Vì phòng thí nghiệm Châu Âu và Bắc Mỹ dùng các thẻ kháng sinh đồ thương mại khác nhau với dải nồng độ khác nhau. Chính sự chênh lệch này làm mô hình chuẩn bị sụp đổ ngưỡng, và là lý do trực tiếp để em thiết kế mô đun SelfTau."
            ),
        ),
        dict(
            num=13,
            title="Slide 13: 3C. Multi-Order Cohorts & 7-Layer Anti-Leakage",
            goal="Chứng minh quy mô tập huấn luyện nguồn, 5 tập kiểm thử mù đa bộ vi khuẩn và quy trình chống rò rỉ dữ liệu 7 lớp.",
            items=[
                ("Tập huấn luyện nguồn (S. enterica Train)", "1.677 bộ gen Salmonella với 16.650 phép đo MIC trên 10 kháng sinh, dùng để học mô hình nguồn và tập hiệu chuẩn tách riêng."),
                ("5 tập kiểm thử mù ngoài (Total 4,503 genomes, 26,780 MICs, 13,941 Exact)", "Gồm S. enterica (10 serovar mới), E. coli (NA <-> EU và tương lai 2013 đến 2022), K. pneumoniae (97,3% ngoài Mỹ, gồm Việt Nam và Thái Lan), A. baumannii CRAB (bộ thứ 2, ưu tiên số 1 của WHO), P. aeruginosa (bộ thứ 3, 78,8% ngoài Mỹ)."),
                ("7-Layer Anti-Leakage (7 lớp chống rò rỉ dữ liệu)", "1) 0 trùng BioSample; 2) Tách rời hoàn toàn serovar/lục địa/năm; 3) Tâm hóa ESM-2 chỉ trên tập train; 4) Chọn siêu tham số bằng 3-fold CV lồng trong train; 5) SelfCoreDecouple và w_prog_ess dùng 0% nhãn test; 6) Hiệu chuẩn Conformal dùng 5-fold OOF; 7) Tách thời gian nghiêm ngặt quá khứ đoán tương lai."),
            ],
            script=(
                "Slide này liệt kê chi tiết quy mô từng tập dữ liệu theo ba bộ vi khuẩn. Tập huấn luyện nguồn gồm 1.677 bộ gen Salmonella "
                "với 16.650 mẫu MIC, còn tập kiểm thử mù bên ngoài gồm 4.503 bộ gen và 26.780 mẫu MIC phủ 5 chi và 3 bộ vi khuẩn. "
                "Mọi bước tiền xử lý, tâm hóa đồ thị, chọn siêu tham số và hiệu chuẩn Conformal đều tuân thủ 7 lớp chống rò rỉ nghiêm ngặt."
            ),
            qa=(
                "Thầy hỏi: Làm sao em chắc chắn không có hiện tượng rò rỉ dữ liệu (data leakage) khi hiệu chuẩn Conformal?",
                "Trả lời: Trên tập nguồn Salmonella em dùng tập hiệu chuẩn tách riêng hoàn toàn khỏi tập huấn luyện. Khi thích nghi ít mẫu trên loài đích, em dùng 5-fold OOF (chia tập train đích thành 5 phần, mỗi phần được chấm điểm bởi mô hình học trên 4 phần còn lại), tuyệt đối không bao giờ tính điểm sai số Conformal trên chính mẫu vừa dùng để khớp trọng số."
            ),
        ),
        dict(
            num=14,
            title="Slide 14: Training Convergence (Đường cong hội tụ L-BFGS-B thật)",
            goal="Trình bày minh chứng huấn luyện thật: hàm loss giảm trơn, không quá khớp (overfitting) và chuẩn đạo hàm hội tụ nhanh.",
            items=[
                ("Biểu đồ trái (Training Total Loss & Validation Censored NLL)", "Đường xanh đậm (tổng hàm mất mát huấn luyện) và đường đỏ đứt (NLL kiểm định trên tập giữ lại) cùng giảm đều và đi ngang nhanh chóng chỉ sau 15 đến 35 vòng lặp L-BFGS-B trên dữ liệu thật A. baumannii imipenem, không có khoảng cách quá khớp."),
                ("Biểu đồ phải (Gradient L2 Norm trên thang log)", "Độ lớn vector đạo hàm giải tích giảm dốc theo thang logarit xuống sát 0, chứng tỏ bộ tối ưu bậc hai L-BFGS-B hội tụ cực nhanh và ổn định nhờ công thức đạo hàm giải tích đã kiểm tra sai phân hữu hạn dưới 10^-6."),
            ],
            script=(
                "Biểu đồ này ghi lại quá trình tối ưu thực tế của L-BFGS-B trên dữ liệu thật A. baumannii imipenem. "
                "Cả hàm mất mát huấn luyện lẫn kiểm định đều giảm trơn tru và hội tụ trong 15 đến 35 bước lặp mà không bị quá khớp, "
                "đồng thời chuẩn đạo hàm giải tích tụt nhanh xuống dưới ngưỡng dừng."
            ),
            qa=(
                "Thầy hỏi: Tại sao hàm mục tiêu lại hội tụ nhanh chỉ trong 20 đến 35 bước lặp?",
                "Trả lời: Vì hàm mất mát hồi quy thứ tự kiểm duyệt cộng phạt L2 là hàm trơn, gần như lồi tốt, và em tự viết tay công thức đạo hàm giải tích chính xác (đã kiểm chứng sai phân hữu hạn lệch dưới 10^-6) truyền trực tiếp cho L-BFGS-B thay vì dùng hạ gradient ngẫu nhiên SGD chậm chạp."
            ),
        ),
        dict(
            num=15,
            title="Slide 15: Hyperparameter Stability (Cao nguyên độ nhạy phẳng)",
            goal="Chứng minh các siêu tham số mặc định (0,97 / 80% / lam_d=2 / ESS=15%) hoàn toàn bền vững, không phải chọn ăn may theo tập test.",
            items=[
                ("Khung 1: SelfCoreDecouple (5 bộ lưới tau_tight và p_core)", "Khi thay đổi ngưỡng gom cụm (0,95 đến 0,98) và ngưỡng độ phổ biến lõi (75% đến 85%), kết quả trên cả Salmonella lẫn E. coli đều phẳng tuyệt đối, giống hệt nhau tới 4 chữ số thập phân."),
                ("Khung 2: SelfTau (lam_d từ 0,5 đến 8,0 — rộng gấp 16 lần)", "Nếu tắt hẳn (lam_d = 0), LL rơi thảm xuống -2,282 nats. Hễ bật SelfTau từ 0,5 đến 8,0 thì điểm LL nằm ổn định trên cao nguyên phẳng khoảng -1,38 đến -1,34 nats; giá trị mặc định 2,0 nằm chính giữa vùng an toàn."),
                ("Khung 3: w_prog_ess (rho_min từ 5% đến 35% — rộng gấp 7 lần)", "Độ phủ xuyên 4 châu lục giữ cực kỳ ổn định từ 90,27% đến 90,58% quanh vạch mục tiêu 90%, chứng tỏ sàn 15% không hề nhạy cảm."),
            ],
            script=(
                "Để chứng minh các siêu tham số không bị tinh chỉnh theo tập test, chúng em quét độ nhạy trên dải rất rộng. "
                "SelfCoreDecouple cho kết quả trùng khít 100% trên cả 5 điểm lưới; còn SelfTau và w_prog_ess đều tạo cao nguyên phẳng rộng gấp 7 đến 16 lần "
                "xung quanh giá trị mặc định đã khóa từ trước."
            ),
            qa=(
                "Thầy hỏi: Em chọn các tham số 0,97; 80%; 2,0; 15% bằng cách nào?",
                "Trả lời: Tất cả được khóa cố định từ cơ sở sinh học và thống kê trước khi chạy kiểm thử (ví dụ 80% tách gen lõi >90% khỏi plasmid <72%; 1 logit mỗi bậc pha loãng hai lần là thang tự nhiên của hồi quy logistic). Sau đó biểu đồ cao nguyên này xác nhận dù đổi tham số đi 7 đến 16 lần thì kết quả vẫn giữ nguyên."
            ),
        ),
        dict(
            num=16,
            title="Slide 16: Result 1 (Salmonella không bảng tra & LOFO)",
            goal="Trình bày kết quả cốt lõi đầu tiên: vượt bảng tra thủ công trên 10 serovar mới và chuyển giao 4/5 họ gen bị che hoàn toàn.",
            items=[
                ("Biểu đồ trái (VME trên 10 serovar Salmonella mới)", "So sánh tỉ lệ bỏ sót ca kháng (càng thấp càng tốt): mô hình rời rạc Lin179 (7,64%) và chuỗi xáo trộn ShufESM2 (7,69%) sót rất nhiều; bảng tra thủ công P1a sót 3,22% (70 ca); UniMIC-ESM2 không dùng bảng tra chỉ còn 2,12% (46/2.172 ca)."),
                ("Biểu đồ phải (LOFO — giấu trọn 5 họ gen kháng)", "Kmer3, mô hình rời rạc và chuỗi xáo trộn đều đạt 0/5; ESM-2 150M chuyển giao thành công 4/5 họ gen chưa từng gặp (cmlA, blaFOX, aac(3)-II, tet(B))."),
                ("Cột số liệu bên phải (7 chỉ số đồng bộ)", "VME 2,12% (độ nhạy ca kháng 97,88%), vẫn kết luận chắc chắn cho 83,05% ca nhạy cảm (chứng tỏ không đoán bừa tất cả là kháng), AUROC 0,9847, độ phủ Conformal 91,51%, LL -0,9606 nats, LOFO 4/5."),
            ],
            script=(
                "Kết quả đầu tiên trên 10 serovar Salmonella hoàn toàn chưa thấy gồm 14.683 mẫu MIC: không dùng bất kỳ bảng tra gen thuốc nào, "
                "UniMIC-ESM2 giảm VME từ 3,22% của bảng tra thủ công xuống chỉ còn 2,12% (độ nhạy ca kháng 97,88%), vẫn loại trừ chắc chắn 83,05% ca nhạy cảm, "
                "AUROC đạt 0,9847 và độ phủ đạt 91,51%. Ở bài thử giấu trọn họ gen LOFO, mô hình chuyển giao được 4 trên 5 họ gen mới trong khi mọi đối thủ đều 0 trên 5."
            ),
            qa=(
                "Thầy hỏi: Họ gen thứ 5 trong LOFO không chuyển giao được là gen nào và tại sao?",
                "Trả lời: Đó là gen kháng sulfonamide sul3. Vì trình tự protein của sul3 quá khác xa sul1 và sul2 (độ tương đồng cosine dưới ngưỡng 0,85), nên không có cạnh nối trong đồ thị. Điều này là giới hạn vật lý tự nhiên của độ tương đồng chuỗi và em báo cáo trung thực trong phần hạn chế."
            ),
        ),
        dict(
            num=17,
            title="Slide 17: Result 1B (Đối chứng công bằng với ML không trọng số)",
            goal="Trả lời trước câu hỏi phản biện gắt nhất của reviewer: 'Có chắc thắng nhờ kiến trúc chứ không phải do ép trọng số bất lợi cho GBDT/RF?'",
            items=[
                ("Biểu đồ trái (VME %) và Biểu đồ phải (AUROC)", "Tất cả đối thủ (GBDT, Random Forest, MLP) đều tắt class_weight=None để không bị méo xác suất, thậm chí đưa luôn đặc trưng đồ thị ESM-2 của mình vào cho GBDT (GBDT_on_ESM2)."),
                ("ESM-2 boosts fair GBDT AUROC by +7.1 pp", "Chỉ riêng việc cấp đặc trưng đồ thị ESM-2 đã kéo AUROC của GBDT từ 0,912 lên 0,982 (+7,1 điểm phần trăm), chứng minh sức mạnh độc lập của tầng biểu diễn đồ thị."),
                ("Unweighted trees suffer 41.7% to 49.4% VME", "Tuy AUROC cao, nhưng vì thiếu mô hình kiểm duyệt và cận trên Conformal, các cây quyết định không trọng số vẫn bỏ sót tới 41,7% đến 49,4% ca kháng thuốc (khoảng 1.000 ca!)."),
                ("UniMIC cuts VME 20 to 23x & beats all 5 baselines on LL (p <= 0.021)", "UniMIC-ESM2 vừa kéo VME xuống còn 2,12% (thấp hơn 20 đến 23 lần), vừa thắng có ý nghĩa thống kê cả 5 mô hình đối chứng về điểm xác suất LL."),
            ],
            script=(
                "Để đối chứng công bằng nhất với học máy cổ điển, em tắt trọng số lớp trên GBDT, Random Forest và MLP, thậm chí đưa nguyên "
                "đặc trưng đồ thị ESM-2 của mình vào cho GBDT. Kết quả bóc tách rất rõ hai lớp đóng góp: đồ thị ESM-2 tự nó giúp GBDT tăng +7,1 điểm AUROC; "
                "nhưng thiếu đầu hồi quy kiểm duyệt và cận trên Conformal thì cây quyết định vẫn bị vọt VME lên 41,7% đến 49,4%. UniMIC-ESM2 giảm VME 20 đến 23 lần "
                "và thắng thống kê toàn bộ 5 đối thủ về log-likelihood."
            ),
            qa=(
                "Thầy hỏi: Tại sao GBDT_on_ESM2 có AUROC tận 0,982 mà VME lại cao tới 41,7%?",
                "Trả lời: Vì dữ liệu Salmonella mất cân bằng mạnh (chỉ ~15% là kháng thuốc). AUROC đo khả năng xếp hạng thứ tự, còn ngưỡng cắt mặc định 0,5 của cây không trọng số tối ưu độ chính xác chung nên bỏ sót gần một nửa ca kháng. Nếu cố bật class_weight='balanced' thì xác suất lại bị bóp méo làm hỏng LL. Chỉ kết hợp hồi quy kiểm duyệt và cận trên Conformal mới giải quyết đồng thời cả hai."
            ),
        ),
        dict(
            num=18,
            title="Slide 18: Result 2 & 3 (SelfCoreDecouple & Thích nghi ít mẫu liên chi)",
            goal="Chứng minh hệ thống vượt sang hai chi vi khuẩn hoàn toàn mới (E. coli và K. pneumoniae) cả khi 0 nhãn lẫn khi chỉ có 20 đến 50 nhãn.",
            items=[
                ("Biểu đồ trái (Giải cứu 0 nhãn trên E. coli)", "Trước khi bật SelfCoreDecouple (cột đỏ), gen lõi blaEC gây báo động giả làm số ca chốt chắc nhạy cảm của cefoxitin (FOX) tụt còn 5,2% và amoxicillin/clavulanate (AUG) còn 0,3%. Sau khi bật (cột xanh, 0% nhãn), FOX vọt lên 77,5% (tăng 15 lần) và AUG lên 50,8% (tăng 195 lần)."),
                ("Biểu đồ phải (Đường cong học ít mẫu trên K. pneumoniae)", "Khi có thêm chỉ 20 đến 50 chủng K. pneumoniae được gán nhãn (97,3% ngoài Mỹ), AdaptiveTransfer_SelfTau hạ VME xuống gấp 10 lần ngay tại 20 mẫu (từ 33,8% xuống 3,3%, và xuống 1,39% tại 50 mẫu), không hề bị chuyển giao âm."),
                ("Takeaway (Dòng chốt dưới cùng)", "SelfCoreDecouple đạt chính xác 225/225 qua 4 chi và 3 bộ vi khuẩn; AdaptiveTransfer tự tắt tiên nghiệm Salmonella 90% số lần trên K. pn. FOX để học đúng blaKPC, blaNDM-1 và blaOXA-48."),
            ],
            script=(
                "Chuyển sang hai chi vi khuẩn mới là E. coli và K. pneumoniae. Ở biểu đồ trái, SelfCoreDecouple không cần nhãn lập tức giải cứu dự báo trên E. coli: "
                "ca chốt chắc cefoxitin tăng 15 lần từ 5,2% lên 77,5%, còn amoxicillin/clavulanate tăng 195 lần từ 0,3% lên 50,8%. "
                "Ở biểu đồ phải, khi có thêm chỉ 20 mẫu K. pneumoniae gán nhãn, AdaptiveTransfer kéo VME giảm 10 lần từ 33,8% xuống 3,3% mà không bị chuyển giao âm."
            ),
            qa=(
                "Thầy hỏi: Trong thực tế bệnh viện có dễ kiếm 20 đến 50 mẫu gán nhãn để chạy AdaptiveTransfer không?",
                "Trả lời: Rất khả thi ạ. Một bệnh viện tuyến trung ương thực hiện hàng trăm ca kháng sinh đồ mỗi tháng; chỉ cần gom 20 đến 50 chủng địa phương đã có kết quả nuôi cấy là mô hình thích nghi xong trong chưa đầy 1 giây trên CPU."
            ),
        ),
        dict(
            num=19,
            title="Slide 19: Result 4 (4 dịch chuyển xuyên lục địa & Phép thử nhân quả Vitek)",
            goal="Chứng minh SelfTau và w_prog_ess cứu được triển khai xuyên châu lục (Bắc Mỹ <-> Châu Âu, Châu Âu/Mỹ <-> Đông Nam Á) với bằng chứng nhân quả trực tiếp.",
            items=[
                ("Biểu đồ trái (4-Continent Mean LL)", "Không điều chuẩn ngưỡng (NoTau) bị tụt trung bình xuống -2,289 nats (riêng nalidixic acid EU -> NA sập tới -13,85 nats). SelfTau (cột xanh đậm) nâng lên -1,355 nats, thậm chí thắng cả SalTau (-1,465 nats)."),
                ("Biểu đồ phải (4-Continent Coverage %)", "Độ phủ không trọng số (Unw, cột đỏ) tụt xuống 76,5% (riêng NAL chỉ còn 16,3%). Nhờ w_prog_ess (ESS, cột xanh), độ phủ hồi phục về đúng chuẩn mục tiêu 90% (90,5% trung bình; NAL lên 99,9%)."),
                ("Vitek causal test: 6 / 6 wins (+8.6 pp EA)", "Phép thử nhân quả: giữ nguyên 100% bộ gen và nhãn thật Bắc Mỹ, chỉ cắt hẹp khung đo tập huấn luyện theo đúng chuẩn thẻ máy Vitek -> SelfTau thắng tuyệt đối 6/6 thuốc và tăng EA thêm +8,6 điểm phần trăm, khẳng định mối quan hệ nhân quả trực tiếp."),
            ],
            script=(
                "Trên bốn kịch bản triển khai xuyên lục địa thực tế, mô hình không điều chuẩn ngưỡng bị sụp đổ tới -13,85 nats trên nalidixic acid "
                "và độ phủ tụt còn 76,5%. Kết hợp SelfTau và w_prog_ess tăng nalidixic acid thêm +11,85 nats, nâng trung bình 4 châu lục lên -1,355 nats "
                "(vượt cả SalTau) và đưa độ phủ về chuẩn 90,5%. Phép thử nhân quả thu hẹp thẻ đo theo chuẩn máy Vitek xác nhận SelfTau thắng 6 trên 6 kháng sinh."
            ),
            qa=(
                "Thầy hỏi: Tại sao phép thử Vitek lại được gọi là 'phép thử nhân quả' (causal test)?",
                "Trả lời: Vì ở dữ liệu xuyên lục địa thật, vừa khác thẻ đo vừa khác chủng vi khuẩn giữa các châu lục. Khi em giữ nguyên đúng cùng một tập bộ gen và nhãn thật Bắc Mỹ, chỉ thay đổi duy nhất một yếu tố là thu hẹp ngưỡng đo theo máy Vitek, mọi sự sụp đổ của NoTau và sự phục hồi 6/6 của SelfTau chắc chắn 100% do cơ chế kiểm duyệt thẻ đo gây ra."
            ),
        ),
        dict(
            num=20,
            title="Slide 20: Result 5 (Đa bộ vi khuẩn Order 2 & 3, Thời gian & QRDR/Porin)",
            goal="Chứng minh hệ thống mở rộng vượt ra ngoài họ Enterobacterales sang 2 bộ vi khuẩn cực khó của WHO và theo dòng thời gian 10 năm.",
            items=[
                ("Future E. coli + QRDR: +0.404 nats, 0% CIP VME", "Huấn luyện trên E. coli <= 2012 để dự báo tương lai 2013 đến 2022: gắn thêm 8 đặc trưng QRDR/Porin cải thiện đồng loạt mọi độ đo (+0,404 nats LL, EA từ 80,0% lên 84,3%, AUROC lên 0,931, VME ciprofloxacin 0,00%)."),
                ("Abau6 CRAB (Order 2 — A. baumannii 6 thuốc kháng carbapenem)", "Ưu tiên số 1 của WHO, thuộc bộ Moraxellales: UniMIC_SelfTau đứng số 1 về LL (-0,9061), độ phủ 89,9%, VME 2,00%, và AUROC trên 2 thuốc carbapenem (IMP, MEM) đạt 0,905."),
                ("Paer6 (Order 3 — P. aeruginosa 6 thuốc)", "Thuộc bộ thứ 3 Pseudomonadales (78,8% ngoài Mỹ): UniMIC_SelfTau đứng số 1 cả về LL (-1,4327) lẫn AUROC (0,755), độ phủ 91,1%, thắng tuyệt đối 30 trên 30 cặp so với GBDT và GBDT_on_ESM2."),
            ],
            script=(
                "Ở nhóm kết quả mở rộng, trước hết nhánh QRDR/Porin trên E. coli tương lai giai đoạn 2013 đến 2022 giúp tăng đồng loạt mọi chỉ số, "
                "LL tăng +0,404 nats và VME ciprofloxacin bằng 0%. Trên bộ vi khuẩn thứ hai A. baumannii CRAB gồm 6 thuốc, UniMIC đứng nhất về LL "
                "với độ phủ 89,9% và AUROC carbapenem 0,905. Trên bộ thứ ba P. aeruginosa, UniMIC đứng nhất cả LL lẫn AUROC, thắng 30 trên 30 trước GBDT."
            ),
            qa=(
                "Thầy hỏi: Tại sao AUROC trên P. aeruginosa (0,755) lại thấp hơn trên A. baumannii (0,902)?",
                "Trả lời: Vì theo y văn vi sinh (Lister et al., Clinical Microbiology Reviews 2009), P. aeruginosa kháng thuốc chủ yếu bằng cơ chế điều hòa ngoài vùng mã hóa (tắt phiên mã kênh oprD, tăng biểu hiện bơm đẩy MexAB-OprM). Mọi mô hình chỉ nhìn trình tự mã hóa protein đều gặp trần sinh học này, và ngay trong giới hạn đó UniMIC vẫn đứng số 1 vượt trội mọi mô hình học máy."
            ),
        ),
        dict(
            num=21,
            title="Slide 21: Statistical Verification (Kiểm định Paired Bootstrap & Wilcoxon)",
            goal="Khẳng định mọi chiến thắng đều có ý nghĩa thống kê chặt chẽ (không phải ngẫu nhiên do chia tập may rủi).",
            items=[
                ("Paired Bootstrap (2.000 lần) & Two-sided Wilcoxon test", "So sánh từng cặp cùng thuốc và cùng lần chia (paired) để tính khoảng tin cậy 95% của chênh lệch Mean dLL và giá trị p hai phía (p < 0,05 là có ý nghĩa thống kê; p < 10^-5 là cực kỳ mạnh)."),
                ("Sal10 Unseen Serovars", "Thắng GBDT_Fair (+0,281 nats, p = 2,94e-8) và thắng cả GBDT_on_ESM2_HomGraph (+0,114 nats, p = 1,66e-2)."),
                ("Cross-Genus Few-Shot", "Thắng tuyệt đối 16/16 cặp so với GBDT_on_ESM2 (+0,443 nats, p = 2,41e-17)."),
                ("E. coli @100 + QRDR", "Thắng 26/30 cặp so với bản không có QRDR (+0,036 nats, p = 1,40e-5)."),
                ("Abau6 CRAB (Order 2) & Paer6 (Order 3)", "Thắng 26 đến 29/30 trên A. baumannii (p <= 4,71e-7) và thắng tuyệt đối 30/30 trên P. aeruginosa (p = 1,86e-9)."),
            ],
            script=(
                "Bảng này tổng hợp kiểm định thống kê bằng paired Bootstrap 2.000 lần và kiểm định Wilcoxon hai phía cho toàn bộ các kết luận chính. "
                "Từ Salmonella, thích nghi liên chi, mở rộng QRDR cho đến hai bộ vi khuẩn Order 2 và Order 3, độ cải thiện Mean dLL đều dương rõ rệt "
                "với giá trị p rất nhỏ, từ 10^-2 đến 10^-17."
            ),
            qa=(
                "Thầy hỏi: Tại sao dùng kiểm định Wilcoxon mà không dùng t-test?",
                "Trả lời: Vì chênh lệch log-likelihood giữa các loại kháng sinh khác nhau không nhất thiết tuân theo phân phối chuẩn (Gaussian). Kiểm định dấu hạng Wilcoxon là kiểm định phi tham số bắt cặp, an toàn hơn và chuẩn mực hơn cho dữ liệu y sinh."
            ),
        ),
        dict(
            num=22,
            title="Slide 22: Honest Limits, Clinical SOP & Future Work",
            goal="Thể hiện tư duy khoa học trung thực, chín chắn: chỉ rõ giới hạn thật, quy trình vận hành bệnh viện và hướng phát triển tiếp theo.",
            items=[
                ("Clinical triage tool, not standalone FDA AST", "Định vị trung thực: vì chuẩn FDA yêu cầu VME <= 1,5% và EA >= 90% trên mọi thuốc, hệ thống đóng vai trò sàng lọc sớm và giám sát bộ gen (chuyển ca giáp ranh đi nuôi cấy), chưa thay thế hoàn toàn phòng lab."),
                ("Non-CDS regulation caps Paer AUROC at 0.755", "Thừa nhận rõ trần sinh học do vùng không mã hóa (promoter, bơm đẩy) trên P. aeruginosa."),
                ("Abau6 ties RF_Fair on LL (p = 0.792)", "Nêu thẳng điểm hòa thống kê với Random Forest trên A. baumannii (nơi 5/6 thuốc không có tiên nghiệm từ Salmonella), chứng tỏ báo cáo không hề tô hồng."),
                ("Full ledger: 64 passed, 32 failed / 96 tests", "Minh bạch toàn bộ sổ cái 96 giả thuyết chốt trước."),
                ("Hospital SOP & 4 Next Steps", "Quy trình bệnh viện: chạy SelfCoreDecouple không nhãn -> hiệu chuẩn lại mỗi 50 chủng mới -> chuyển ca giáp ranh đi cấy. 4 hướng tiếp theo: mã hóa promoter/bơm đẩy, dự báo thuốc mới với ChemBERTa-2, giải trình tự nhanh Nanopore (< 6 giờ), và thử nghiệm tiến cứu tại bệnh viện Việt Nam."),
            ],
            script=(
                "Cuối cùng, em xin trình bày thẳng thắn các giới hạn thực tế của đề tài. UniMIC-ESM2 được định vị là công cụ phân tầng lâm sàng "
                "và giám sát bộ gen, với trần sinh học ngoài vùng mã hóa ở P. aeruginosa và điểm hòa với RF_Fair trên A. baumannii. "
                "Quy trình bệnh viện khuyến nghị gồm tách lõi không nhãn, hiệu chuẩn lại mỗi 50 chủng mới và chuyển ca không chắc chắn đi cấy. "
                "Hướng phát triển tiếp theo là bổ sung mô hình promoter, dự báo thuốc mới bằng ChemBERTa-2, chạy trên dữ liệu Nanopore dưới 6 giờ "
                "và kiểm chứng tiến cứu tại bệnh viện Việt Nam."
            ),
            qa=(
                "Thầy hỏi: Nếu chỉ chọn 1 hướng tiếp theo quan trọng nhất để làm sau GR2, em chọn hướng nào?",
                "Trả lời: Em sẽ ưu tiên kết hợp giải trình tự nhanh Oxford Nanopore (< 6 giờ) cùng nhánh mã hóa vùng promoter ngắn ngay phía trước các gen ampC và oprD, vì hai bước này trực tiếp rút ngắn thời gian chờ xuống trong ngày và phá vỡ trần sinh học trên P. aeruginosa."
            ),
        ),
        dict(
            num=23,
            title="Slide 23: Thank You & Q&A (Lời cảm ơn và Hỏi đáp)",
            goal="Kết thúc gọn gàng, lịch sự, giữ đường link GitHub và kiểm toán 104/104 ngay trên màn hình trong suốt phần hỏi đáp.",
            items=[
                ("THANK YOU! / Questions & Discussion", "Kết thúc rõ ràng, mời hội đồng đặt câu hỏi."),
                ("Code & 104/104 Audit link", "Giữ link GitHub mở để nếu hội đồng muốn xem code hoặc lệnh kiểm toán, có thể mở ngay lập tức."),
            ],
            script=(
                "Phần trình bày của em đến đây là kết thúc. Em xin trân trọng cảm ơn thầy cô trong hội đồng đã lắng nghe "
                "và rất mong nhận được câu hỏi cũng như góp ý từ thầy cô ạ."
            ),
            qa=(
                "Mẹo nhỏ khi trả lời phản biện",
                "Luôn bắt đầu bằng 1 câu chốt thẳng vào ý thầy hỏi (Có / Không / Đúng là có giới hạn đó), sau đó dẫn đúng 1 con số hoặc 1 slide cụ thể (ví dụ 'như em trình bày ở Slide 13 về cao nguyên độ nhạy' hoặc 'ở Slide 15 đối chứng không trọng số') để thầy thấy em nắm chắc toàn bộ đồ án."
            ),
        ),
    ]


# thực hiện xử lý cho hàm esc vi
def esc_vi(s: str) -> str:
    s = str(s).replace("—", ", ").replace("–", " đến ")
    for a, b in [("\\", "\\textbackslash{}"), ("_", "\\_"), ("%", "\\%"), ("&", "\\&"), ("#", "\\#"), ("$", "\\$"), ("^", "\\textasciicircum{}")]:
        s = s.replace(a, b)
    s = (s.replace("→", "$\\rightarrow$").replace("↔", "$\\leftrightarrow$")
          .replace("≥", "$\\geq$").replace("≤", "$\\leq$").replace("±", "$\\pm$")
          .replace("×", "$\\times$"))
    return s


# xây dựng và tạo dữ liệu cho phần build guide pdf
def build_guide_pdf():
    imgs = render_slide_images()
    guides = get_slide_guides()

    glossary_rows = [
        ("MIC (Minimum Inhibitory Concentration)", "Nồng độ kháng sinh thấp nhất diệt/ức chế được vi khuẩn (đo theo thang gấp đôi 0.5, 1, 2, 4, 8... mg/L). MIC nhỏ là nhạy cảm (S), MIC lớn là kháng thuốc (R)."),
        ("AST (Antimicrobial Susceptibility Testing)", "Xét nghiệm kháng sinh đồ nuôi cấy trong phòng thí nghiệm (mất 24 đến 72 giờ)."),
        ("WGS (Whole Genome Sequencing)", "Giải trình tự toàn bộ bộ gen (DNA) của chủng vi khuẩn."),
        ("Censored MIC (MIC bị kiểm duyệt)", "Kết quả máy đo bị chặn ngưỡng kiểu '<= 0.25' hoặc '> 32' thay vì số chính xác '='."),
        ("VME (Very Major Error)", "Lỗi nghiêm trọng nhất: vi khuẩn thực chất kháng thuốc (R) nhưng máy đoán là nhạy cảm (S). Càng thấp càng an toàn."),
        ("ME (Major Error)", "Lỗi ngược lại: vi khuẩn nhạy cảm (S) nhưng máy đoán là kháng (R), dễ làm bác sĩ dùng thuốc dự trữ đắt tiền."),
        ("EA (Essential Agreement)", "Tỉ lệ dự báo đúng MIC trong phạm vi sai số cho phép +-1 bậc pha loãng hai lần."),
        ("LL (Log-Likelihood, đơn vị nats)", "Điểm chất lượng dự báo xác suất trên tập kiểm thử (số âm; càng gần 0 tức càng lớn thì dự báo xác suất càng chính xác)."),
        ("AUROC", "Khả năng phân biệt giữa chủng kháng và chủng nhạy (từ 0,5 đến 1,0; càng gần 1,0 càng tốt)."),
        ("Conformal Prediction (Khoảng tin cậy 90%)", "Kỹ thuật thống kê tạo ra khoảng nồng độ [L, U] đảm bảo xác suất chứa MIC thật ít nhất 90%."),
        ("Kish ESS (Effective Sample Size)", "Số mẫu hiệu chuẩn có hiệu lực thực sự sau khi gán trọng số dịch chuyển; giữ >= 15% giúp khoảng tin cậy ổn định."),
        ("ESM-2 150M", "Mô hình ngôn ngữ protein tiền huấn luyện của Meta AI (150 triệu tham số), biến mỗi chuỗi protein thành vector 640 chiều."),
        ("HomGraph (Đồ thị tương đồng)", "Đồ thị nối các protein có độ giống nhau cosine >= 0,85 sau khi tâm hóa trên tập train."),
        ("LOFO (Leave-One-Family-Out)", "Bài kiểm tra khắc nghiệt: giấu hoàn toàn 1 họ gen kháng lúc học rồi xem mô hình có nhận ra họ gen mới đó khi test không."),
        ("SelfCoreDecouple", "Thuật toán không cần nhãn tự gom cụm gen giống nhau >= 0,97 xuất hiện ở >= 80% chủng đích để đánh dấu gen lõi và cắt cạnh nối sang plasmid."),
        ("AdaptiveTransfer", "Học chuyển giao tự động dùng kiểm chứng chéo 3 fold trong tập train đích để quyết định giữ hay tắt kiến thức từ Salmonella."),
        ("SelfTau", "Phạt giãn cách các ngưỡng MIC bị khuyết về 1 logit mỗi bậc pha loãng, chống sụp đổ xác suất khi đổi thẻ đo bệnh viện."),
        ("QRDR / Porin", "QRDR là vùng đột biến điểm trên gen gyrA/parC gây kháng quinolone; Porin (OmpF/OmpC) là kênh màng cho thuốc đi vào tế bào."),
    ]

    gloss_tex = "\n".join(
        f"\\textbf{{{esc_vi(k)}}} & {esc_vi(v)} \\\\\n\\midrule"
        for k, v in glossary_rows[:-1]
    ) + f"\n\\textbf{{{esc_vi(glossary_rows[-1][0])}}} & {esc_vi(glossary_rows[-1][1])} \\\\"

    slide_sections = []
    for g, img_path in zip(guides, imgs):
        rel_img = f"slides/{img_path.name}"
        bullet_lines = "\n".join(
            f"    \\item \\textbf{{{esc_vi(k)}:}} {esc_vi(v)}"
            for k, v in g["items"]
        )
        qa_q, qa_a = g["qa"]
        sec = (
            f"\\clearpage\n"
            f"\\section*{{{esc_vi(g['title'])}}}\n"
            f"\\addcontentsline{{toc}}{{section}}{{{esc_vi(g['title'])}}}\n"
            f"\\noindent\\textbf{{Mục tiêu của slide:}} {esc_vi(g['goal'])}\n\n"
            f"\\begin{{center}}\n"
            f"\\fbox{{\\includegraphics[width=0.78\\textwidth]{{{rel_img}}}}}\n"
            f"\\end{{center}}\n\n"
            f"\\noindent\\textbf{{1. Giải thích từng nội dung, con số và thuật ngữ trên slide:}}\n"
            f"\\begin{{itemize}}[leftmargin=16pt, itemsep=3pt, topsep=3pt]\n"
            f"{bullet_lines}\n"
            f"\\end{{itemize}}\n\n"
            f"\\noindent\\textbf{{2. Lời thuyết trình gợi ý (nói khi chiếu slide này):}}\n\n"
            f"\\noindent\\textit{{{esc_vi(g['script'])}}}\n\n"
            f"\\vspace{{4pt}}\n"
            f"\\noindent\\textbf{{3. Câu hỏi phản biện dễ gặp \\& cách trả lời gọn:}}\n"
            f"\\begin{{itemize}}[leftmargin=16pt, itemsep=2pt, topsep=2pt]\n"
            f"    \\item \\textbf{{{esc_vi(qa_q)}}}\n"
            f"    \\item {esc_vi(qa_a)}\n"
            f"\\end{{itemize}}\n"
        )
        slide_sections.append(sec)

    tex = r"""\documentclass[a4paper,11pt]{article}
\usepackage[utf8]{vietnam}
\usepackage[top=1.9cm, bottom=2.0cm, left=2.0cm, right=2.0cm]{geometry}
\usepackage{graphicx}
\usepackage{booktabs}
\usepackage{array}
\usepackage{longtable}
\usepackage{enumitem}
\usepackage{fancyhdr}
\usepackage{xurl}
\usepackage[colorlinks=true,linkcolor=black,urlcolor=black]{hyperref}

\newcolumntype{L}[1]{>{\raggedright\arraybackslash}p{#1}}
\let\OldUnderscore\_
\renewcommand{\_}{\OldUnderscore\penalty0\hspace{0pt}}
\raggedbottom
\emergencystretch=3em
\tolerance=2000
\hbadness=10000
\setlength{\parskip}{5pt}
\setlength{\fboxsep}{1.5pt}
\setlength{\fboxrule}{0.5pt}

\pagestyle{fancy}
\fancyhf{}
\fancyhead[L]{\small Cẩm nang giải thích chi tiết Slide Báo cáo GR2: UniMIC-ESM2}
\fancyhead[R]{\small Trang \thepage}
\renewcommand{\headrulewidth}{0.4pt}
\setlength{\headheight}{14pt}

\begin{document}

\begin{titlepage}
\thispagestyle{empty}
\centering
\vspace*{1.6cm}
{\large \textbf{ĐẠI HỌC BÁCH KHOA HÀ NỘI}}\\
{\normalsize Trường Công nghệ Thông tin và Truyền thông (SoICT)}\\[2.0cm]

{\LARGE \textbf{CẨM NANG GIẢI THÍCH CHI TIẾT}}\\[0.35cm]
{\LARGE \textbf{TỪNG SLIDE BÁO CÁO CUỐI KỲ GR2}}\\[0.9cm]
{\large \textbf{Đề tài: UniMIC-ESM2 (Dự báo MIC kèm khoảng tin cậy Conformal\\xuyên bộ vi khuẩn và xuyên châu lục)}}\\[1.8cm]

\begin{tabular}{@{}ll@{}}
\textbf{Sinh viên thực hiện:} & Nguyễn Bích Loan (MSSV: 20235966) \\
\textbf{Chương trình:} & Global ICT, SoICT, HUST \\
\textbf{Giảng viên hướng dẫn:} & TS. Nguyễn Hồng Quang \\
\textbf{Tài liệu đối chiếu:} & \texttt{Slide\_Bao\_cao\_Cuoi\_ky\_UniMIC\_ESM2.pptx} (23 slide) \\
\textbf{Mã nguồn \& Kiểm toán:} & \url{https://github.com/bennyy117/adaptive\_salmonella} \\
\end{tabular}

\vfill
{\normalsize Tài liệu tự học, giải thích từng thuật ngữ, con số, sơ đồ, biểu đồ,\\lời thuyết trình gợi ý và câu hỏi phản biện cho đủ 23/23 slide.}\\[0.6cm]
{\normalsize Hà Nội, 2026}
\end{titlepage}

\tableofcontents

\clearpage
\section*{Bảng tra nhanh 18 thuật ngữ cốt lõi (đọc trong 1 phút)}
\addcontentsline{toc}{section}{Bảng tra nhanh 18 thuật ngữ cốt lõi}

Trước khi xem từng slide, bảng dưới đây giải thích nhanh 18 thuật ngữ tiếng Anh xuất hiện nhiều nhất trên bộ slide bằng ngôn ngữ dễ hiểu:

{\small
\setlength{\tabcolsep}{5pt}
\begin{longtable}{@{}L{4.8cm}L{11.6cm}@{}}
\toprule
\textbf{Thuật ngữ trên slide} & \textbf{Giải thích dễ hiểu} \\
\midrule
\endfirsthead
\multicolumn{2}{@{}l}{\textit{\small Bảng tra thuật ngữ (tiếp theo)}} \\
\toprule
\textbf{Thuật ngữ trên slide} & \textbf{Giải thích dễ hiểu} \\
\midrule
\endhead
\bottomrule
\endlastfoot
""" + gloss_tex + r"""
\end{longtable}}

""" + "\n".join(slide_sections) + r"""
\end{document}
"""
    WORK.mkdir(parents=True, exist_ok=True)
    tex_path = WORK / "guide.tex"
    tex_path.write_text(tex, encoding="utf-8")

    env = os.environ.copy()
    env["PATH"] = MIKTEX + ";" + env.get("PATH", "")
    for _ in range(2):
        subprocess.run(
            ["pdflatex", "--enable-installer", "-interaction=nonstopmode", "guide.tex"],
            cwd=str(WORK), check=True, env=env,
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )

    log = (WORK / "guide.log").read_text(encoding="utf-8", errors="ignore")
    hbox = [float(m.group(1)) for m in re.finditer(r"Overfull \\hbox \(([0-9.]+)pt too wide\)", log)]
    vbox = [ln for ln in log.splitlines() if "Overfull \\vbox" in ln]
    shutil.copyfile(WORK / "guide.pdf", OUT_PDF)
    print(f"Built {OUT_PDF.name} ({OUT_PDF.stat().st_size/1e6:.2f} MB) | Overfull hbox: {len(hbox)} (max={max(hbox) if hbox else 0.0:.2f}pt) | vbox: {len(vbox)}")


if __name__ == "__main__":
    build_guide_pdf()
