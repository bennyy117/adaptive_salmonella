"""Produce human-readable reports from frozen, verified scientific outputs."""
import json
import numpy as np
import pandas as pd
from annotate import ROOT, OUT, RAW, sha256

PILOT = ROOT / 'results/gr1_gcn/loss_pilot/AMP_posweight_seed42'


def table(frame,columns):
    def cell(value):
        if isinstance(value,(float,np.floating)):
            return f'{value:.4f}'
        return str(value).replace('|',', ')
    return '\n'.join(['| '+' | '.join(columns)+' |','| '+' | '.join(['---']*len(columns))+' |']+
                     ['| '+' | '.join(cell(row[c]) for c in columns)+' |' for _,row in frame.iterrows()])


def catalog_report():
    require = json.loads((OUT / 'independent_verification.json').read_text())
    assert require['status']=='passed'
    inventory = pd.read_csv(OUT / 'family_inventory.csv')
    fam = inventory[inventory.type=='AMR'].copy()
    with np.load(RAW / 'family_presence.npz',allow_pickle=False) as z:
        amr = z['X'][:,z['types']=='AMR']
    novel = fam.n_clusters_mapped_original.to_numpy()==0
    audit = dict(n_original_gene_columns=18125,n_queried_features=2352,query_feature_coverage=2352/18125,
                 n_unqueried_features=15773,n_amr_families=len(fam),
                 n_original_mapped_amr_families=int((~novel).sum()),n_unmapped_amr_families=int(novel.sum()),
                 n_genomes_with_any_unmapped_amr_family=int((amr[:,novel].sum(1)>0).sum()),
                 n_unique_amr_family_memberships=len(np.unique(amr,axis=0)))
    (OUT / 'coverage_audit.json').write_text(json.dumps(audit,indent=2))
    metrics = pd.read_csv(OUT / 'metrics.csv').set_index(['drug','representation'])
    comparison = pd.read_csv(OUT / 'comparison.csv')
    rows = []
    for drug in ['AMP','AUG','AXO','CHL','FOX']:
        b = metrics.loc[(drug,'mapped_protein_presence_baseline')]
        a = metrics.loc[(drug,'mapped_plus_amr_families')]
        s = metrics.loc[(drug,'mapped_plus_shuffled_amr_families')]
        only = metrics.loc[(drug,'amr_family_only')]
        rows.append(dict(Thuoc=drug,AP_810=b.average_precision,AP_810_family=a.average_precision,
                         delta_AP=a.average_precision-b.average_precision,AP_shuffle=s.average_precision,
                         F1_810=b.f1,F1_810_family=a.f1,recall_810_family=a.recall,AP_family_only=only.average_precision))
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / 'report_table.csv',index=False)
    text = f'''# Kiểm tra toàn bộ protein đại diện và tổng hợp family AMR

Ngày 07/11/2026. **Mở rộng từ ba cluster mới sang toàn bộ trình tự hiện có vẫn chưa tạo cải thiện F1 hoặc recall ở cả năm thuốc.** AP khi thêm family chỉ thay đổi từ −0,00040 đến +0,00170. Đây là kết quả readout Logistic Regression trên train, chưa phải kết quả GCN mới.

## Đã làm thêm những gì

Đối chiếu **3.183 cặp feature–sequence thuộc 2.352 cột gene**: 2.869 cặp gốc từ sáu genome nguồn và 314 cặp đã khôi phục từ 13 genome. Dùng lại snapshot NCBI **2026-10-29.1**, DIAMOND 2.2.8, ngưỡng identity ≥95%, coverage cả query/reference ≥90%, E-value ≤1e-10. Các reference gần điểm nhưng khác family/loại hoặc thuộc ngữ cảnh bị loại được giữ mơ hồ. Một cluster chỉ được chú giải khi mọi sequence đại diện cùng đồng thuận.

Có **59 cluster có homolog đồng thuận**: 9 AMR, 27 VIRULENCE, 23 STRESS. Chúng tạo 8, 26 và 20 family tương ứng. Có 2.287 cluster không qua bộ lọc và 6 cluster thiếu đồng thuận/mơ hồ. Positive control tìm lại đúng reference; **0/3.183 query xáo amino acid** qua ngưỡng. Các control này kiểm tra quy trình ở điều kiện hiện tại, không xác lập độ nhạy hay độ đặc hiệu trên dữ liệu thực chưa biết.

Đây là homology matching với protein catalog, **chưa chạy executable AMRFinderPlus hoặc VFDB**. Pipeline AMRFinderPlus chính thức còn có HMM, phân cấp family và các quy tắc theo ngữ cảnh; vì vậy không coi cách đối chiếu này là tương đương toàn bộ công cụ. Xem [phương pháp của NCBI](https://github.com/ncbi/amr/wiki/Methods).

## Tám family AMR đang chú giải được

{table(fam,['gene_family','n_clusters','n_clusters_mapped_original','n_present_genomes','n_genomes_only_unmapped_cluster'])}

Các cột cuối là số genome có ít nhất một cluster thuộc family, gộp bằng OR từ ma trận gene gốc. Chúng **chỉ phản ánh các cluster đã có sequence và được chú giải**, không phải kết quả tìm gene trực tiếp trên đủ 1.167 assembly. Không gọi allele hay phenotype theo từng isolate từ một protein đại diện.

Ba family đã được graph gốc giữ lại (`aac(6')`, `mdsA`, `mdsB`) gần như có ở mọi mẫu. Năm family còn lại chỉ được ghi nhận ở tổng cộng **15/1.167 genome**; `dfrA17` có hai cluster nhưng OR chỉ có một genome. Các gene liên quan kháng thuốc ngoài năm thuốc nghiên cứu vẫn được giữ vì annotation không dùng phenotype để chọn feature.

Các sequence đại diện hiện mới phủ **12,98% số cột gene** (2.352/18.125); còn **15.773 cột chưa có query**. Vì vậy không tìm thấy một family trong bảng không chứng minh family đó vắng mặt trong cohort. Annotation này cũng chưa bổ sung đột biến điểm, biến thể điều hòa, biểu hiện gene hoặc copy number.

## Readout trên cùng fold train đã cố định

Dùng đúng ba fold theo signature graph trong **816 mẫu train gốc mỗi thuốc**, LR L2 C=1, balanced, liblinear, threshold 0,5. Feature hằng chỉ lọc bằng phần fit của fold. Validation/test gốc không tham gia. Baseline 810 protein tái sử dụng OOF đã kiểm chứng; family presence dùng khóa catalog chính xác và OR cluster, không chọn theo nhãn. Khối family của control được xáo riêng trong fit/evaluation từng fold.

{table(frame,list(frame.columns))}

F1 và recall khi thêm family bằng baseline ở cả năm thuốc. AP tăng nhẹ ở AUG/AXO/CHL, giảm ở AMP/FOX; các chênh lệch chưa đủ để kết luận có lợi ích ổn định. Control xáo còn nhỉnh hơn ở một số metric. Family-only có AP 0,0601–0,2101 và AUROC khoảng 0,4883–0,5338, thể hiện sức phân biệt thấp trong readout này.

Ba family thuộc protein đã có trong baseline tạo các cột hiện diện trùng thông tin; thêm cột có thể thay đổi tác động của regularization. Vì thế một dao động AP rất nhỏ chưa tách được lợi ích sinh học khỏi tác động biểu diễn/penalty. Control xáo cũng chỉ có một phép xáo cố định, không phải phân bố kiểm định. Không dùng ba fold như ba quan sát độc lập để chạy t-test.

## Điểm đã làm rõ và hướng tiếp theo

Kết quả mở rộng giúp xác định cụ thể phần annotation hiện có quá hẹp để kỳ vọng cải thiện lớn bằng cách nối thêm vài gene AMR. Đây là chẩn đoán giới hạn đầu vào, không phủ nhận giá trị của AMR determinants nói chung. Readout gene chưa map trước đó vẫn có tín hiệu; ưu tiên kế tiếp là khôi phục sequence cho thêm cluster từ nguồn pangenome đáng tin cậy và gọi AMR trên từng assembly trước khi thay graph chính.

Song song về phương pháp, đối chứng riêng loss cân bằng lớp cho GCN AMP được chốt trước trong [kế hoạch](../loss_pilot/AMP_posweight_seed42/PLAN.md), giữ nguyên cách chọn checkpoint. Kết quả của đối chứng đó được báo riêng để tránh trộn cải tiến đầu vào với thay đổi training.

Đã kiểm tra lại **3.183 cặp sequence, 59 chú giải cluster, 54 khối OR family và 20 trường hợp metrics** từ 16.320 prediction instances. Không có dự đoán validation/test gốc trong readout; hash nguồn và kết quả cũ giữ nguyên. Chi tiết ở `independent_verification.json`, `annotation_validation.json`, `validation.json`. Kế hoạch đóng băng ở `PLAN.md`; mọi hit và trường hợp không xác nhận vẫn được lưu.
'''
    (OUT / 'SUMMARY_VI.md').write_text(text)


def pilot_report():
    if not (PILOT / 'independent_verification.json').exists():
        return False
    assert json.loads((PILOT / 'independent_verification.json').read_text())['status']=='passed'
    result = json.loads((PILOT / 'metrics.json').read_text())
    config = json.loads((PILOT / 'config.json').read_text())
    frame = pd.read_csv(PILOT / 'comparison.csv')
    native = frame[(frame.variant=='native_seed42') & (frame.split=='val')].iloc[0]
    weighted = frame[(frame.variant=='weighted_seed42') & (frame.split=='val')].iloc[0]
    native_train = frame[(frame.variant=='native_seed42') & (frame.split=='train')].iloc[0]
    weighted_train = frame[(frame.variant=='weighted_seed42') & (frame.split=='train')].iloc[0]
    direction = 'tăng' if weighted.f1 > native.f1 else ('giảm' if weighted.f1 < native.f1 else 'không đổi')
    bce = 'thấp hơn' if weighted.eval_bce < native.eval_bce else 'cao hơn'
    text = f'''# Đối chứng GCN AMP với trọng số lớp

Ngày 07/11/2026. Đã chạy đủ **200 epoch**, model seed42, trên graph GR1 gốc. Tại checkpoint chọn theo validation BCE không trọng số, **F1 validation {direction}: {native.f1:.4f} → {weighted.f1:.4f}**, recall **{native.recall:.4f} → {weighted.recall:.4f}**. Đây là một pilot AMP trên cùng cohort đã xem trước; chưa phải bằng chứng trên test hoặc dữ liệu ngoài.

Precision validation đổi từ **{native.precision:.4f} → {weighted.precision:.4f}**, AP từ **{native.average_precision:.4f} → {weighted.average_precision:.4f}**. Ở ngưỡng0,5, số nhãn1 tìm đúng tăng từ **{int(native.tp)}/20 lên {int(weighted.tp)}/20**, đồng thời số nhãn0 báo nhầm tăng từ **{int(native.fp)} lên {int(weighted.fp)}**. F1/recall tốt hơn trong lượt này không có nghĩa mọi metric cùng cải thiện.

## Chỉ thay một thành phần

Giữ nguyên kiến trúc GCN 3→128→128, global mean pooling, head 128→64→1, ReLU/dropout0,3, graph và ba feature node `[degree, mean incident STRING score, protein length]`. Giữ scaler chỉ fit train, Adam lr0,001, batch32, model/dropout RNG42, minibatch-order RNG42, split816/117/234 và ngưỡng0,5.

Train có **139 nhãn1 và 677 nhãn0**. Thay training objective bằng `BCEWithLogitsLoss(pos_weight=677/139)`, trọng số **{config['pos_weight']:.6f}** chỉ suy từ train. Trọng số này nhân phần loss của nhãn1; không oversample hoặc thay nhãn. [Tài liệu PyTorch](https://docs.pytorch.org/docs/stable/generated/torch.nn.BCEWithLogitsLoss.html) giải thích cách dùng `pos_weight` để thay tradeoff precision/recall. Lợi ích trong dữ liệu này phải được xác định bằng thực nghiệm.

**Giữ nguyên tiêu chí chọn checkpoint: validation BCE không trọng số thấp nhất**, không chọn theo F1/recall hoặc trace. Vì vậy objective train có trọng số và criterion chọn model khác nhau một cách có chủ đích để đối chứng với bản gốc. Không so trực tiếp giá trị train weighted loss với train unweighted loss cũ.

## Kết quả từ checkpoint đã chọn

{table(frame,['variant','split','eval_bce','average_precision','auroc','precision','recall','f1','tp','fp','fn','tn'])}

Baseline là suy luận lại checkpoint AMP seed42 gốc, trên cùng train/validation. Checkpoint weighted được chọn tại epoch **{result['best_epoch']}**, có unweighted validation BCE **{weighted.eval_bce:.4f}**, {bce} baseline **{native.eval_bce:.4f}**. Validation có **117 mẫu, 20 nhãn1**, nên mỗi mẫu nhãn1 tương ứng 5 điểm phần trăm recall; các điểm số chỉ là mô tả một lượt.

Trên 816 mẫu train tại checkpoint đã chọn, số unit head hoạt động có trọng số đầu ra dương thay đổi từ **{int(native_train.active_positive_weight_units)}** ở bản gốc thành **{int(weighted_train.active_positive_weight_units)}** ở bản weighted. Đây là quan sát trực tiếp từ activation/weight trong lượt này; chưa chứng minh nó là nguyên nhân duy nhất của khác biệt metric, cũng không suy ra trạng thái unit trên mọi graph.

![Loss và kết quả validation của hai checkpoint](loss_control.png)

Không chỉnh ngưỡng, thử thêm seed/weight, chọn lại checkpoint hoặc đánh giá test sau khi thấy kết quả. Xác suất từ weighted loss chưa được coi là xác suất đã hiệu chỉnh; không khẳng định calibrated risk từ sigmoid. Khác biệt ở một thuốc và một seed chưa đủ kết luận cho bốn thuốc còn lại hoặc dòng Salmonella mới.

Về mặt lý thuyết, nếu mô hình tối ưu đúng weighted BCE ở từng đầu vào và xác suất thật là p, sigmoid tối ưu sẽ là q = w·p/(1−p+w·p). Với w=677/139, q=0,5 tương ứng p≈0,1703 trong mô hình lý tưởng. Đây là phép suy ra từ objective, không phải ước lượng calibration của checkpoint thực tế. Nó giải thích vì sao tăng recall có thể đi cùng giảm precision hoặc BCE không trọng số cao hơn; chưa đủ để tự động diễn giải sigmoid mới như xác suất kháng thực.

## Tái lập và kiểm tra

`config.json` ghi nguồn, hash, pos_weight và cấu hình; `history.csv` có đủ 200 epoch; `activation_trace.csv` ghi các mốc mô tả train/validation, không tham gia chọn model. `best.pt` giữ checkpoint đã chọn; `last.pt` lưu optimizer và RNG để tiếp tục chính xác từ mốc gần nhất. `predictions_train_val.csv` chỉ chứa hai split được phép.

Đã replay cả hai checkpoint trên train/validation, tính lại confusion matrix, F1/recall/precision, AP, AUROC và BCE; kiểm tra argmin validation loss, scaler, weight lấy từ train, trạng thái resume và hash nguồn. **Không tạo prediction test cho pilot**, checkpoint/kết quả chính giữ nguyên. Chi tiết ở `independent_verification.json` và [kế hoạch chốt trước](PLAN.md).
'''
    (PILOT / 'SUMMARY_VI.md').write_text(text)
    plot_pilot(frame,result)
    combined = f'''# Nghiên cứu tiếp theo — 07/11/2026

Đợt này đã hoàn tất hai việc: kiểm tra AMR trên toàn bộ protein đại diện đang có và chạy một đối chứng GCN AMP đủ 200 epoch.

1. **Đầu vào:** 3.183 trình tự/2.352 cluster được đối chiếu với catalog cố định. Có 9 cluster AMR thuộc 8 family; 5 family chưa được graph gốc giữ lại chỉ được ghi nhận ở 15/1.167 genome. Nối family vào readout hiện diện protein chưa tăng F1/recall ở cả 5 thuốc; AP thay đổi −0,00040 đến +0,00170. Chưa có cơ sở coi đây là cải tiến hiệu năng. Còn 15.773 cột gene chưa có sequence query, nên annotation AMR chưa đầy đủ. [Báo cáo và bảng kết quả](full_catalog_20261107/SUMMARY_VI.md).

2. **GCN AMP:** chỉ đổi training loss sang pos_weight=677/139, giữ cách chọn checkpoint theo unweighted validation BCE. F1 validation {direction} **{native.f1:.4f} → {weighted.f1:.4f}**; recall **{native.recall:.4f} → {weighted.recall:.4f}**; precision **{native.precision:.4f} → {weighted.precision:.4f}**; AP **{native.average_precision:.4f} → {weighted.average_precision:.4f}**; BCE **{native.eval_bce:.4f} → {weighted.eval_bce:.4f}**. Checkpoint weighted ở epoch {result['best_epoch']}. Nhận đúng nhãn1 tăng {int(native.tp)}/20 → {int(weighted.tp)}/20, báo nhầm nhãn0 tăng {int(native.fp)} → {int(weighted.fp)}. Đây là kết quả trên 117 mẫu validation, không phải điểm test. [Báo cáo đối chứng GCN](loss_pilot/AMP_posweight_seed42/SUMMARY_VI.md).

Các kiểm tra sequence/family/OOF, replay checkpoint và tính lại metric đã hoàn tất. Kết quả cũ giữ nguyên. Chưa đủ để kết luận hơn mô hình bài báo gốc, cải thiện cả năm thuốc hoặc tổng quát hóa ngoài cohort.

Hướng tiếp theo cần được chốt thành đối chứng riêng: mở rộng sequence/annotation theo từng isolate; bổ sung thông tin gene identity hoặc trình tự mà ba feature hiện tại chưa thể hiện; đánh giá bằng split theo dòng vi khuẩn hoặc cohort ngoài. Nếu nghiên cứu tiếp loss cân bằng lớp, cần xét đồng thời precision, recall, AP và chất lượng xác suất, thay vì chỉ nhìn accuracy hoặc chọn ngưỡng sau khi xem test.
'''
    (ROOT / 'results/gr1_gcn/RESEARCH_UPDATE_20261107.md').write_text(combined)
    return True


def plot_pilot(frame,result):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    old = pd.read_csv(ROOT / 'results/gr1_gcn/classification_AMP_history.csv')
    new = pd.read_csv(PILOT / 'history.csv')
    val = frame[frame.split=='val'].set_index('variant')
    fig,axes = plt.subplots(1,2,figsize=(11,4.2))
    axes[0].plot(old.epoch,old.val_loss,label='Original unweighted training',color='#566573',lw=1.4)
    axes[0].plot(new.epoch,new.val_unweighted_loss,label='Positive-weighted training',color='#1b8093',lw=1.4)
    axes[0].scatter([result['best_epoch']],[result['best_val_loss']],color='#1b8093',zorder=4,label='Weighted selected checkpoint')
    axes[0].set(xlabel='Epoch',ylabel='Unweighted validation BCE',title='Same checkpoint criterion')
    axes[0].legend(frameon=False,fontsize=8)
    cols=['precision','recall','f1','average_precision']
    x=np.arange(len(cols)); w=.36
    axes[1].bar(x-w/2,val.loc['native_seed42',cols].astype(float),w,label='Original',color='#566573')
    axes[1].bar(x+w/2,val.loc['weighted_seed42',cols].astype(float),w,label='Positive-weighted',color='#1b8093')
    axes[1].set(xticks=x,xticklabels=['Precision','Recall','F1','AP'],ylim=(0,1.05),title='Selected checkpoints | validation only')
    axes[1].legend(frameon=False,fontsize=8)
    for ax in axes:
        ax.spines[['top','right']].set_visible(False)
    fig.suptitle('AMP loss pilot | fixed seed 42 | n=117 validation, 20 positive')
    fig.tight_layout()
    fig.savefig(PILOT / 'loss_control.png',dpi=180,facecolor='white')
    fig.savefig(PILOT / 'loss_control.pdf',facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    catalog_report()
    completed = pilot_report()
    if completed:
        for directory in [OUT,PILOT]:
            files = {p.name:sha256(p) for p in directory.iterdir()
                     if p.is_file() and p.name not in ['run.lock','final_manifest.json']}
            manifest = dict(status='complete',report_writer_sha256=sha256(__file__),output_sha256=files)
            (directory / 'final_manifest.json').write_text(json.dumps(manifest,indent=2))
    print(json.dumps(dict(catalog_report=str(OUT / 'SUMMARY_VI.md'),loss_report_complete=completed)))
