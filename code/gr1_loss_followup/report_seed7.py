"""Compare both pre-existing AMP model seeds, with the same three decision rules."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from write_report import table,selected_table

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/gr1_gcn/loss_seed_recheck_20261107'
OLD=ROOT/'results/gr1_gcn/loss_followup_20261107'
PILOT=ROOT/'results/gr1_gcn/loss_pilot/AMP_posweight_seed7'
RULES=['native_050','native_train_prior','weighted_050']


def run():
    for p in [OUT/'AMP/independent_verification.json',PILOT/'independent_verification.json']:
        assert json.loads(p.read_text())['status']=='passed'
    old=pd.read_csv(OLD/'AMP/metrics.csv').assign(model_seed=42)
    new=pd.read_csv(OUT/'AMP/metrics.csv').assign(model_seed=7)
    metrics=pd.concat([old,new],ignore_index=True)
    metrics.to_csv(OUT/'metrics_by_seed.csv',index=False)
    model=json.loads((PILOT/'metrics.json').read_text())
    comparison=pd.read_csv(PILOT/'comparison.csv')
    rows=new[new.split=='val'].set_index('rule')
    native,prior,weighted=[rows.loc[r] for r in RULES]
    oldrows=old[old.split=='val'].set_index('rule')
    direction='tăng' if weighted.f1>native.f1 else ('giảm' if weighted.f1<native.f1 else 'không đổi')
    previous_delta=oldrows.loc['weighted_050','f1']-oldrows.loc['native_050','f1']
    current_delta=weighted.f1-native.f1
    if previous_delta>0 and current_delta>0:
        outcome='Dấu tăng F1 tại ngưỡng 0,5 lặp lại ở hai seed đã có, nhưng hai seed và một validation chưa đủ để kết luận ổn định.'
    else:
        outcome='Gain F1 tại ngưỡng 0,5 của seed42 chưa lặp lại đầy đủ ở seed7; cần giữ kết quả âm khi đánh giá độ nhạy với khởi tạo.'
    summary=metrics[metrics.split=='val'].copy()
    summary=summary[['model_seed','rule','threshold','precision','recall','f1','average_precision','auroc','bce_from_probabilities','tp','fp','fn']]
    notes=f'''# AMP: kiểm tra lại loss cân bằng lớp ở model seed 7

Ngày 07/11/2026. Đã hoàn tất thêm **một model weighted AMP seed7,200 epoch**, so cặp với model unweighted seed7 có sẵn. F1 validation tại0,5 **{direction}: {native.f1:.4f}→{weighted.f1:.4f}**. Native seed7 chỉ đổi ngưỡng theo train đạt F1 **{prior.f1:.4f}**. {outcome}

## Cặp đối chứng và cấu hình

Trong cặp seed7 giữ model/dropout RNG7, minibatch-order RNG42, cùng graph/ba feature node, scaler AMP train, GR1 GCN, ReLU/dropout0,3, Adam lr0,001, batch32, 200 epoch, split816/117/234. **Chỉ thay objective train từ BCE sang BCE có pos_weight=677/139**, vẫn chọn checkpoint bằng **unweighted validation BCE thấp nhất**. Không chọn theo F1/trace, không thay threshold sau khi thấy điểm và không retrain baseline.

Seed7 được chọn vì đây là baseline AMP khác42 duy nhất đã có đủ200 epoch; đã biết baseline đó F1 validation bằng0. Vì vậy đây là kiểm tra cặp có sẵn sau quan sát, không phải một mẫu seed ngẫu nhiên hoặc kiểm chứng độc lập được chọn mà chưa biết kết quả. So giữa seed42 và seed7 thay cả initialization lẫn chuỗi dropout; chưa tách riêng hai yếu tố.

## Cả hai seed, cùng ba quy tắc

{table(summary)}

Mỗi seed dùng native0,5; native ở prevalence train **139/816=0,170343**; weighted0,5. Không dò threshold bằng validation/test. Native hạ ngưỡng giữ nguyên probability, AP/AUROC/BCE; chỉ đổi predicted label. Các bảng dùng cùng117 mẫu validation với20 nhãn1. Mỗi nhãn1 tương ứng5 điểm phần trăm recall; các hàng là rule/model khác nhau trên cùng mẫu, không phải các cohort độc lập.

Chênh F1 weighted−native ở0,5: seed42 **{previous_delta:+.4f}**, seed7 **{current_delta:+.4f}**. Nếu so với native đã hạ threshold theo train, chênh F1 còn **{oldrows.loc['weighted_050','f1']-oldrows.loc['native_train_prior','f1']:+.4f}** ở seed42 và **{weighted.f1-prior.f1:+.4f}** ở seed7. Cần xem đồng thời precision/recall và AP trong bảng, không quy toàn bộ chênh F1 cho cải thiện ranking hoặc biểu diễn.

Ở seed7, weighted **không vượt baseline hạ ngưỡng về F1**:0,6471 so với0,7059. Dấu tăng F1 so với native0,5 vẫn có, nhưng ưu thế so với đối chứng ngưỡng đơn giản chưa lặp lại. Weighted có ít báo nhầm hơn, đồng thời bỏ sót nhiều nhãn1 hơn; chưa đủ cơ sở chọn loss mới làm mặc định hoặc chọn seed42 vì có điểm đẹp hơn.

![Hai model seed và ba quy tắc quyết định](seed_threshold_control.png)

## Riêng checkpoint seed7 mới

Checkpoint weighted được chọn tại epoch **{model['best_epoch']}**, unweighted validation BCE **{weighted.bce_from_probabilities:.4f}** so với native seed7 **{native.bce_from_probabilities:.4f}**. Weighted nhận đúng **{int(weighted.tp)}/20** nhãn1, báo nhầm **{int(weighted.fp)}** nhãn0. Native ở0,5 nhận đúng **{int(native.tp)}/20**, báo nhầm **{int(native.fp)}**; native ở ngưỡng theo train nhận đúng **{int(prior.tp)}/20**, báo nhầm **{int(prior.fp)}**. Các xác suất weighted chưa được coi là calibrated posterior.

![Validation BCE của cặp AMP seed7](seed7_loss_control.png)

Train và validation từ hai checkpoint seed7:

{table(comparison[['variant','split','eval_bce','average_precision','auroc','precision','recall','f1','tp','fp','fn','tn']])}

## Phạm vi và hướng tiếp theo

Giữ toàn bộ kết quả của cả hai seed, không chọn best seed để thay mô hình chính. Không chạy t-test từ hai seed, không gán CI xác nhận từ validation đã được dùng chọn checkpoint. Chưa đánh giá test, chưa kiểm tra split theo dòng hoặc cohort ngoài. Kết quả hiện chỉ cho biết cách hai khởi tạo đã có phản ứng với loss và quy tắc quyết định.

Bước tiếp theo cần mở rộng tập seed/split theo một kế hoạch cố định và giữ ngưỡng/cách chọn checkpoint trước đánh giá. Khi nghiên cứu thêm đầu vào, cần so với baseline hiện diện protein và chú giải gene đầy đủ hơn; cả hai lượt ở đây vẫn dùng ba feature `[degree, mean incident STRING score, protein length]`.

[Xu và cộng sự (ICLR2019)](https://arxiv.org/abs/1810.00826) phân tích giới hạn phân biệt của các GNN gồm GCN. Từ kết quả readout hiện diện protein và bộ ba feature đang dùng, giả thuyết tiếp theo của dự án là thử thêm thông tin identity protein trong một ablation riêng, đối chứng với bản không thêm identity và baseline hiện diện protein. Đây là **đề xuất chưa chạy**, không phải bằng chứng giới hạn đó đang gây lỗi trong cohort này. Graph/topology vẫn có thể chứa thông tin identity gián tiếp; chưa có embedding ID hoặc trình tự tường minh trong model hiện tại.

## Tái lập và kiểm chứng

Kế hoạch model ở [PLAN của pilot seed7](../loss_pilot/AMP_posweight_seed7/PLAN.md), kế hoạch phân tích ở [PLAN.md](PLAN.md). `metrics_by_seed.csv` có12 trường hợp (2 seed×2 split×3 rule); mỗi seed áp rule lên cùng933 mẫu train/validation. `AMP/` giữ prediction, disagreements, source hash và kiểm tra độc lập. Model mới và trạng thái resume ở [thư mục checkpoint](../loss_pilot/AMP_posweight_seed7/).

Đã replay native/weighted seed7 trên train/validation, tính lại metric và kiểm tra đủ200 epoch, argmin validation loss, optimizer/RNG, weight/scaler train và nguồn. Không có prediction test mới. `final_verification.json` và `final_manifest.json` ghi kiểm chứng nguồn/kết quả cũ cùng hash tài sản mới.

[Đợt AUG và đối chứng ngưỡng trước](../loss_followup_20261107/SUMMARY_VI.md) được giữ nguyên. Giải thích lý thuyết về weighted BCE và threshold cũng nằm trong báo cáo đó; đợt này lặp cùng quy tắc, không thêm calibration hoặc tìm threshold mới.
'''
    for a,b in [('seed7,200','seed7, 200'),('tại0,5','tại 0,5'),('RNG7','RNG 7'),('RNG42','RNG 42'),('batch32','batch 32'),('split816','split 816'),('đủ200','đủ 200'),('bằng0','bằng 0'),('native0,5','native 0,5'),('weighted0,5','weighted 0,5'),('cùng117','cùng 117'),('với20','với 20'),('ứng5','ứng 5'),('cùng933','cùng 933'),('có12','có 12')]:notes=notes.replace(a,b)
    (OUT/'SUMMARY_VI.md').write_text(notes)
    (PILOT/'SUMMARY_VI.md').write_text(f'''# AMP weighted seed7 — 07/11/2026

Đã chạy đủ 200 epoch, model/dropout seed7 và minibatch-order seed42. Chỉ đổi training loss thành BCE với pos_weight=677/139 so với baseline AMP seed7 có sẵn. Chọn checkpoint bằng unweighted validation BCE thấp nhất, tại epoch {model['best_epoch']}.

F1 validation native seed7 {native.f1:.4f}→weighted {weighted.f1:.4f}; recall {native.recall:.4f}→{weighted.recall:.4f}; precision {native.precision:.4f}→{weighted.precision:.4f}. Native hạ ngưỡng theo train đạt F1 {prior.f1:.4f}. Đây là cùng 117 mẫu validation với 20 nhãn1; chưa đánh giá test hoặc chọn best seed làm kết quả chính.

{table(comparison[['variant','split','eval_bce','average_precision','auroc','precision','recall','f1','tp','fp','fn','tn']])}

[Báo cáo đầy đủ hai seed, ba quy tắc và biểu đồ](../../loss_seed_recheck_20261107/SUMMARY_VI.md). [Kế hoạch chốt trước](PLAN.md). Config/source hash, history, best/last, optimizer/RNG, prediction train/validation và kiểm chứng replay được lưu trong thư mục này.
''')
    plot(metrics,model)
    print(OUT/'SUMMARY_VI.md')


def plot(metrics,model):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    colors=['#657582','#d08a3d','#188499']
    fig,axes=plt.subplots(1,2,figsize=(12,4.5),sharey=True)
    cols=['precision','recall','f1','average_precision']
    x=np.arange(4);w=.25
    for seed,ax in zip([42,7],axes):
        rows=metrics[(metrics.model_seed==seed)&(metrics.split=='val')].set_index('rule')
        for k,r in enumerate(RULES):ax.bar(x+(k-1)*w,rows.loc[r,cols].astype(float),w,color=colors[k],
                                         label=['Native @ 0.5','Native @ train prior','Weighted @ 0.5'][k])
        ax.set(title=f'AMP | model seed {seed}',xticks=x,xticklabels=['Precision','Recall','F1','AP'],ylim=(0,1.05))
        ax.spines[['top','right']].set_visible(False)
    h,l=axes[0].get_legend_handles_labels()
    fig.legend(h,l,ncol=3,loc='lower center',bbox_to_anchor=(.5,.005),frameon=False)
    fig.suptitle('Two available seeds | same 117 validation samples, 20 positive | no test')
    fig.tight_layout(rect=(0,.08,1,.95))
    fig.savefig(OUT/'seed_threshold_control.png',dpi=180,facecolor='white')
    fig.savefig(OUT/'seed_threshold_control.pdf',facecolor='white')
    plt.close(fig)
    native=pd.read_csv(ROOT/'results/gr1_gcn/seed_pilot/AMP_seed7/history.csv')
    weighted=pd.read_csv(PILOT/'history.csv')
    fig,ax=plt.subplots(figsize=(9,4))
    ax.plot(native.epoch,native.val_loss,color=colors[0],label='Native seed7')
    ax.plot(weighted.epoch,weighted.val_unweighted_loss,color=colors[2],label='Weighted seed7')
    ax.scatter([model['best_epoch']],[model['best_val_loss']],color=colors[2],label='Weighted selected checkpoint',zorder=4)
    ax.set(title='AMP seed7 | same checkpoint criterion',xlabel='Epoch',ylabel='Unweighted validation BCE')
    ax.spines[['top','right']].set_visible(False);ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(OUT/'seed7_loss_control.png',dpi=180,facecolor='white')
    fig.savefig(OUT/'seed7_loss_control.pdf',facecolor='white')
    plt.close(fig)


if __name__=='__main__':run()
