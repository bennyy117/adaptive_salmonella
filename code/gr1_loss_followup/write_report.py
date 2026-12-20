"""Human-readable follow-up reports; metrics come only from verified saved outputs."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/gr1_gcn/loss_followup_20261107'
PILOT=ROOT/'results/gr1_gcn/loss_pilot/AUG_posweight_seed42'
RULES=['native_050','native_train_prior','weighted_050']
NAMES={'native_050':'Gốc, ngưỡng 0,5','native_train_prior':'Gốc, ngưỡng theo train','weighted_050':'Weighted, ngưỡng 0,5'}


def sha256(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()


def table(frame):
    def cell(x):return f'{x:.4f}' if isinstance(x,(float,np.floating)) else str(x)
    columns=list(frame.columns)
    return '\n'.join(['| '+' | '.join(columns)+' |','| '+' | '.join(['---']*len(columns))+' |']+
                     ['| '+' | '.join(cell(row[c]) for c in columns)+' |' for _,row in frame.iterrows()])


def selected_table(frame,split='val'):
    a=frame[frame.split==split].set_index('rule').loc[RULES].reset_index()
    a['rule']=a.rule.map(NAMES)
    return a[['rule','threshold','precision','recall','f1','average_precision','auroc','bce_from_probabilities','tp','fp','fn']]


def load_verified(drug):
    dest=OUT/drug
    proof=json.loads((dest/'independent_verification.json').read_text())
    assert proof['status']=='passed' and proof['test_prediction_instances']==0
    return pd.read_csv(dest/'metrics.csv')


def paired_changes(drug):
    prediction=pd.read_csv(OUT/drug/'predictions.csv.gz')
    rows=[]
    for split,part in prediction.groupby('split'):
        wide=part.pivot(index='genome_id',columns='rule',values='prediction')
        y=part.drop_duplicates('genome_id').set_index('genome_id').loc[wide.index,'y'].to_numpy()
        weighted=wide.weighted_050.to_numpy(dtype=bool)
        for reference in ['native_050','native_train_prior']:
            native=wide[reference].to_numpy(dtype=bool)
            rows.append(dict(drug=drug,split=split,reference=reference,
                             n_disagreement=int((native!=weighted).sum()),
                             resistant_lost=int(((y==1)&native&~weighted).sum()),
                             resistant_gained=int(((y==1)&~native&weighted).sum()),
                             false_positive_removed=int(((y==0)&native&~weighted).sum()),
                             false_positive_added=int(((y==0)&~native&weighted).sum())))
    result=pd.DataFrame(rows)
    result.to_csv(OUT/drug/'decision_changes.csv',index=False)
    return result


def amp_report(amp):
    a=amp[amp.split=='val'].set_index('rule')
    baseline,prior,weighted=[a.loc[k] for k in RULES]
    changes=paired_changes('AMP')
    change=changes[(changes.split=='val')&(changes.reference=='native_train_prior')].iloc[0]
    text=f'''# Đối chứng ngưỡng AMP sau pilot weighted

Ngày 07/11/2026. **Chỉ đổi ngưỡng của checkpoint gốc đã đạt F1 validation {prior.f1:.4f}, gần bản weighted {weighted.f1:.4f}.** Vì vậy, kết quả F1 tăng ở ngưỡng 0,5 của pilot trước chưa đủ để quy toàn bộ lợi ích cho khả năng biểu diễn hoặc ranking tốt hơn.

{table(selected_table(amp))}

Ngưỡng mới cố định ở **139/816={prior.threshold:.6f}**, chỉ lấy tỷ lệ nhãn1 của train; không dò ngưỡng bằng validation. Validation gồm 117 mẫu,20 nhãn1. Checkpoint và xác suất native giữ nguyên; chỉ thay quyết định `p>=threshold`. AP/AUROC/BCE của hai quy tắc native vì vậy giống nhau.

Native ở ngưỡng theo train tìm đúng **{int(prior.tp)}/20** và báo nhầm **{int(prior.fp)}** mẫu nhãn0. Weighted ở 0,5 tìm đúng **{int(weighted.tp)}/20**, báo nhầm **{int(weighted.fp)}**. Hai cách có tradeoff khác nhau: weighted có precision cao hơn, native hạ ngưỡng có recall cao hơn trong lượt này. Không coi một cách luôn tốt hơn cho mọi mục tiêu hoặc mọi dữ liệu.

So từng mẫu giữa native theo train và weighted: có {int(change.n_disagreement)} quyết định bất đồng. Weighted bỏ sót thêm {int(change.resistant_lost)} mẫu nhãn1 mà native gọi đúng, tìm thêm {int(change.resistant_gained)} mẫu nhãn1 mà native bỏ sót; loại {int(change.false_positive_removed)} báo nhầm nhãn0 và thêm {int(change.false_positive_added)} báo nhầm mới. Đây là đếm trên cùng 117 mẫu, không phải các cohort khác nhau. Chi tiết ở `decision_changes.csv` và `disagreements.csv`.

Đối chứng này được chốt **sau khi đã biết kết quả AMP weighted**, nên là phân tích khám phá. Không tune threshold trên validation, nhưng cohort/validation đã được xem nhiều lần và đã dùng chọn checkpoint. Chưa đánh giá test hoặc dữ liệu ngoài. Chi tiết cấu hình, source hash, mọi prediction và kiểm tra độc lập ở cùng thư mục; kế hoạch ở [PLAN.md](../PLAN.md).
'''
    (OUT/'AMP/SUMMARY_VI.md').write_text(text)


def full_report(amp,aug):
    assert json.loads((PILOT/'independent_verification.json').read_text())['status']=='passed'
    model=json.loads((PILOT/'metrics.json').read_text())
    scores=pd.read_csv(PILOT/'comparison.csv')
    val=scores[scores.split=='val'].set_index('variant')
    native,weighted=val.loc['native_seed42'],val.loc['weighted_seed42']
    direction='tăng' if weighted.f1>native.f1 else ('giảm' if weighted.f1<native.f1 else 'không đổi')
    lossdirection='giảm' if weighted.eval_bce<native.eval_bce else ('tăng' if weighted.eval_bce>native.eval_bce else 'không đổi')
    augtext=f'''# GCN AUG với positive-weighted BCE

Ngày 07/11/2026. Đã chạy đủ **200 epoch**, model seed42. AUG là thuốc tiếp theo trong danh sách cố định sau AMP, không chọn từ kết quả mới. Tại checkpoint chọn bằng unweighted validation BCE, F1 validation **{direction}: {native.f1:.4f}→{weighted.f1:.4f}**, recall **{native.recall:.4f}→{weighted.recall:.4f}**, precision **{native.precision:.4f}→{weighted.precision:.4f}**.

## Cấu hình giữ cố định

Graph, ba feature `[degree, mean incident STRING score, protein length]`, GR1 GCN 3→128→128, global mean pooling, head 128→64→1, ReLU/dropout0,3, Adam lr0,001, batch 32, model/dropout seed 42, minibatch-order seed 42 và split 816/117/234 giữ như gốc. Scaler chỉ fit train AUG. Chỉ thay training loss bằng `BCEWithLogitsLoss(pos_weight=719/97)` với weight **{model['pos_weight']:.6f}**. Số719/97 lấy từ train gốc, không oversample hoặc sửa nhãn.

Chọn checkpoint bằng **unweighted validation BCE thấp nhất**, giữ đúng baseline và pilot AMP; không chọn theo F1, recall hoặc trace. Checkpoint weighted ở epoch **{model['best_epoch']}**. BCE validation {lossdirection} **{native.eval_bce:.4f}→{weighted.eval_bce:.4f}**; AP **{native.average_precision:.4f}→{weighted.average_precision:.4f}**; AUROC **{native.auroc:.4f}→{weighted.auroc:.4f}**. Các metric cần được xem cùng nhau.

## Train và validation từ checkpoint đã chọn

{table(scores[['variant','split','eval_bce','average_precision','auroc','precision','recall','f1','tp','fp','fn','tn']])}

Validation chỉ có **117 mẫu,14 nhãn1**: nhận đúng {int(native.tp)}/14→{int(weighted.tp)}/14, báo nhầm nhãn0 {int(native.fp)}→{int(weighted.fp)}. Mỗi mẫu nhãn1 tương ứng khoảng7,14 điểm phần trăm recall. Các thay đổi là mô tả một thuốc/một seed trên split đã dùng chọn checkpoint, không phải kiểm chứng độc lập.

![Loss validation AUG, giữ cùng tiêu chí checkpoint](loss_control.png)

## Đối chứng ngưỡng và giới hạn

Đối chứng ngưỡng theo train được báo riêng, giúp tránh gán mọi tăng F1 cho huấn luyện lại. Đọc [so sánh ba quy tắc trên AMP/AUG](../../loss_followup_20261107/SUMMARY_VI.md). Quy tắc ngưỡng mới chưa được chọn làm mặc định hoặc thay kết quả chính.

Không đánh giá test, thử thêm weight/seed hoặc đổi checkpoint sau khi thấy F1. Sigmoid weighted chưa được coi là xác suất đã hiệu chỉnh. Hai thuốc với cùng một seed chưa chứng minh hiệu quả ổn định trên toàn bộ năm thuốc hoặc dòng vi khuẩn mới. Cần đối chứng trên nhiều seed/split và dữ liệu tách biệt trước kết luận tổng quát.

Đã replay native/weighted trên train/validation, tính lại metric, kiểm tra đủ 200 epoch, argmin validation BCE, scaler train, pos_weight và trạng thái optimizer/RNG. Dự đoán test mới bằng 0; hash nguồn giữ nguyên. Mọi output ở cùng thư mục; [kế hoạch chốt trước](PLAN.md), `validation.json`, `independent_verification.json` và `final_manifest.json` ghi bằng chứng.
'''
    (PILOT/'SUMMARY_VI.md').write_text(augtext)
    combined=pd.concat([amp,aug],ignore_index=True)
    combined.to_csv(OUT/'metrics.csv',index=False)
    changes=pd.concat([paired_changes('AMP'),paired_changes('AUG')],ignore_index=True)
    changes.to_csv(OUT/'decision_changes.csv',index=False)
    a=amp[amp.split=='val'].set_index('rule')
    b=aug[aug.split=='val'].set_index('rule')
    amp_prior=a.loc['native_train_prior']; aug_prior=b.loc['native_train_prior']
    aug_weight=b.loc['weighted_050']
    contrast='cao hơn' if aug_weight.f1>aug_prior.f1 else ('thấp hơn' if aug_weight.f1<aug_prior.f1 else 'bằng')
    text=f'''# Nghiên cứu tiếp: loss cân bằng lớp và ngưỡng quyết định

Ngày 07/11/2026. Đợt này đã hoàn thành **một GCN AUG mới, 200 epoch**, và đối chứng ngưỡng trên cả AMP/AUG. Kết quả quan trọng là cần so với việc đổi ngưỡng mô hình gốc trước khi kết luận tăng F1 do học được biểu diễn tốt hơn.

## AMP: hạ ngưỡng cũng tăng F1 rõ rệt

{table(selected_table(amp))}

Ở AMP, native hạ ngưỡng xuống139/816 đã đạt F1 **{amp_prior.f1:.4f}**, so với **{a.loc['native_050'].f1:.4f}** khi giữ 0,5 và **{a.loc['weighted_050'].f1:.4f}** ở weighted. Hạ ngưỡng có recall **{amp_prior.recall:.4f}** nhưng precision **{amp_prior.precision:.4f}**; weighted có recall **{a.loc['weighted_050'].recall:.4f}**, precision **{a.loc['weighted_050'].precision:.4f}**. Không suy ra phần trăm tác động nhân quả của loss từ những chênh lệch này.

## AUG: đối chứng trên thuốc tiếp theo

{table(selected_table(aug))}

GCN weighted chọn epoch **{model['best_epoch']}** theo validation BCE thấp nhất. So native ở 0,5, F1 {direction} **{native.f1:.4f}→{weighted.f1:.4f}**. So native ở ngưỡng97/816, F1 weighted **{contrast}** (**{aug_weight.f1:.4f}** so với **{aug_prior.f1:.4f}**). Xem đồng thời precision, recall, AP/AUROC và BCE trong bảng; cải thiện ở một metric không bảo đảm tốt hơn ở mọi mục tiêu.

So từng mẫu weighted với native ở ngưỡng theo train:

{table(changes[(changes.split=='val')&(changes.reference=='native_train_prior')].drop(columns=['split','reference']))}

Các cột `resistant_lost/gained` là số nhãn1 weighted bỏ sót thêm/tìm thêm; `false_positive_removed/added` là số báo nhầm nhãn0 được loại/thêm khi đổi từ native theo train sang weighted. Đếm bất đồng trên cùng mẫu giúp thấy rõ tradeoff, không chỉ so hai F1.

![Ba quy tắc quyết định trên validation AMP và AUG](threshold_control.png)

## Cách chốt đối chứng

Ba quy tắc cố định: native 0,5; native ở tỷ lệ nhãn1 train; weighted 0,5. Không dò threshold bằng validation/test. AMP dùng139/816, AUG97/816. Rule theo train chỉ đổi predicted label; probability/ranking/BCE của native giữ nguyên. Các mốc train được tính từ nhãn gốc, không dùng kết quả validation để fit.

Lý do chọn ngưỡng train-prior là quan hệ lý thuyết của positive-weighted BCE: nếu tối ưu đúng tại từng đầu vào, q=w·p/(1−p+w·p); q≥0,5 tương ứng p≥1/(1+w). Với w=n0/n1, mốc này bằng prevalence train. Đây là phép suy ra từ objective trong [tài liệu PyTorch](https://docs.pytorch.org/docs/stable/generated/torch.nn.BCEWithLogitsLoss.html), không phải bằng chứng hai GCN thực tế tương đương hoặc xác suất đã calibrated.

Ngưỡng theo train là **mốc đối chứng đã cố định, không phải ngưỡng tối ưu F1**. [Lipton, Elkan và Narayanaswamy (2014)](https://arxiv.org/abs/1402.1892) phân tích quan hệ giữa threshold và F1; kết quả threshold bằng nửa F1 tối ưu chỉ áp dụng trong trường hợp xác suất có điều kiện được hiệu chỉnh tốt. Chưa xác lập điều kiện đó cho hai GCN này nên không áp trực tiếp công thức hoặc dò ngưỡng mới từ validation.

[Guo và cộng sự (ICML2017)](https://proceedings.mlr.press/v70/guo17a.html) nghiên cứu calibration như một tính chất riêng của xác suất dự đoán và đánh giá các cách hiệu chỉnh, gồm temperature scaling. Từ đó, hướng nghiên cứu tiếp của dự án là đánh giá calibration bằng một quy trình tách biệt; chưa fit calibration trong đợt này và chưa suy ra sigmoid weighted là xác suất kháng đã được xác nhận.

AUG giữ graph/ba feature/kiến trúc/optimizer/split/seed của bản gốc; chỉ đổi loss train. Checkpoint vẫn chọn bằng unweighted validation BCE thấp nhất trong 200 epoch. Không chọn theo F1 hoặc ngưỡng mới. [Kế hoạch AUG](../loss_pilot/AUG_posweight_seed42/PLAN.md) và [kế hoạch đối chứng ngưỡng](PLAN.md) lưu phạm vi trước khi chạy phần tương ứng.

## Kết luận được phép rút ra

Đã bổ sung một baseline quyết định rất đơn giản, giúp phân biệt thay đổi tại ngưỡng 0,5 với thay đổi ranking/xác suất. Với AMP, F1 native sau hạ ngưỡng đã gần weighted; weighted có tradeoff precision/recall khác. Kết quả AUG ở trên là một quan sát bổ sung, chưa đủ xác nhận phương pháp hiệu quả ổn định cho cả năm thuốc.

So với native ở ngưỡng theo train, chênh F1 của weighted là **{a.loc['weighted_050'].f1-amp_prior.f1:+.4f}** ở AMP và **{aug_weight.f1-aug_prior.f1:+.4f}** ở AUG. Weighted có ít báo nhầm hơn nhưng recall thấp hơn quy tắc hạ ngưỡng trong cả hai lượt. **AP weighted trên validation đều giảm** ở AMP/AUG dù F1 tại0,5 tăng, nên chưa có bằng chứng cải thiện ranking đồng nhất. Các đối chứng này gợi ý phải xem riêng quyết định tại một ngưỡng, khả năng xếp hạng và chất lượng xác suất khi đánh giá cải tiến.

Đối chứng ngưỡng được chốt **sau khi biết AMP weighted**, cohort/validation đã được xem trước và dùng chọn checkpoint. Validation chỉ có 20 nhãn1 ở AMP, 14 ở AUG. Đây là phân tích khám phá; không gắn p-value hoặc khoảng tin cậy xác nhận độc lập. Chưa đánh giá test, chưa thay graph/feature/kết quả chính, chưa kiểm tra trên nhiều seed, split theo dòng hoặc cohort ngoài.

Bước tiếp theo hợp lý là đối chứng nhiều seed trên cùng quy tắc đã cố định, rồi đánh giá split theo dòng vi khuẩn/cohort ngoài. Khi nghiên cứu đầu vào, cần so với baseline hiện diện protein và cân nhắc thông tin identity/trình tự mà ba feature hiện tại chưa thể hiện. Không chọn seed, threshold hoặc model dựa trên test đã xem.

## Tệp và kiểm chứng

`metrics.csv` có 12 trường hợp (2 thuốc×2 split×3 quy tắc). Mỗi thư mục AMP/AUG giữ prediction, disagreement, config/source hash và kiểm tra độc lập. Có5.598 prediction instances từ việc áp ba quy tắc lên cùng các mẫu, không phải 5.598 genome mới. Lượt AUG đã replay 4 cặp checkpoint/split trên 1.866 prediction instances; không có dự đoán test mới.

Kết quả AMP và báo cáo đợt trước được giữ nguyên. [Báo cáo GCN AUG](../loss_pilot/AUG_posweight_seed42/SUMMARY_VI.md), [đối chứng AMP](AMP/SUMMARY_VI.md), [code/cách chạy](../../../code/gr1_loss_followup/README.md). `final_manifest.json` ghi hash kết quả và các nguồn cũ đã kiểm tra.
'''
    (OUT/'SUMMARY_VI.md').write_text(text)
    plot_controls(combined,model)


def plot_controls(metrics,model):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    colors=['#657582','#d08a3d','#188499']
    fig,axes=plt.subplots(1,2,figsize=(12,4.5),sharey=True)
    cols=['precision','recall','f1','average_precision']
    x=np.arange(4);width=.25
    for drug,ax in zip(['AMP','AUG'],axes):
        rows=metrics[(metrics.drug==drug)&(metrics.split=='val')].set_index('rule')
        for k,rule in enumerate(RULES):
            ax.bar(x+(k-1)*width,rows.loc[rule,cols].astype(float),width,color=colors[k],
                   label=['Native @ 0.5','Native @ train prior','Weighted @ 0.5'][k])
        ax.set(title=f'{drug} | {int(rows.iloc[0].n_positive)} positive / 117 validation',
               xticks=x,xticklabels=['Precision','Recall','F1','AP'],ylim=(0,1.05))
        ax.spines[['top','right']].set_visible(False)
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,ncol=3,loc='lower center',frameon=False,bbox_to_anchor=(.5,.005))
    fig.suptitle('Fixed threshold controls | saved probabilities | no test evaluation')
    fig.tight_layout(rect=(0,.08,1,.95))
    fig.savefig(OUT/'threshold_control.png',dpi=180,facecolor='white')
    fig.savefig(OUT/'threshold_control.pdf',facecolor='white')
    plt.close(fig)
    old=pd.read_csv(ROOT/'results/gr1_gcn/classification_AUG_history.csv')
    new=pd.read_csv(PILOT/'history.csv')
    fig,ax=plt.subplots(figsize=(9,4))
    ax.plot(old.epoch,old.val_loss,color=colors[0],label='Native training')
    ax.plot(new.epoch,new.val_unweighted_loss,color=colors[2],label='Positive-weighted training')
    ax.scatter([model['best_epoch']],[model['best_val_loss']],color=colors[2],label='Weighted selected checkpoint',zorder=4)
    ax.set(xlabel='Epoch',ylabel='Unweighted validation BCE',title='AUG | same seed 42 and checkpoint criterion')
    ax.spines[['top','right']].set_visible(False)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(PILOT/'loss_control.png',dpi=180,facecolor='white')
    fig.savefig(PILOT/'loss_control.pdf',facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    amp=load_verified('AMP')
    amp_report(amp)
    if (OUT/'AUG/independent_verification.json').exists():
        full_report(amp,load_verified('AUG'))
        print(OUT/'SUMMARY_VI.md')
    else:print(OUT/'AMP/SUMMARY_VI.md')
