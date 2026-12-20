"""Report a verified identity-input pilot without replacing the native GR1 results."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/gr1_gcn/identity_pilot_20261108'
SOURCE=ROOT/'results/gr1_gcn'
CONTROL=SOURCE/'identity_presence_control_20261108'


def table(frame):
    def cell(x):return f'{x:.4f}' if isinstance(x,(float,np.floating)) else str(x)
    columns=list(frame.columns)
    return '\n'.join(['| '+' | '.join(columns)+' |','| '+' | '.join(['---']*len(columns))+' |']+
                     ['| '+' | '.join(cell(row[c]) for c in columns)+' |' for _,row in frame.iterrows()])


def run():
    for name in ['independent_verification.json','threshold_independent_verification.json']:
        assert json.loads((OUT/name).read_text())['status']=='passed'
    control_proof=json.loads((CONTROL/'independent_verification.json').read_text())
    assert control_proof['status']=='passed'
    config=json.loads((OUT/'config.json').read_text())
    result=json.loads((OUT/'metrics.json').read_text())
    scores=pd.read_csv(OUT/'comparison.csv')
    decision=pd.read_csv(OUT/'threshold_metrics.csv')
    selected=scores[scores.split=='val'].set_index('variant')
    native,identity=selected.loc['native_seed42'],selected.loc['identity_seed42']
    rows=decision[decision.split=='val'].copy()
    raw_bce=selected.eval_bce.to_dict()
    rows['BCE_logits']=rows.variant.map(raw_bce)
    control=pd.read_csv(CONTROL/'metrics.csv')
    lr_rows=control[control.split=='val'].copy()
    lr_rows['variant']='lr_presence'
    lr_rows['rule']=np.where(np.isclose(lr_rows.threshold,.5),'050','train_prior')
    lr_rows['BCE_logits']=control_proof['bce_from_logits_by_split']['val']
    rows=pd.concat([rows,lr_rows],ignore_index=True)
    lr_val=lr_rows[np.isclose(lr_rows.threshold,.5)].iloc[0]
    lr_features=json.loads((CONTROL/'validation.json').read_text())['n_features_kept']
    direction='tăng' if identity.average_precision>native.average_precision else ('giảm' if identity.average_precision<native.average_precision else 'không đổi')
    arch=pd.DataFrame([dict(model='Native GR1',node_input='3 structural',parameters=25345),
                       dict(model='Identity extension',node_input='3 structural + 16 ID',parameters=result['n_parameters']),
                       dict(model='LR presence control',node_input=f'810 protein presence, {lr_features} train-variable',parameters=lr_features+1)])
    unknown=config['unknown_statistics']
    text=f'''# GCN bổ sung identity protein — pilot AMP

Ngày 08/11/2026. Đã chạy đủ **200 epoch**, seed42, giữ graph và BCE không trọng số. Tại checkpoint chọn bằng validation BCE, **AP validation {direction}: {native.average_precision:.4f}→{identity.average_precision:.4f}**; BCE **{native.eval_bce:.4f}→{identity.eval_bce:.4f}**. F1 tại ngưỡng0,5 **{native.f1:.4f}→{identity.f1:.4f}**. Đây là một pilot đầu vào, chưa phải kết quả test hoặc kiểm chứng độc lập.

Baseline LR unweighted dùng cùng810 protein presence và split có **AP {lr_val.average_precision:.4f}, F1 tại0,5 {lr_val.f1:.4f}**. Các kết quả cần đọc cùng baseline đơn giản này trước khi kết luận ưu thế của graph.

Ở ngưỡng0,5, identity GCN nhận đúng **{int(identity.tp)}/20** nhãn1 và báo nhầm **{int(identity.fp)}** nhãn0; LR nhận đúng **{int(lr_val.tp)}/20**, báo nhầm **{int(lr_val.fp)}**. F1 của GCN cao hơn ở lượt này nhưng AP của LR nhỉnh hơn; chênh số ca tìm đúng chỉ một mẫu nhãn1. Chưa có ưu thế đồng nhất trên các metric hoặc bằng chứng riêng cho topology STRING.

## Feature và kiến trúc đề xuất

Giữ ba feature node cũ: **degree trong graph của isolate, mean incident STRING combined score, chiều dài protein tham chiếu**. Z-score ba chiều bằng train như cũ. Thêm **embedding protein ID16 chiều**, học end-to-end trên nhãn train; cùng protein tham chiếu dùng chung vector giữa các isolate. Đây không phải sequence embedding, allele/mutation feature hoặc annotation AMR mới. Membership và adjacency gốc không thay; STRING score vẫn là node feature, không đổi thành edge weight.

```mermaid
flowchart LR
  S[3 structural features] --> G1[GCN 19 to 128]
  I[Protein ID from train vocabulary] --> E[Embedding 16]
  E --> G1
  G1 --> R1[ReLU]
  R1 --> G2[GCN 128 to 128]
  G2 --> R2[ReLU and mean pooling]
  R2 --> H[Linear 128 to 64, ReLU, Dropout 0.3]
  H --> O[Linear 64 to 1]
```

GCN đầu dùng `ReLU(A_norm X_struct W_struct + A_norm E_id W_id + b1)`, tương đương input19 chiều với trọng số tách hai khối. Backbone khởi tạo bitwise giống native seed42; E_id dùng RNG riêng20261108 và `Normal(mean=0, std=0.05)`; W_id khởi tạo0. Việc tạo embedding khôi phục Torch RNG để giữ luồng dropout ban đầu. Kiểm tra trên32 graph train cho chênh logit ban đầu **0**, không chỉ kiểm tra trên ví dụ nhỏ.

{table(arch)}

Vocabulary chỉ fit từ **{config['vocabulary_size']-1} protein có trong train AMP**, thêm UNK index0 luôn bằng vector0. Tập tham chiếu graph có {config['n_reference_proteins']} protein. Đã kiểm tra thứ tự ID theo mapping gốc bằng signature, số node và protein length toàn cohort. Validation có {unknown['val']['n_unknown_nodes']} unknown nodes, trên {unknown['val']['n_graphs_with_unknown']} graph; do đó lượt này chưa kiểm tra khả năng gặp protein ID mới.

Đây là **extension của đầu vào và parameterization**, không phải kiến trúc GR1 nguyên bản. Số parameter tăng cùng input nên một pilot này chưa tách riêng tác động identity khỏi capacity/optimization.

## Cấu hình và checkpoint

Một model AMP seed42, minibatch-order seed42, Adam lr0,001, batch32,200 epoch, split816/117/234 như cũ. **BCE không trọng số**, giữ tiêu chí minimum validation BCE; không kết hợp weighted loss. Checkpoint identity chọn tại epoch **{result['best_epoch']}**. Không chọn theo AP/F1, đổi dimension hoặc thử seed/threshold khác sau khi thấy điểm.

Native được replay trên structural view, identity trên cùng graph có thêm ID; scaler chỉ fit train. Hai threshold cố định là0,5 và139/816=0,170343, để đối chiếu với việc chỉ đổi quyết định. Không dò threshold trên validation/test, fit calibration hoặc ensemble.

LR dùng L2 C=1, liblinear, class_weight=None, max_iter2000, tol1e-4, seed42; binary protein presence không scale, constant columns lọc train-only. Không chọn C theo validation. Baseline được chốt trước khi fit sau khi đã biết loss GCN giữa lượt, nên cũng là đối chứng khám phá. GCN chọn checkpoint bằng validation; LR chỉ fit một cấu hình, regularization/capacity khác nhau. [Kế hoạch và kiểm chứng LR](../identity_presence_control_20261108/SUMMARY_VI.md).

## Validation — cùng117 mẫu,20 nhãn1

{table(rows[['variant','rule','threshold','precision','recall','f1','average_precision','auroc','BCE_logits','tp','fp','fn']])}

AP/AUROC và BCE của cùng model giữ nguyên khi đổi ngưỡng; chỉ predicted label thay đổi. BCE trong bảng là BCE ổn định từ logits, đúng criterion chọn checkpoint. Metric readout theo saved probabilities được lưu riêng trong CSV. Không so trực tiếp các điểm validation này với test trong bài báo gốc hoặc với OOF của readout LR có fold khác.

![Loss và các quy tắc quyết định](identity_control.png)

Train và validation tại checkpoint đã chọn:

{table(scores[['variant','split','eval_bce','average_precision','auroc','precision','recall','f1','tp','fp','fn','tn']])}

## Điểm mạnh, giới hạn và nghiên cứu tiếp

Pilot cung cấp protein identity tường minh mà ba feature cũ không có dưới dạng ID/embedding. Cách khởi tạo giữ cùng hàm dự đoán và backbone ban đầu; vocabulary train-only, UNK cố định0 và mapping được audit theo dữ liệu gốc. Các kết quả ở bảng cần được đọc cùng precision/recall và AP, không chỉ accuracy hoặc F1 tại0,5.

Vẫn chỉ một thuốc, một seed và validation đã được xem nhiều lần, đồng thời dùng chọn checkpoint qua200 epoch. Có17 mẫu validation trùng membership train; nhóm không trùng cũng chưa được tách theo dòng. Validation không có protein ID mới. Hai isolate có đầu vào graph giống hệt nhau vẫn không được thêm ID phân biệt từ nhánh này. Mapping vẫn chỉ810 protein/812 cluster, chưa giải quyết15.773 cột chưa có sequence query hoặc tái lập đầy đủ AMRFinder/VFDB của GR1. Không diễn giải learned embedding như cơ chế kháng thuốc đã xác nhận.

Đã bổ sung baseline LR hiện diện protein trên cùng split; chưa có đối chứng capacity tương đương hoặc bỏ message passing, nên **không quy lợi ích cho STRING topology riêng**. Cần thêm ablation truyền thông tin graph, nhiều seed/split theo dòng và cohort ngoài trước kết luận tổng quát. Nếu nghiên cứu tiếp architecture, mỗi thay đổi cần kế hoạch riêng; giữ kết quả âm và không chọn best seed để thay model chính.

## Tệp và kiểm chứng

`PLAN.md` chốt phạm vi trước training; `config.json` ghi nguồn/hash/scaler/vocabulary; `initialization_validation.json` ghi equality/RNG; `vocabulary.csv` ánh xạ protein sang embedding. `history.csv` đủ200 epoch; `best.pt` và `last.pt` giữ optimizer/RNG để resume. `comparison.csv`, `predictions_train_val.csv`, `threshold_metrics.csv` và prediction theo threshold chỉ có train/validation.

Đã replay4 cặp model/split trên1.866 prediction instances; kiểm tra vocabulary, UNK, checkpoint minimum BCE và tính lại8 trường hợp threshold. Không có prediction test mới, kết quả/checkpoint chính giữ nguyên. Bốn quy tắc áp lên cùng933 mẫu, không phải thêm genome. `independent_verification.json`, `threshold_independent_verification.json` và `final_verification.json` ghi bằng chứng; `final_manifest.json` ghi hash tệp hoàn tất.

Mã và cách chạy: [code/gr1_identity](../../../code/gr1_identity/README.md). Các đợt [loss/ngưỡng](../loss_followup_20261107/SUMMARY_VI.md), [hai seed](../loss_seed_recheck_20261107/SUMMARY_VI.md) và [audit graph trùng](../validation_graph_audit_20261107/SUMMARY_VI.md) được giữ nguyên.
'''
    for a,b in [('ngưỡng0,5','ngưỡng 0,5'),('tại0,5','tại 0,5'),('cùng810','cùng 810'),('ID16','ID 16'),('input19','input 19'),('riêng20261108','riêng 20261108'),('trên32','trên 32'),('vector0','vector 0'),('index0','index 0'),('tạo0','tạo 0'),('có{','có {'),('batch32,200','batch 32, 200'),('split816','split 816'),('là0,5','là 0,5'),('và139/816','và 139/816'),('cùng117','cùng 117'),(',20 nhãn',', 20 nhãn'),('qua200','qua 200'),('Có17','Có 17'),('chỉ810','chỉ 810'),('quyết15.773','quyết 15.773'),('đủ200','đủ 200'),('replay4','replay 4'),('trên1.866','trên 1.866'),('lại8','lại 8'),('cùng933','cùng 933')]:text=text.replace(a,b)
    (OUT/'SUMMARY_VI.md').write_text(text)
    plot(decision,result)
    print(OUT/'SUMMARY_VI.md')


def plot(decision,result):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    old=pd.read_csv(SOURCE/'classification_AMP_history.csv')
    new=pd.read_csv(OUT/'history.csv')
    fig,axes=plt.subplots(1,2,figsize=(12,4.5))
    axes[0].plot(old.epoch,old.val_loss,label='Native input3',color='#657582')
    axes[0].plot(new.epoch,new.val_unweighted_loss,label='Structural3 + ID16',color='#188499')
    axes[0].scatter([result['best_epoch']],[result['best_val_loss']],color='#188499',zorder=4,label='Identity selected checkpoint')
    axes[0].set(title='Same unweighted BCE criterion',xlabel='Epoch',ylabel='Validation BCE')
    axes[0].legend(frameon=False,fontsize=8)
    rows=decision[decision.split=='val'].set_index(['variant','rule'])
    cols=['precision','recall','f1','average_precision'];x=np.arange(4);width=.19
    for k,(variant,rule,label,color) in enumerate([
            ('native_seed42','050','Native @0.5','#657582'),('native_seed42','train_prior','Native @train prior','#b5bec5'),
            ('identity_seed42','050','Identity @0.5','#188499'),('identity_seed42','train_prior','Identity @train prior','#75b4ac')]):
        axes[1].bar(x+(k-1.5)*width,rows.loc[(variant,rule),cols].astype(float),width,label=label,color=color)
    axes[1].set(xticks=x,xticklabels=['Precision','Recall','F1','AP'],ylim=(0,1.05),title='Selected checkpoints | validation only')
    handles,labels=axes[1].get_legend_handles_labels()
    fig.legend(handles,labels,ncol=4,fontsize=8,frameon=False,loc='lower center',bbox_to_anchor=(.5,.005))
    for ax in axes:ax.spines[['top','right']].set_visible(False)
    fig.suptitle('AMP protein-identity pilot | seed42 | 117 validation, 20 positive | no test')
    fig.tight_layout(rect=(0,.10,1,.95))
    fig.savefig(OUT/'identity_control.png',dpi=180,facecolor='white')
    fig.savefig(OUT/'identity_control.pdf',facecolor='white')
    plt.close(fig)


if __name__=='__main__':run()
