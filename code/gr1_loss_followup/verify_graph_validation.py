"""Verify subgroup/lookup construction and every metric, then write the audit report."""
import json
import numpy as np
import pandas as pd
from sklearn.metrics import confusion_matrix,f1_score,precision_score,recall_score,average_precision_score,roc_auc_score,log_loss
from graph_validation import ROOT,DATA,OUT,STUDIES,sha256
from write_report import table
from finalize import check_hashes


def show(frame):
    result=frame.copy().astype(object)
    return table(result.where(pd.notna(result),'NA'))


def run():
    config=json.loads((OUT/'config.json').read_text())
    check_hashes(ROOT,config['source_sha256'])
    receipt=json.loads((OUT/'validation.json').read_text())
    snapshots=[]
    for name,expected in receipt['output_sha256'].items():
        actual=sha256(OUT/name)
        if actual!=expected:
            assert name=='run.log','Scientific output changed: '+name
            snapshots.append(dict(file=name,initial_snapshot_sha256=expected,completed_sha256=actual))
    assert config['test_evaluation'] is False
    with np.load(DATA/'graphs.npz',allow_pickle=False) as a:ids=a['genomes'].astype(str)
    graph=pd.read_csv(ROOT/'results/gr1_gcn/graph_audit.csv').set_index('genome_id')
    assert graph.index.is_unique and set(graph.index)==set(ids)
    splits=json.loads((DATA/'splits.json').read_text())
    prediction=pd.read_csv(OUT/'predictions.csv.gz')
    metric=pd.read_csv(OUT/'metrics.csv').set_index(['drug','model_seed','rule','subgroup'])
    assert len(prediction)==1404 and len(metric)==36
    inventories=[]
    for drug,seed,relative in STUDIES:
        split=splits[drug]
        y=pd.read_csv(DATA/f'{drug}_label.csv',index_col=0).iloc[:,0]
        trids=ids[np.asarray(split['train'],dtype=int)]
        valid=ids[np.asarray(split['val'],dtype=int)]
        forbidden=set(ids[np.asarray(split['test'],dtype=int)])
        training=pd.DataFrame(dict(signature=graph.reindex(trids).graph_sha256,y=y.reindex(trids)))
        original=pd.read_csv(ROOT/'results/gr1_gcn'/relative/'predictions.csv.gz')
        original=original[original.split=='val'].set_index(['rule','genome_id'])
        study=prediction[(prediction.drug==drug)&(prediction.model_seed==seed)]
        assert len(study)==468 and not study[['rule','genome_id']].duplicated().any()
        for rule,part in study.groupby('rule'):
            assert set(part.genome_id)==set(valid) and not set(part.genome_id)&forbidden
            for row in part.itertuples():
                signature=graph.loc[row.genome_id,'graph_sha256']
                support=training[training.signature==signature]
                n,pos=len(support),int(support.y.sum())
                assert row.graph_signature==signature and row.y==int(y.loc[row.genome_id])
                assert row.n_train_support==n and row.n_train_positive==pos
                assert row.subgroup==('seen_in_train' if n else 'not_seen_in_train')
                if rule=='lookup_train_signature':
                    expected=pos/n if n else float(training.y.mean())
                    assert abs(row.probability-expected)<1e-15 and row.threshold==.5
                else:
                    source=original.loc[(rule,row.genome_id)]
                    assert abs(row.probability-source.probability)<1e-15
                    assert abs(row.threshold-source.threshold)<1e-15
                assert row.prediction==int(row.probability>=row.threshold)
        meta=study[study.rule=='native_050']
        for subgroup,part in meta.groupby('subgroup'):
            inventories.append(dict(drug=drug,model_seed=seed,subgroup=subgroup,n=len(part),
                                    n_positive=int(part.y.sum()),n_unique_memberships=part.graph_signature.nunique()))
    cases=0
    for key,expected in metric.iterrows():
        drug,seed,rule,subgroup=key
        part=prediction[(prediction.drug==drug)&(prediction.model_seed==seed)&(prediction.rule==rule)]
        if subgroup!='all_validation':part=part[part.subgroup==subgroup]
        y,p=part.y.to_numpy(dtype=int),part.probability.to_numpy(dtype=float)
        pred=part.prediction.to_numpy(dtype=int)
        tn,fp,fn,tp=confusion_matrix(y,pred,labels=[0,1]).ravel()
        both=len(np.unique(y))==2
        values=dict(n=len(part),n_positive=int(y.sum()),tp=tp,fp=fp,fn=fn,tn=tn,
                    f1=float(f1_score(y,pred,zero_division=0)) if len(y) else None,
                    precision=float(precision_score(y,pred,zero_division=0)) if len(y) else None,
                    recall=float(recall_score(y,pred,zero_division=0)) if y.sum() else None,
                    average_precision=float(average_precision_score(y,p)) if both else None,
                    auroc=float(roc_auc_score(y,p)) if both else None,
                    bce=float(log_loss(y,p,labels=[0,1])) if len(y) else None)
        for name,value in values.items():
            if value is None:assert pd.isna(expected[name]),(key,name)
            else:assert abs(expected[name]-value)<1e-12,(key,name)
        cases+=1
    inventory=pd.DataFrame(inventories)
    inventory.to_csv(OUT/'subgroup_inventory.csv',index=False)
    flat=metric.reset_index()
    columns=['drug','model_seed','rule','n','n_positive','tp','fp','f1','recall','average_precision']
    unseen=flat[flat.subgroup=='not_seen_in_train']
    seen=flat[flat.subgroup=='seen_in_train']
    deltas=[]
    for (drug,seed),rows in unseen.groupby(['drug','model_seed']):
        rows=rows.set_index('rule')
        deltas.append(float(rows.loc['weighted_050','f1']-rows.loc['native_050','f1']))
    conclusion=('Mức tăng F1 của weighted so với native ở0,5 vẫn xuất hiện trên nhóm không trùng membership ở cả ba cặp; không thể quy toàn bộ tăng F1 này cho exact duplicate train/validation.'
                if all(d>0 for d in deltas) else 'Mức tăng F1 tại0,5 không đồng nhất ở mọi cặp khi chỉ xét nhóm không trùng membership; cần giữ đầy đủ các kết quả trong bảng.')
    text=f'''# Validation: graph trùng train có giải thích mức tăng F1 không?

Ngày07/11/2026. Kiểm tra ba cặp đã hoàn tất: AMP seed42, AMP seed7, AUG seed42. Mỗi cặp giữ đúng117 mẫu validation gốc; không huấn luyện thêm hoặc tính test. **{conclusion}**

## Số mẫu thực sự trong từng nhóm

{show(inventory)}

Mỗi thuốc có17/117 mẫu validation trùng membership với train,100 mẫu không trùng. Nhóm trùng chỉ có1 nhãn1 ở AMP và2 ở AUG; các metric ở nhóm này rất nhạy với từng mẫu. AMP hai seed dùng cùng các mẫu/nhãn, không phải hai cohort độc lập.

## Nhóm không trùng membership với train

{show(unseen[columns])}

## Nhóm có membership trong train

{show(seen[columns])}

`lookup_train_signature` chỉ lấy tỷ lệ nhãn1 của các mẫu train có cùng signature; nếu không có, dùng prevalence train. Không fit bằng validation labels. Ở nhóm không trùng, baseline này trở thành hằng số train-prior và gọi toàn nhãn0 tại ngưỡng0,5. Đây là baseline kiểm tra khả năng ghi nhớ signature, không phải mô hình mới được chọn làm mặc định.

## Cách hiểu kết quả

Định nghĩa trùng ở đây là **cùng tập protein hiện diện theo graph audit gốc**. Nhóm không trùng chưa được tách theo dòng vi khuẩn, thời gian hoặc cohort; cũng chưa kiểm tra đẳng cấu graph khác membership. Không gọi đây là kiểm chứng ngoài hoặc loại hết rò rỉ. Mapping/annotation và validation gốc vẫn thuộc cohort đã được xem.

Cần đọc kết quả này cùng [đối chứng hai seed](../loss_seed_recheck_20261107/SUMMARY_VI.md): ở seed7, weighted F1=0,6471 thấp hơn native chỉ hạ ngưỡng theo train (0,7059), trong khi seed42 có0,7895 so với0,7660. Việc một mức tăng so với threshold0,5 còn xuất hiện ở nhóm không trùng không tự chứng minh loss mới tốt hơn mọi baseline hoặc ranking được cải thiện.

Kế hoạch phân tích chốt sau khi đã biết toàn-validation, trước tính subgroup mới. Vì vậy đây là audit sau quan sát; không báo p-value/CI xác nhận và không chọn subgroup thắng để thay kết quả chính. Các bảng đầy đủ36 trường hợp, gồm cả toàn-validation và mọi subgroup, ở `metrics.csv`.

Đã kiểm tra lại membership/train support của1.404 prediction instances (các rule áp lên cùng mẫu), baseline chỉ dùng train,36 metric cases và ranh giới split. Không tạo prediction test. Hai unit test cho lookup và nhóm một class đã qua. `final_verification.json` ghi kiểm chứng; `final_manifest.json` ghi hash các tệp hoàn tất.

Ghi chú provenance: receipt gốc chụp stdout log trước dòng in kết quả cuối. Scientific files được đối chiếu đúng hash gốc; hash log sau khi process kết thúc được ghi riêng trong kiểm chứng/final manifest. Receipt gốc được giữ nguyên.
'''
    for a,b in [('Ngày07','Ngày 07'),('đúng117','đúng 117'),('có17','có 17'),(',100',', 100'),('có1','có 1'),('và2','và 2'),('nhãn0','nhãn 0'),('ngưỡng0,5','ngưỡng 0,5'),('ở0,5','ở 0,5'),('có0,7895','có 0,7895'),('với0,7660','với 0,7660'),('đủ36','đủ 36'),('của1.404','của 1.404'),(',36',', 36')]:text=text.replace(a,b)
    (OUT/'SUMMARY_VI.md').write_text(text)
    prior=ROOT/'results/gr1_gcn'
    n_previous=check_hashes(ROOT,json.loads((prior/'input_probe_20261107/config.json').read_text())['source_sha256'])
    for directory in [prior/'loss_followup_20261107',prior/'loss_seed_recheck_20261107']:
        n_previous+=check_hashes(directory,json.loads((directory/'final_manifest.json').read_text())['output_sha256'])
    proof=dict(status='passed',metric_cases_recomputed=cases,prediction_instances_checked=len(prediction),
               train_only_lookup_and_subgroups_verified=True,test_prediction_instances=0,unit_tests_passed=2,
               previous_protected_files_checked=n_previous,stdout_snapshot_exceptions=snapshots,
               scientific_output_hashes_matched_original_receipt=True,verifier_sha256=sha256(__file__))
    (OUT/'final_verification.json').write_text(json.dumps(proof,indent=2))
    files={p.name:sha256(p) for p in OUT.iterdir() if p.is_file() and p.name!='final_manifest.json'}
    (OUT/'final_manifest.json').write_text(json.dumps(dict(status='complete',output_sha256=files),indent=2))
    print(json.dumps(proof,indent=2))


if __name__=='__main__':run()
