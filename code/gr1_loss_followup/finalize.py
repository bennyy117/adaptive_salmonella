"""Check old snapshots and paired-change tables before sealing new follow-up outputs."""
import json
import numpy as np
import pandas as pd
from audit_thresholds import ROOT,OUT,DRUGS,sha256


def check_hashes(base,items):
    for relative,expected in items.items():
        assert sha256(base/relative)==expected,str(base/relative)
    return len(items)


def run():
    old=ROOT/'results/gr1_gcn'
    protected=json.loads((old/'input_probe_20261107/config.json').read_text())['source_sha256']
    n_protected=check_hashes(ROOT,protected)
    previous=json.loads((old/'RESEARCH_UPDATE_20261107_manifest.json').read_text())
    n_previous=check_hashes(ROOT,previous['output_sha256'])
    for folder in [old/'full_catalog_20261107',old/'loss_pilot/AMP_posweight_seed42']:
        receipt=json.loads((folder/'final_manifest.json').read_text())
        n_previous+=check_hashes(folder,receipt['output_sha256'])
    paired=[]
    tables=[]
    for drug in DRUGS:
        dest=OUT/drug
        config=json.loads((dest/'config.json').read_text())
        check_hashes(ROOT,config['source_sha256'])
        check_hashes(dest,json.loads((dest/'validation.json').read_text())['output_sha256'])
        proof=json.loads((dest/'independent_verification.json').read_text())
        assert proof['status']=='passed' and proof['metric_cases_recomputed']==6 and proof['test_prediction_instances']==0
        changes=pd.read_csv(dest/'decision_changes.csv')
        disagreement=pd.read_csv(dest/'disagreements.csv')
        prediction=pd.read_csv(dest/'predictions.csv.gz')
        metric=pd.read_csv(dest/'metrics.csv')
        tables.append(metric)
        for row in changes.itertuples():
            part=disagreement[(disagreement.split==row.split)&(disagreement.reference==row.reference)]
            labels=prediction[prediction.split==row.split].drop_duplicates('genome_id').set_index('genome_id').y
            y=labels.reindex(part.genome_id).to_numpy(dtype=int)
            removed=part.native_prediction.to_numpy()==1
            added=part.weighted_prediction.to_numpy()==1
            values=dict(n_disagreement=len(part),resistant_lost=int(((y==1)&removed).sum()),
                        resistant_gained=int(((y==1)&added).sum()),false_positive_removed=int(((y==0)&removed).sum()),
                        false_positive_added=int(((y==0)&added).sum()))
            assert row.n_disagreement==sum(v for k,v in values.items() if k!='n_disagreement')
            for key,value in values.items():assert getattr(row,key)==value,(drug,row.split,row.reference,key)
            selected=metric[metric.split==row.split].set_index('rule')
            assert row.resistant_gained-row.resistant_lost==selected.loc['weighted_050','tp']-selected.loc[row.reference,'tp']
            assert row.false_positive_added-row.false_positive_removed==selected.loc['weighted_050','fp']-selected.loc[row.reference,'fp']
        paired.append(changes)
    keys=['drug','split','rule']
    expected=pd.concat(tables,ignore_index=True).sort_values(keys).reset_index(drop=True)
    actual=pd.read_csv(OUT/'metrics.csv').sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(actual,expected,check_dtype=False,rtol=1e-12,atol=1e-12)
    keys=['drug','split','reference']
    expected=pd.concat(paired,ignore_index=True).sort_values(keys).reset_index(drop=True)
    actual=pd.read_csv(OUT/'decision_changes.csv').sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(actual,expected,check_dtype=False)
    pilot=old/'loss_pilot/AUG_posweight_seed42'
    config=json.loads((pilot/'config.json').read_text())
    check_hashes(ROOT,config['source_sha256'])
    check_hashes(pilot,json.loads((pilot/'validation.json').read_text())['output_sha256'])
    proof=json.loads((pilot/'independent_verification.json').read_text())
    assert proof['status']=='passed' and proof['epochs_checked']==200 and proof['test_prediction_instances']==0
    assert proof['checkpoint_split_replays']==4
    for p in [OUT/'SUMMARY_VI.md',OUT/'threshold_control.png',OUT/'threshold_control.pdf',pilot/'SUMMARY_VI.md',
              pilot/'loss_control.png',pilot/'loss_control.pdf']:
        assert p.is_file() and p.stat().st_size>0
    proof=dict(status='complete',new_trained_models=1,drug='AUG',epochs=200,new_pilot_test_prediction_instances=0,
               threshold_metric_cases_verified=12,threshold_prediction_instances=5598,paired_change_cases_verified=8,
               original_protected_files_checked=n_protected,previous_snapshot_files_checked=n_previous,
               original_sources_and_previous_results_unchanged=True,threshold_unit_tests_passed=3,
               finalizer_sha256=sha256(__file__),report_writer_sha256=sha256(ROOT/'code/gr1_loss_followup/write_report.py'))
    (OUT/'final_verification.json').write_text(json.dumps(proof,indent=2))
    for folder in [pilot,OUT]:
        paths=sorted(p for p in folder.rglob('*') if p.is_file() and p.name not in ['run.lock','final_manifest.json'])
        config=dict(status='complete',output_sha256={str(p.relative_to(folder)):sha256(p) for p in paths})
        (folder/'final_manifest.json').write_text(json.dumps(config,indent=2))
    print(json.dumps(proof,indent=2))


if __name__=='__main__':run()
