"""Seal the seed7 pair while verifying all earlier scientific snapshots remain intact."""
import json
import numpy as np
import pandas as pd
from audit_seed7 import ROOT,OUT,sha256
from finalize import check_hashes


def run():
    base=ROOT/'results/gr1_gcn'
    protected=json.loads((base/'input_probe_20261107/config.json').read_text())['source_sha256']
    n_old=check_hashes(ROOT,protected)
    oldfolders=[base/'full_catalog_20261107',base/'loss_pilot/AMP_posweight_seed42',
                base/'loss_pilot/AUG_posweight_seed42',base/'loss_followup_20261107']
    for folder in oldfolders:
        receipt=json.loads((folder/'final_manifest.json').read_text())
        n_old+=check_hashes(folder,receipt['output_sha256'])
    pilot=base/'loss_pilot/AMP_posweight_seed7'
    config=json.loads((pilot/'config.json').read_text())
    assert config['model_seed']==7 and config['minibatch_order_seed']==42 and config['epochs']==200
    check_hashes(ROOT,config['source_sha256'])
    check_hashes(pilot,json.loads((pilot/'validation.json').read_text())['output_sha256'])
    proof=json.loads((pilot/'independent_verification.json').read_text())
    assert proof['status']=='passed' and proof['checkpoint_split_replays']==4 and proof['epochs_checked']==200
    assert proof['test_prediction_instances']==0
    dest=OUT/'AMP'
    control=json.loads((dest/'config.json').read_text())
    assert control['model_seed']==7
    check_hashes(ROOT,control['source_sha256'])
    check_hashes(dest,json.loads((dest/'validation.json').read_text())['output_sha256'])
    proof=json.loads((dest/'independent_verification.json').read_text())
    assert proof['status']=='passed' and proof['metric_cases_recomputed']==6 and proof['test_prediction_instances']==0
    p42=pd.read_csv(base/'loss_followup_20261107/AMP/predictions.csv.gz')
    p7=pd.read_csv(dest/'predictions.csv.gz')
    for split in ['train','val']:
        a=p42[(p42.split==split)&(p42.rule=='native_050')].set_index('genome_id').y.sort_index()
        b=p7[(p7.split==split)&(p7.rule=='native_050')].set_index('genome_id').y.sort_index()
        pd.testing.assert_series_equal(a,b,check_names=False,check_dtype=False)
    native_old=pd.read_csv(base/'seed_pilot/AMP_seed7/predictions_train_val.csv').set_index(['split','genome_id'])
    native_replay=pd.read_csv(pilot/'predictions_train_val.csv')
    native_replay=native_replay[native_replay.variant=='native_seed7'].set_index(['split','genome_id'])
    assert set(native_old.index)==set(native_replay.index)
    np.testing.assert_allclose(native_old.probability,native_replay.reindex(native_old.index).probability,rtol=1e-6,atol=1e-7)
    old=pd.read_csv(base/'loss_followup_20261107/AMP/metrics.csv').assign(model_seed=42)
    new=pd.read_csv(dest/'metrics.csv').assign(model_seed=7)
    keys=['model_seed','split','rule']
    expected=pd.concat([old,new],ignore_index=True).sort_values(keys).reset_index(drop=True)
    actual=pd.read_csv(OUT/'metrics_by_seed.csv').sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(actual,expected,check_dtype=False,rtol=1e-12,atol=1e-12)
    assert len(actual)==12
    for name in ['SUMMARY_VI.md','seed_threshold_control.png','seed_threshold_control.pdf','seed7_loss_control.png','seed7_loss_control.pdf']:
        assert (OUT/name).stat().st_size>0
    result=dict(status='complete',new_weighted_model_seed=7,minibatch_order_seed=42,epochs=200,
                model_split_replays=4,new_rule_metric_cases_verified=6,combined_seed_rule_metric_cases=12,
                same_train_val_ids_and_labels_across_seeds=True,native_seed7_matches_previous_saved_predictions=True,
                protected_previous_files_checked=n_old,previous_sources_and_results_unchanged=True,
                new_test_prediction_instances=0,threshold_and_loss_contract_tests_passed=6,finalizer_sha256=sha256(__file__),
                report_writer_sha256=sha256(ROOT/'code/gr1_loss_followup/report_seed7.py'))
    (OUT/'final_verification.json').write_text(json.dumps(result,indent=2))
    for folder in [pilot,OUT]:
        files=sorted(p for p in folder.rglob('*') if p.is_file() and p.name not in ['run.lock','final_manifest.json'])
        receipt=dict(status='complete',output_sha256={str(p.relative_to(folder)):sha256(p) for p in files})
        (folder/'final_manifest.json').write_text(json.dumps(receipt,indent=2))
    print(json.dumps(result,indent=2))


if __name__=='__main__':run()
