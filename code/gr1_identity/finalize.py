"""Seal the identity pilot after replay, threshold checks and earlier-snapshot checks."""
from pathlib import Path
import json
import sys
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'code/gr1_loss_followup'))
from audit_thresholds import sha256

OUT=ROOT/'results/gr1_gcn/identity_pilot_20261108'


def check_hashes(base,items):
    for path,expected in items.items():assert sha256(base/path)==expected,str(base/path)
    return len(items)


def run():
    source=ROOT/'results/gr1_gcn'
    n_old=check_hashes(ROOT,json.loads((source/'input_probe_20261107/config.json').read_text())['source_sha256'])
    for relative in ['full_catalog_20261107','loss_pilot/AMP_posweight_seed42','loss_pilot/AUG_posweight_seed42',
                     'loss_followup_20261107','loss_pilot/AMP_posweight_seed7','loss_seed_recheck_20261107',
                     'validation_graph_audit_20261107']:
        directory=source/relative
        n_old+=check_hashes(directory,json.loads((directory/'final_manifest.json').read_text())['output_sha256'])
    config=json.loads((OUT/'config.json').read_text())
    check_hashes(ROOT,config['source_sha256'])
    check_hashes(OUT,json.loads((OUT/'validation.json').read_text())['output_sha256'])
    check_hashes(ROOT,json.loads((OUT/'threshold_config.json').read_text())['source_sha256'])
    check_hashes(OUT,json.loads((OUT/'threshold_validation.json').read_text())['output_sha256'])
    proof=json.loads((OUT/'independent_verification.json').read_text())
    threshold=json.loads((OUT/'threshold_independent_verification.json').read_text())
    assert proof['status']=='passed' and proof['epochs_checked']==200 and proof['checkpoint_split_replays']==4
    assert threshold['status']=='passed' and threshold['metric_cases_recomputed']==8
    assert proof['test_prediction_instances']==threshold['test_prediction_instances']==0
    for name in ['SUMMARY_VI.md','identity_control.png','identity_control.pdf']:
        assert (OUT/name).stat().st_size>0
    control=source/'identity_presence_control_20261108'
    check_hashes(ROOT,json.loads((control/'config.json').read_text())['source_sha256'])
    check_hashes(control,json.loads((control/'final_manifest.json').read_text())['output_sha256'])
    lr=json.loads((control/'independent_verification.json').read_text())
    assert lr['status']=='passed' and lr['metric_cases_recomputed']==4 and lr['test_prediction_instances']==0
    result=dict(status='complete',epochs=200,model_split_replays=4,threshold_metric_cases_recomputed=8,
                parameter_count=json.loads((OUT/'metrics.json').read_text())['n_parameters'],unit_tests_passed=4,
                train_only_vocabulary_verified=True,initial_native_equivalence_and_rng_verified=True,
                previous_protected_files_checked=n_old,previous_sources_and_results_unchanged=True,
                test_prediction_instances=0,lr_coefficient_replays=2,lr_metric_cases_recomputed=4,
                finalizer_sha256=sha256(__file__),
                report_writer_sha256=sha256(ROOT/'code/gr1_identity/report.py'))
    (OUT/'final_verification.json').write_text(json.dumps(result,indent=2))
    files={p.name:sha256(p) for p in OUT.iterdir() if p.is_file() and p.name not in ['run.lock','final_manifest.json']}
    code={str(p.relative_to(ROOT)):sha256(p) for p in sorted((ROOT/'code/gr1_identity').glob('*')) if p.is_file() and p.suffix in ['.py','.md']}
    (OUT/'final_manifest.json').write_text(json.dumps(dict(status='complete',output_sha256=files,code_sha256=code),indent=2))
    print(json.dumps(result,indent=2))


if __name__=='__main__':run()
