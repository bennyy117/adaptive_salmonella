# Follow-up loss and train-prior threshold controls

Scope is fixed in `results/gr1_gcn/loss_pilot/AUG_posweight_seed42/PLAN.md` and `results/gr1_gcn/loss_followup_20261107/PLAN.md`: one new AUG positive-weighted GCN run, plus a threshold-only control for AMP/AUG using already saved train/validation probabilities. No test predictions, threshold sweep, additional seed or calibration fit.

The AUG runner is a separate frozen copy of the AMP runner. Only drug-specific paths/counts and provenance differ. Keeping the old runner unchanged preserves its recorded source hash. Both use the same graph/scaler procedure, model/dropout seed42, NumPy minibatch seed42, 200 epochs and minimum **unweighted** validation BCE checkpoint criterion. Native baselines are replayed, not retrained.

```bash
# Run AUG alone: CPU2, no parallel heavy job.
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-gr1/bin/python code/gr1_gcn/loss_followup.py
# Resume only after the previous process has stopped, using the saved optimizer/RNG:
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-gr1/bin/python code/gr1_gcn/loss_followup.py --resume
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-gr1/bin/python code/gr1_gcn/verify_loss_followup.py

# Small read-only score analyses; do not overwrite existing runs.
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python -m unittest discover -s code/gr1_loss_followup -p 'test_*.py' -v
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python code/gr1_loss_followup/audit_thresholds.py --drug AMP
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python code/gr1_loss_followup/verify.py --drug AMP
# Repeat the two commands with --drug AUG after checkpoint verification.

# After both drug controls pass verification:
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-gr1/bin/python code/gr1_loss_followup/write_report.py
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python code/gr1_loss_followup/finalize.py
```

The threshold is the original train positive-label fraction: AMP139/816, AUG97/816. It is fixed without threshold search on validation. AP/AUROC/BCE continue to use each model's original probabilities; changing a threshold changes only the predicted labels. This is a descriptive comparison after the AMP result was known and does not establish independent generalization. All old reports, predictions, checkpoints and submission files are retained.

## AMP model seed7 pair

The next bounded follow-up reuses the only already-trained AMP native seed besides42: seed7, with batch-order seed42. Its poor native threshold0.5 result was already known, so this is an exploratory available-baseline comparison. The weighted runner preserves model/dropout seed7, batch-order42 and the same checkpoint criterion. No best-seed selection or test scoring is allowed.

```bash
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-gr1/bin/python code/gr1_gcn/loss_seed7.py
# If interrupted, after the old process has stopped, append --resume.
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-gr1/bin/python code/gr1_gcn/verify_loss_seed7.py
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python code/gr1_loss_followup/audit_seed7.py --drug AMP
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python code/gr1_loss_followup/verify_seed7_thresholds.py --drug AMP
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-gr1/bin/python code/gr1_loss_followup/report_seed7.py
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python code/gr1_loss_followup/finalize_seed7.py
```

The six previously defined threshold/loss API checks were also applied to the seed7 modules. For the three threshold checks, import `test_thresholds`, bind its `thresholds`, `score`, `validate_rows` to those in `audit_seed7`, and run that unittest module. For the three loss checks, import `test_loss_pilot`, bind `average_precision` and `evaluate` to those in `loss_seed7`, and run that unittest module. Use `.venv-string` and `.venv-gr1`, respectively. Replay and saved-metric verification are separate from these small contract checks.

New outputs live in `results/gr1_gcn/loss_pilot/AMP_posweight_seed7/` and `results/gr1_gcn/loss_seed_recheck_20261107/`. Earlier snapshots are verified by the finalizer and kept unchanged.
