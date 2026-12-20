# Full representative-protein catalog follow-up

Frozen exploratory follow-up for the original Salmonella GR1 cohort. These scripts preserve the original graph, labels, checkpoints and test results. Annotation uses all available representative sequences and a pinned NCBI snapshot; this is not a run of the AMRFinderPlus executable. Family readouts use the cached original-train grouped folds only.

Run sequentially, with existing data and environments:

```bash
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python -m unittest discover -s code/gr1_full_catalog -p 'test_*.py' -v
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python code/gr1_full_catalog/annotate.py
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python code/gr1_full_catalog/readout.py
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python code/gr1_full_catalog/verify.py
```

The annotation and readout runners refuse to overwrite completed or partial runs. Reusing the same paths is intentionally not a clean rerun mechanism. `verify.py` is read-only with respect to scientific results except for its verification receipt. All old dependencies are recorded by hash.

One separate AMP GCN loss pilot is fixed in `results/gr1_gcn/loss_pilot/AMP_posweight_seed42/PLAN.md`. It changes only the positive training-loss weight; checkpoint selection still minimizes unweighted validation BCE. It permits train/validation predictions only and never evaluates test. Do not run it alongside DIAMOND or other heavy jobs.

```bash
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-gr1/bin/python -m unittest discover -s code/gr1_gcn -p 'test_loss_pilot.py' -v
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-gr1/bin/python code/gr1_gcn/loss_pilot.py
# Only if interrupted, after the old process has stopped:
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-gr1/bin/python code/gr1_gcn/loss_pilot.py --resume
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-gr1/bin/python code/gr1_gcn/verify_loss_pilot.py
```

`last.pt` is written atomically at epoch 1 and every 10 epochs. It stores the optimizer, PyTorch dropout RNG, NumPy batch-order RNG, best state, config hash and complete history to that point. A lock prevents duplicate processes. A crash may repeat at most the unsaved epochs; the restored RNG resumes the saved trajectory. Annotation and GCN runs are exploratory on a previously examined cohort; neither establishes generalization to unseen lineages or external data.
