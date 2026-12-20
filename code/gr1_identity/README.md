# Protein-identity extension, 08/11/2026

Frozen pilot: one AMP model, seed42, 200 epochs, original graph/split, unweighted BCE and minimum validation BCE checkpoint. Three structural node features stay unchanged; a 16-dimensional trainable protein-ID embedding enters GCN layer1 through a zero-initialized projection. The original backbone initialization and dropout RNG stream are preserved at initialization. This adds parameters and is an extension, not the unchanged GR1 architecture.

`IdentityDataset` reconstructs sorted STRING membership using the frozen original mapping. It checks original per-isolate signatures, counts and every per-node reference length. Vocabulary is fit from original AMP train nodes only. Index0 is a fixed-zero unknown embedding. Raw caches use a new ignored data directory; the original graph is never rewritten.

```bash
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-gr1/bin/python -m unittest discover -s code/gr1_identity -p 'test_*.py' -v
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-gr1/bin/python code/gr1_identity/run.py
# If interrupted, after the old process has stopped, append --resume.
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-gr1/bin/python code/gr1_identity/verify.py
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python code/gr1_identity/readout.py
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python code/gr1_identity/verify_readout.py
# One separately planned LR control, run after the GCN has stopped:
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python code/gr1_identity/presence_control.py
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python code/gr1_identity/verify_presence.py
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-gr1/bin/python code/gr1_identity/report.py
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python code/gr1_identity/finalize.py
```

Run heavy work sequentially, CPU2 maximum, no GPU. The training runner locks its own output directory and saves an atomic resume state every10 epochs (also epoch1), including optimizer, Torch dropout RNG, NumPy order RNG, best state and history. It refuses mixed configs or changed sources. Native replay uses the original three-feature dataset view; identity replay uses four batch arguments.

Output: `results/gr1_gcn/identity_pilot_20261108/`; raw cache: `data/gr1_gcn/identity_pilot_20261108/`. Thresholds0.5 and139/816 are fixed before scoring. Readout does not refit a model or modify its probabilities. Only train/validation predictions are allowed. Results on the reused cohort/validation do not establish external generalization, an advantage over the paper, or a causal effect of identity independent of added capacity.
