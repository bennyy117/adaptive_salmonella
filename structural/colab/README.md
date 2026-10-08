# Run the DHPS–SMX MD on a cloud GPU (Colab / Kaggle)

Offloads Phase 4 MD to a free CUDA GPU so the local laptop stays cool. Results come back as a zip that the
local `phase4_analyze.py` consumes — identical force field/protocol to the local run
(ff14SB / GAFF2-AM1BCC / TIP3P / 0.15 M NaCl, 310 K, 4 fs + HMR, seed 20261007, 10 ns per complex).

## Files
- `dhps_md_colab.ipynb` — self-contained notebook (inputs embedded as base64; nothing to upload).
- `run_md_colab.py` — the MD script the notebook writes/runs (also runnable anywhere with a GPU + the env).
- `inputs.tar.gz` / `inputs/` — receptors (`rec_wt.pdb`, `rec_mut.pdb`), docked SMX poses
  (`smx_{wt,mut}_seed1.pdbqt`), pterin cofactor (`ph2_cofactor.pdb`), `smx.smi`.
- `build_notebook.py` — regenerates the notebook from the inputs + script.

## Colab steps
1. Open `dhps_md_colab.ipynb` in Google Colab.
2. **Runtime ▸ Change runtime type ▸ GPU** (T4 is plenty).
3. **Run all.** Cell 1 installs conda and restarts the kernel (normal) — then **Run all again**; it continues.
4. Last cell downloads `md_results.zip`. Put its contents under `structural/results/md/` locally
   (so you get `structural/results/md/wt/prod.dcd`, `.../mut/prod.dcd`, etc.), then run:
   ```bash
   conda activate dhps-struct
   python structural/scripts/phase4_analyze.py
   ```

## Kaggle
Same notebook; enable a GPU accelerator. On Kaggle condacolab also works, or install with mamba directly.
`md_results.zip` appears in `/kaggle/working/`.

## Notes
- Expect a CUDA T4 to run ~150–400 ns/day for this 42k-atom system → ~1–2 h for both 10 ns runs
  (vs ~13 h each throttled on the M1 OpenCL locally).
- The run is checkpointed (`prod.chk`); if the Colab runtime drops, just re-run the MD cell to resume.
- Defaults are now **light**: `PROD_NS=3` ns + `PADDING_NM=0.8` nm water box, and `openff-toolkit-base`
  (no torch/nagl) to cut RAM/disk. Bump `PROD_NS=10` / `PADDING_NM=1.0` for a fuller run if resources allow.
