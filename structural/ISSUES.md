# ISSUES — Structural DHPS/SMX study

Problems hit, fix attempts (max 3 / alternative tool), and resolution. If unresolved, the workaround used.

(none yet)

## I1 — Monolithic conda env solve stalled (2026-10-07)
Single `dhps-struct` env (conda-forge+bioconda with pymol+ambertools+openmmforcefields+plip+vina) hung in
"Solving environment" >15 min on osx-arm64 (hard SAT from bioconda pins). **Fix (alt approach):** split into
(a) core `dhps-struct` env — conda-forge only — for structure prep + docking + analysis (pdbfixer, openmm,
rdkit, openbabel, vina, meeko, mdanalysis, mdtraj, biopython, matplotlib), then incrementally add plip +
pymol-open-source; (b) separate MD force-field pieces (ambertools/openmmforcefields) if (a) can't hold them.
environment.yml kept as the full intended spec; actual install logged here.

## I2 — MD env missing pkg_resources (setuptools) (2026-10-07)
`dhps-md` (python 3.10) lacked `pkg_resources`; openmmforcefields imports it. **Fix:** `pip install "setuptools<81"`
into dhps-md (pin avoids the >=81 removal). RESOLVED.

## I3 — GAFF template matcher split SMX ligand into two residues (2026-10-07)
Root cause of "No template found for residue LIG / Did not recognize residue UNL": the docked pose PDB already
carried 3 explicit H with PDB residue metadata; `Chem.AddHs(addCoords=True)` added the remaining H as atoms
WITHOUT that metadata, so `OFFMol.to_topology().to_openmm()` split the 28-atom ligand into residues UNL(20)+UNK(8).
The OpenFF matcher compares per-residue graphs → neither 20- nor 8-atom residue matched the 28-atom template.
**Fix:** round-trip the RDKit mol through a MolBlock (`MolFromMolBlock(MolToMolBlock(mol))`) to strip PDB
hierarchy → single residue (28 atoms). Verified: SystemGenerator.create_system OK. RESOLVED.
Also note: `Modeller.addSolvent(system_generator.forcefield)` calls the bare `forcefield.createSystem`; once the
ligand is a single matchable residue this works fine.

## I4 — redock RMSD marginal (2.17 A) — see DECISIONS D2.1 (accepted, documented, not an error)

## I5 — Colab MD crashed: matplotlib backend (2026-10-08)
On Colab (python 3.13), `from openff.toolkit import Molecule` lazily loads the NAGL toolkit wrapper →
pytorch_lightning → torchmetrics → matplotlib. matplotlib crashed with
`ValueError: Key backend: 'module://matplotlib_inline.backend_inline' is not a valid value` because Colab
exports `MPLBACKEND=module://matplotlib_inline...`, invalid when `run_md_colab.py` runs as a `!python`
subprocess (no IPython). **Fix:** force `os.environ["MPLBACKEND"]="Agg"` at the very top of run_md_colab.py
(before any import) and `MPLBACKEND=Agg` on the run cell. Notebook regenerated. RESOLVED (MD itself was fine).

## I6 — Colab CUDA PTX mismatch (2026-10-08)
`CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)` at Context creation: the conda-forge OpenMM CUDA build pulled by
mamba was compiled for a newer CUDA than Colab's GPU driver supports. (Captured via the new md/*/error.log.)
**Fix:** (1) install cell detects the driver's CUDA version from `nvidia-smi` and sets `CONDA_OVERRIDE_CUDA`
+ `cuda-version<=<ver>` so conda selects a matching OpenMM build; (2) run_md_colab.py now tries platforms
CUDA→OpenCL→CPU, falling through on errors. If it still fails in a reused session, use a fresh runtime.

## I7 — Colab out-of-RAM/disk (2026-10-08)
`openff-toolkit` pulls openff-nagl → pytorch-lightning/torch (multi-GB) which blew Colab RAM/disk (and caused
I5). **Fix:** install **`openff-toolkit-base`** (slim, no nagl/torch; GAFF charges still via ambertools
antechamber) + smaller water box (PADDING_NM=0.8) + short production (PROD_NS=3). Much lighter & faster.

## I8 — RESOLUTION: prebaked light notebook (2026-10-08)
`openff-toolkit-base` was overridden back to full `openff-toolkit-0.19.0` by openmmforcefields' dependency,
re-pulling torch → Colab OOM (kernel restart 1/5). **Definitive fix:** `prebake_systems.py` builds & serializes
the solvated, GAFF-parametrised systems LOCALLY (38,904 atoms, 0.8 nm box; bundle only 1.27 MB gzipped), and
`dhps_md_prebaked.ipynb` has Colab install ONLY `openmm` (CUDA matched via CONDA_OVERRIDE_CUDA) to run them.
No openff/ambertools/torch on Colab → no OOM, no PTX error. Smoke-tested locally end-to-end (prod.dcd written).
