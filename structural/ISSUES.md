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
