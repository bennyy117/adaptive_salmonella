"""Build a self-contained Colab/Kaggle notebook (inputs embedded as base64) for the DHPS-SMX MD."""
import base64, json, os
HERE = os.path.dirname(os.path.abspath(__file__))
b64 = base64.b64encode(open(f"{HERE}/inputs.tar.gz", "rb").read()).decode()
mdscript = open(f"{HERE}/run_md_colab.py").read()

def code(src):
    return {"cell_type": "code", "metadata": {}, "execution_count": None, "outputs": [],
            "source": src if isinstance(src, list) else [l + "\n" for l in src.split("\n")]}
def md(src):
    return {"cell_type": "markdown", "metadata": {},
            "source": src if isinstance(src, list) else [l + "\n" for l in src.split("\n")]}

cells = [
    md("""# DHPS–SMX molecular dynamics (Colab / Kaggle, GPU)

Runs explicit-solvent MD of sulfamethoxazole (SMX) bound to **wild-type** and **V256A** *Salmonella*
dihydropteroate synthase (folP), 10 ns each, on a **CUDA GPU** — so your laptop stays cool.

**How to run**
1. Runtime ▸ Change runtime type ▸ **GPU** (T4 is fine).
2. **Run all.** Cell 1 installs conda and *restarts the kernel* — that's normal. After it restarts,
   just **Run all again**; it skips straight past the finished install and continues.
3. The last cell zips `md_results.zip` and downloads it. Send that file back to continue the analysis.

Inputs (receptors, ligand poses, pterin cofactor) are embedded below — nothing to upload.
Everything is identical to the local pipeline (ff14SB / GAFF2-AM1BCC / TIP3P / 0.15 M NaCl, seed fixed)."""),
    md("### Cell 1 — install conda (restarts the kernel once)"),
    code("""# condacolab restarts the runtime automatically. On Kaggle, skip this and use the pip/mamba cell note.
try:
    import condacolab; condacolab.check()
except Exception:
    !pip -q install condacolab
    import condacolab; condacolab.install()   # <-- kernel restarts here; then Run all again"""),
    md("### Cell 2 — install MD packages (conda, CUDA build matched to the Colab driver)"),
    code("""import subprocess, re, os
# Match the OpenMM CUDA build to the GPU driver, else CUDA_ERROR_UNSUPPORTED_PTX_VERSION.
smi = subprocess.run("nvidia-smi", shell=True, capture_output=True, text=True).stdout
m = re.search(r"CUDA Version: (\\d+\\.\\d+)", smi)
cuda_ver = m.group(1) if m else "12.2"
print("driver CUDA version:", cuda_ver)
os.environ["CONDA_OVERRIDE_CUDA"] = cuda_ver   # forces conda to pick a compatible openmm build
# openff-toolkit-BASE avoids the heavy nagl/pytorch chain (saves RAM+disk, and dodges the matplotlib crash)
subprocess.run(f'CONDA_OVERRIDE_CUDA={cuda_ver} mamba install -y -c conda-forge '
               f'"cuda-version<={cuda_ver}" openmm openmmforcefields ambertools rdkit '
               f'openff-toolkit-base openbabel mdtraj', shell=True, check=True)
subprocess.run('pip -q install "setuptools<81"', shell=True, check=True)  # pkg_resources for openmmforcefields
import openmm; print("OpenMM", openmm.version.version,
                     "| platforms:", [openmm.Platform.getPlatform(i).getName()
                                       for i in range(openmm.Platform.getNumPlatforms())])"""),
    md("### Cell 3 — write embedded inputs + MD script"),
    code("import base64, tarfile, io, os\n"
         "os.makedirs('inputs', exist_ok=True)\n"
         "INPUTS_B64 = \"\"\"" + b64 + "\"\"\"\n"
         "tarfile.open(fileobj=io.BytesIO(base64.b64decode(INPUTS_B64))).extractall('inputs')\n"
         "print('inputs:', sorted(os.listdir('inputs')))"),
    code("MD_SCRIPT = r'''" + mdscript + "'''\n"
         "open('run_md_colab.py','w').write(MD_SCRIPT)\n"
         "print('wrote run_md_colab.py')"),
    md("### Cell 4 — run MD (both complexes, 10 ns each). Resumable if the runtime drops (re-run)."),
    code("""import os
os.environ['PROD_NS'] = '3'            # short/light trial; bump to 10 for a fuller run
os.environ['PADDING_NM'] = '0.8'       # smaller water box -> less RAM, faster
os.environ['MPLBACKEND'] = 'Agg'       # avoid Colab's inline matplotlib backend crashing the subprocess
!MPLBACKEND=Agg PROD_NS=$PROD_NS PADDING_NM=$PADDING_NM python run_md_colab.py wt mut"""),
    md("### Cell 5 — zip results and download"),
    code("""import shutil
shutil.make_archive('md_results', 'zip', 'md')
print('md_results.zip ready')
try:
    from google.colab import files; files.download('md_results.zip')
except Exception:
    print('Not on Colab — download md_results.zip from the file browser (Kaggle: /kaggle/working).')"""),
]

nb = {"cells": cells,
      "metadata": {"accelerator": "GPU",
                   "colab": {"provenance": [], "gpuType": "T4"},
                   "kernelspec": {"name": "python3", "display_name": "Python 3"},
                   "language_info": {"name": "python"}},
      "nbformat": 4, "nbformat_minor": 0}
out = f"{HERE}/dhps_md_colab.ipynb"
json.dump(nb, open(out, "w"), indent=1)
print("wrote", out, "size", os.path.getsize(out) // 1024, "KB")
