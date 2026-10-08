"""Build the LIGHT self-contained prebaked notebook: Colab installs only `openmm`, loads pre-baked
systems (embedded base64) and runs production. No openff/ambertools/rdkit/torch -> low RAM, no CUDA-PTX pain."""
import base64, json, os
HERE = os.path.dirname(os.path.abspath(__file__))
b64 = base64.b64encode(open(f"{HERE}/prebaked.tar.gz", "rb").read()).decode()
runscript = open(f"{HERE}/run_prebaked.py").read()

def code(src):
    return {"cell_type": "code", "metadata": {}, "execution_count": None, "outputs": [],
            "source": [l + "\n" for l in src.split("\n")]}
def md(src):
    return {"cell_type": "markdown", "metadata": {}, "source": [l + "\n" for l in src.split("\n")]}

cells = [
    md("""# DHPS–SMX MD — LIGHT prebaked notebook (Colab/Kaggle GPU)

Runs MD of SMX in **wild-type** and **V256A** *Salmonella* DHPS from **pre-parametrised OpenMM systems**
(built locally). Colab installs **only `openmm`** — no openff/ambertools/torch — so it's light on RAM and the
OpenMM CUDA build is matched to the driver (no PTX error).

**Run:** Runtime ▸ GPU ▸ **Run all**. Cell 1 installs conda and restarts the kernel (normal) → **Run all again**.
Last cell downloads `md_results.zip` (contains `wt/prod.dcd`, `mut/prod.dcd`). Send it back.

Default production = 3 ns/complex (fast). Everything embedded — nothing to upload."""),
    md("### Cell 1 — conda (restarts kernel once)"),
    code("""try:
    import condacolab; condacolab.check()
except Exception:
    !pip -q install condacolab
    import condacolab; condacolab.install()   # kernel restarts here; then Run all again"""),
    md("### Cell 2 — install ONLY openmm (CUDA matched to driver)"),
    code("""import subprocess, re, os
smi = subprocess.run("nvidia-smi", shell=True, capture_output=True, text=True).stdout
m = re.search(r"CUDA Version: (\\d+\\.\\d+)", smi); cuda_ver = m.group(1) if m else "12.2"
print("driver CUDA:", cuda_ver)
subprocess.run(f'CONDA_OVERRIDE_CUDA={cuda_ver} mamba install -y -c conda-forge '
               f'"cuda-version<={cuda_ver}" openmm', shell=True, check=True)
import openmm
print("OpenMM", openmm.version.version, "| platforms:",
      [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())])"""),
    md("### Cell 3 — write embedded pre-baked systems + run script"),
    code("import base64, tarfile, io, os\n"
         "os.makedirs('prebaked', exist_ok=True)\n"
         "PREBAKED_B64 = \"\"\"" + b64 + "\"\"\"\n"
         "tarfile.open(fileobj=io.BytesIO(base64.b64decode(PREBAKED_B64))).extractall('prebaked')\n"
         "print('prebaked:', sorted(os.listdir('prebaked')))"),
    code("RUN = r'''" + runscript + "'''\n"
         "open('run_prebaked.py','w').write(RUN); print('wrote run_prebaked.py')"),
    md("### Cell 4 — run production (both complexes). Resumable; re-run to continue if the runtime drops."),
    code("""import os
os.environ['PROD_NS'] = '3'      # bump to 10 for a fuller run
!PROD_NS=$PROD_NS python run_prebaked.py wt mut"""),
    md("### Cell 5 — zip + download"),
    code("""import shutil
shutil.make_archive('md_results', 'zip', 'md'); print('md_results.zip ready')
try:
    from google.colab import files; files.download('md_results.zip')
except Exception:
    print('Not on Colab — grab md_results.zip from the file browser (Kaggle: /kaggle/working).')"""),
]
nb = {"cells": cells, "metadata": {"accelerator": "GPU",
      "colab": {"provenance": [], "gpuType": "T4"},
      "kernelspec": {"name": "python3", "display_name": "Python 3"},
      "language_info": {"name": "python"}}, "nbformat": 4, "nbformat_minor": 0}
out = f"{HERE}/dhps_md_prebaked.ipynb"; json.dump(nb, open(out, "w"), indent=1)
print("wrote", out, os.path.getsize(out) // 1024, "KB")
