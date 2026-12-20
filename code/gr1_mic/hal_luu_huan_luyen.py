"""Dot HAL: luu danh sach bo gen huan luyen cohort da dung de do kappa (hal_allele.py), de verify_hal.py
tinh lai doc lap. Chi doc du lieu, khong khop gi.

  /c/Python313/python.exe code/gr1_mic/hal_luu_huan_luyen.py
"""
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import hag_chay as HC                                    # noqa: E402
import hal_allele as AL                                  # noqa: E402

OUT = ROOT / "results/mic_ghep_ngoai_20270222"
lab, _ = HC.huan_luyen(None)
lab = lab[lab.antibiotic.isin(AL.MA)]
hoi = set(pd.read_csv(ROOT / "results/mic_kiem_dinh_ngoai_20270221/hag_sp_gene_da_hoi.csv", dtype=str).genome_id)
tr = sorted(set(lab.genome_id.astype(str)) & hoi)
sv = lab.drop_duplicates("genome_id").set_index(lab.drop_duplicates("genome_id").genome_id.astype(str)).serovar
pd.DataFrame(dict(genome_id=tr, serovar=[sv[g] for g in tr])).to_csv(OUT / "hal_bo_gen_huan_luyen.csv", index=False)
print(len(tr))
