"""Buoc 0 dot HAU: tai 179 trinh tu protein RefSeq (NDARO) tu NCBI E-utilities
va SMILES chuan cua 20 khang sinh tu PubChem REST API, luu kem SHA-256 provenance.

Khong doc nhan MIC hay ket qua nao o buoc nay.
"""
import hashlib
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import hal_allele as HA

OUT = ROOT / "results/mic_bpe_graph_20270224"
OUT.mkdir(parents=True, exist_ok=True)

# 10 thuoc nghien cuu (tach amoxicillin/clavulanic acid thanh 2 thanh phan de ghep SMILES '.')
# cong 10 khang sinh cung/can lop de huan luyen tu vung BPE hoa hoc phong phu hon.
DRUGS = [
    ("amoxicillin", "amoxicillin", True),
    ("clavulanic acid", "clavulanic acid", True),
    ("cefoxitin", "cefoxitin", True),
    ("chloramphenicol", "chloramphenicol", True),
    ("ciprofloxacin", "ciprofloxacin", True),
    ("gentamicin", "gentamicin C1", True),
    ("nalidixic acid", "nalidixic acid", True),
    ("sulfisoxazole", "sulfisoxazole", True),
    ("azithromycin", "azithromycin", True),
    ("streptomycin", "streptomycin", True),
    ("ceftiofur", "ceftiofur", True),
    # 10 khang sinh bo sung cho tu vung BPE hoa hoc (khong dung trong nhan MIC 7 thuoc)
    ("ampicillin", "ampicillin", False),
    ("ceftriaxone", "ceftriaxone", False),
    ("cefotaxime", "cefotaxime", False),
    ("meropenem", "meropenem", False),
    ("tetracycline", "tetracycline", False),
    ("trimethoprim", "trimethoprim", False),
    ("sulfamethoxazole", "sulfamethoxazole", False),
    ("kanamycin", "kanamycin A", False),
    ("florfenicol", "florfenicol", False),
    ("levofloxacin", "levofloxacin", False),
]


def http_get(url, tries=4, timeout=30):
    req = urllib.request.Request(url, headers={"User-Agent": "adaptive_salmonella_research/1.0"})
    for k in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode("utf-8")
        except Exception as e:
            if k == tries - 1:
                raise
            time.sleep(1.5 * (k + 1))


def fetch_ncbi_proteins(accs):
    seqs = {}
    batch = 50
    for i in range(0, len(accs), batch):
        chunk = accs[i:i + batch]
        url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            f"?db=protein&id={','.join(chunk)}&rettype=fasta&retmode=text"
        )
        txt = http_get(url)
        cur_id, buf = None, []
        for line in txt.splitlines():
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    seqs[cur_id] = "".join(buf)
                cur_id = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
        if cur_id is not None:
            seqs[cur_id] = "".join(buf)
        time.sleep(0.4)
    return seqs


def fetch_pubchem_smiles():
    rows = []
    for name, query, is_study in DRUGS:
        q = urllib.parse.quote(query)
        url = (
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}"
            "/property/CanonicalSMILES,ConnectivitySMILES,IsomericSMILES,MolecularFormula,MolecularWeight/JSON"
        )
        raw = http_get(url)
        props = json.loads(raw)["PropertyTable"]["Properties"][0]
        smi = (
            props.get("CanonicalSMILES")
            or props.get("ConnectivitySMILES")
            or props.get("IsomericSMILES")
        )
        rows.append(dict(
            drug=name, query=query, is_study=int(is_study),
            cid=props.get("CID"), smiles=smi,
            formula=props.get("MolecularFormula"), mw=props.get("MolecularWeight"),
        ))
        time.sleep(0.25)
    df = pd.DataFrame(rows)
    # Them dong hop chat amoxicillin/clavulanic acid (ghep bang dau '.' theo chuan SMILES)
    s_amx = df.loc[df.drug == "amoxicillin", "smiles"].iloc[0]
    s_cla = df.loc[df.drug == "clavulanic acid", "smiles"].iloc[0]
    comb = pd.DataFrame([dict(
        drug="amoxicillin/clavulanic acid", query="amoxicillin + clavulanic acid",
        is_study=1, cid=-1, smiles=f"{s_amx}.{s_cla}", formula="C16H19N3O5S.C8H9NO5",
        mw=round(float(df.loc[df.drug == "amoxicillin", "mw"].iloc[0])
                 + float(df.loc[df.drug == "clavulanic acid", "mw"].iloc[0]), 2),
    )])
    return pd.concat([df, comb], ignore_index=True)


def main():
    sp = pd.read_csv(
        ROOT / "results/mic_kiem_dinh_ngoai_20270221/hag_sp_gene_ndaro.csv",
        dtype={"genome_id": str},
    )
    sp["kh"] = HA.ky_hieu(sp)
    accs = sorted(sp.source_id.dropna().unique().tolist())
    fasta_path = OUT / "ndaro_179_proteins.fasta"
    if fasta_path.exists():
        seqs = {}
        cur_id, buf = None, []
        for line in fasta_path.read_text(encoding="utf-8").splitlines():
            if line.startswith(">"):
                if cur_id is not None:
                    seqs[cur_id] = "".join(buf)
                cur_id, buf = line[1:].split()[0], []
            elif line.strip():
                buf.append(line.strip())
        if cur_id is not None:
            seqs[cur_id] = "".join(buf)
        missing = [a for a in accs if a not in seqs]
        print(f"Dung cache {len(seqs)}/{len(accs)} protein tu {fasta_path}", flush=True)
    else:
        print(f"Tai {len(accs)} protein RefSeq tu NCBI E-utilities...", flush=True)
        seqs = fetch_ncbi_proteins(accs)
        missing = [a for a in accs if a not in seqs]
        print(f"Da tai {len(seqs)}/{len(accs)} protein (thieu: {missing})", flush=True)
        with open(fasta_path, "w", encoding="utf-8") as fh:
            for a in accs:
                if a in seqs:
                    fh.write(f">{a}\n{seqs[a]}\n")

    # Luu bang meta cho tung protein accession (khong dung nhan MIC)
    ext = pd.read_csv(ROOT / "results/mic_ghep_ngoai_20270222/hal_theo_bo_gen.csv",
                      dtype={"genome_id": str})
    import hag_chay as HC
    coh_lab, _ = HC.huan_luyen(None)
    tr_ids = set(coh_lab.genome_id.astype(str).unique())
    moi_ids = set(ext[ext.tap == "moi"].genome_id.unique())
    dc_ids = set(ext[ext.tap == "doi_chung"].genome_id.unique())

    meta_rows = []
    for a in accs:
        sub = sp[sp.source_id == a]
        g_tr = len(set(sub.genome_id) & tr_ids)
        g_moi = len(set(sub.genome_id) & moi_ids)
        g_dc = len(set(sub.genome_id) & dc_ids)
        kh = sub.kh.dropna().mode()
        kh_s = kh.iloc[0] if len(kh) else ""
        prod = sub["product"].dropna().iloc[0] if sub["product"].notna().any() else ""
        seq = seqs.get(a, "")
        meta_rows.append(dict(
            source_id=a, ky_hieu=kh_s, aa_len=len(seq),
            n_train_1677=g_tr, n_unseen10=g_moi, n_ctrl3=g_dc,
            product=prod,
        ))
    meta_df = pd.DataFrame(meta_rows)
    meta_path = OUT / "ndaro_179_meta.csv"
    meta_df.to_csv(meta_path, index=False)

    print("Tai SMILES chuan tu PubChem REST API...", flush=True)
    smi_df = fetch_pubchem_smiles()
    smi_path = OUT / "drug_smiles.csv"
    smi_df.to_csv(smi_path, index=False)
    print(f"Da ghi {len(smi_df)} thuoc vao {smi_path}", flush=True)

    prov = dict(
        timestamp=time.strftime("%Y-%m-%d %H:%M:%S %z"),
        n_proteins_requested=len(accs),
        n_proteins_fetched=len(seqs),
        missing_proteins=missing,
        n_drugs=len(smi_df),
        sha256={
            "ndaro_179_proteins.fasta": hashlib.sha256(fasta_path.read_bytes()).hexdigest(),
            "ndaro_179_meta.csv": hashlib.sha256(meta_path.read_bytes()).hexdigest(),
            "drug_smiles.csv": hashlib.sha256(smi_path.read_bytes()).hexdigest(),
        },
    )
    (OUT / "provenance.json").write_text(json.dumps(prov, indent=2), encoding="utf-8")
    print("Hoan tat buoc 0:", json.dumps({k: v for k, v in prov.items() if k != "sha256"}))


if __name__ == "__main__":
    main()
