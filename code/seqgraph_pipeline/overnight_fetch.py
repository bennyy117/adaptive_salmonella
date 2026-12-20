"""Fetch public raw AST and DHPS across the full existing external cohort, label-blind.

Normal documented POST API requests, cached individually; one-second spacing.
No genome is selected based on its phenotype or an unexplained-resistance label.
"""
from overnight_common import *
from urllib.request import Request, urlopen
from urllib.parse import quote
import hashlib
import time

CACHE = DATA / "bvbrc_current"
CACHE.mkdir(exist_ok=True)
API = "https://www.bv-brc.org/api"


def query(endpoint, body, filename):
    path = CACHE / filename
    if path.exists():
        return json.loads(path.read_text())
    for attempt in range(3):
        try:
            request = Request(API + "/" + endpoint + "/", data=body.encode(), method="POST",
                              headers={"Accept": "application/json", "Content-Type": "application/x-www-form-urlencoded",
                                       "User-Agent": "salmonella-gr1-research/1.0"})
            with urlopen(request, timeout=90) as response:
                value = json.load(response)
            if not isinstance(value, list):
                raise ValueError(f"Expected list from {endpoint}")
            if len(value) >= 10000:
                raise ValueError("Result limit reached; do not silently truncate")
            temporary = path.with_suffix(".part")
            temporary.write_text(json.dumps(value))
            temporary.replace(path)
            time.sleep(1)
            return value
        except Exception:
            if attempt == 2:
                raise
            time.sleep(3 + attempt)
    raise RuntimeError(endpoint)


def run():
    cohort = pd.read_csv(ROOT / "results/seqgraph_data/external_determ.csv", index_col=0, dtype={0: str}).index.tolist()
    raw, features, sequences = [], [], []
    start = time.time()
    for i in range(0, len(cohort), 40):
        ids = ",".join(cohort[i:i+40])
        raw.extend(query("genome_amr", f"in(genome_id,({ids}))&select(genome_id,antibiotic,measurement,measurement_unit,laboratory_typing_method,resistant_phenotype)&limit(10000)", f"ast_{i:04d}.json"))
        print("AST", i+len(cohort[i:i+40]), "of", len(cohort), "records", len(raw), flush=True)
    json_save(CACHE / "raw_ast.json", raw)
    product = quote('"Dihydropteroate synthase"')
    for i in range(0, len(cohort), 40):
        ids = ",".join(cohort[i:i+40])
        features.extend(query("genome_feature", f"and(in(genome_id,({ids})),eq(product,{product}))&select(genome_id,patric_id,aa_sequence_md5,product)&limit(10000)", f"dhps_{i:04d}.json"))
        print("DHPS", i+len(cohort[i:i+40]), "of", len(cohort), "features", len(features), flush=True)
    md5s = sorted({r["aa_sequence_md5"] for r in features if r.get("aa_sequence_md5")})
    for i in range(0, len(md5s), 50):
        subset = ",".join(md5s[i:i+50])
        sequences.extend(query("feature_sequence", f"in(md5,({subset}))&select(md5,sequence)&limit(10000)", f"seq_{i:04d}.json"))
    json_save(CACHE / "dhps_features.json", features)
    json_save(CACHE / "dhps_sequences.json", sequences)
    download("https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest/AMRProt.fa", DATA / "AMRProt_current.fa")
    # A current release is snapshotted with content hash; not misrepresented as a pinned old DB.
    download("https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest/version.txt", DATA / "AMRProt_current_version.txt")
    dest = OUT / "external_current"
    dest.mkdir(exist_ok=True)
    files = [CACHE / n for n in ["raw_ast.json", "dhps_features.json", "dhps_sequences.json"]] + [DATA / "AMRProt_current.fa"]
    json_save(dest / "fetch_manifest.json", dict(fetched_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                                                 n_cohort=len(cohort), n_raw_ast=len(raw), n_dhps_features=len(features),
                                                 n_unique_md5=len(md5s), n_sequences=len(sequences),
                                                 amrfinder_db_version=(DATA / "AMRProt_current_version.txt").read_text().strip(),
                                                 elapsed=time.time()-start,
                                                 sha256={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}))


if __name__ == "__main__":
    run()
