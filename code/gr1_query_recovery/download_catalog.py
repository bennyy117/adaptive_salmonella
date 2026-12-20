"""Download the bounded, pinned NCBI catalog snapshot; no sequence search."""
import json
from source_lookup import Cache, RAW, OUT, sha256

VERSION = '2026-10-29.1'
BASE = 'https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/4.2/'+VERSION+'/'
FILES = ['version.txt', 'database_format_version.txt', 'AMRProt.fa', 'ReferenceGeneCatalog.txt',
         'AMRProt-mutation.tsv', 'AMRProt-susceptible.tsv', 'AMRProt-suppress.tsv']


def run():
    if not (OUT / 'CATALOG_PLAN.md').exists() or (OUT / 'catalog_download.json').exists():
        raise ValueError('Plan required and download manifest must be new')
    cache = Cache()
    dest = RAW / 'catalog' / VERSION
    for name in FILES:
        content = cache.get(BASE+name, dest / name)
        print(name, len(content), flush=True)
    if (dest / 'version.txt').read_text().strip() != VERSION:
        raise ValueError('Pinned release version mismatch')
    if (dest / 'database_format_version.txt').read_text().strip() != '4.2.0':
        raise ValueError('Unexpected catalog format')
    # A second fetch of the pinned version verifies the endpoint itself, rather
    # than the local cache, still identifies the same immutable release.
    from urllib.request import Request, urlopen
    with urlopen(Request(BASE+'version.txt', headers={'User-Agent': 'salmonella-query-recovery/1.0'}), timeout=20) as r:
        after = r.read(100).decode().strip()
    if after != VERSION:
        raise ValueError('Release changed during snapshot')
    result = dict(version=VERSION, base_url=BASE, plan_sha256=sha256(OUT / 'CATALOG_PLAN.md'),
                  files={name: dict(bytes=(dest / name).stat().st_size, sha256=sha256(dest / name)) for name in FILES},
                  http_provenance=cache.log)
    (OUT / 'catalog_download.json').write_text(json.dumps(result, indent=2))
    print('Pinned catalog downloaded', VERSION, flush=True)


if __name__ == '__main__':
    run()
