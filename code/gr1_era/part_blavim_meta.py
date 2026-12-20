"""Hau nghiem: metadata BV-BRC cua bo gen Kentucky mang blaVIM trong doc tho (192955.369).

  /c/Python313/python.exe -P code/gr1_era/part_blavim_meta.py > results/doc_tho_20261224/part_blavim_meta_console.txt
"""
import json
import ssl
import urllib.request

ctx = ssl.create_default_context(); ctx.verify_flags &= ~ssl.VERIFY_X509_STRICT
q = ("genome/?eq(genome_id,192955.369)&select(genome_id,genome_name,isolation_source,host_name,geographic_location,collection_year,"
     "bioproject_accession,biosample_accession,sra_accession,sequencing_centers,contigs,genome_length,mlst)")
req = urllib.request.Request("https://www.bv-brc.org/api/" + q, headers={"Accept": "application/json", "User-Agent": "research-script"})
print(json.dumps(json.loads(urllib.request.urlopen(req, timeout=120, context=ctx).read()), indent=1))
