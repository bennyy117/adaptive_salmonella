"""Literal GFF parent/alias parsing with explicit CDS-locus provenance."""
from collections import defaultdict
import hashlib
from urllib.parse import unquote
import zipfile

ALIAS_FIELDS = ["gene", "locus_tag", "old_locus_tag", "gene_synonym", "Alias"]


def attributes(raw):
    result = {}
    for item in raw.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            result[key] = [unquote(v).strip() for v in value.split(",") if v.strip()]
    return result


def read_archive(path, accession):
    with zipfile.ZipFile(path) as z:
        if z.testzip() is not None:
            raise ValueError("Corrupt archive")
        expected = "/"+accession+"/"
        gffs = [n for n in z.namelist() if expected in n and n.endswith("/genomic.gff")]
        fastas = [n for n in z.namelist() if expected in n and n.endswith("/protein.faa")]
        if len(gffs) != 1 or len(fastas) != 1:
            raise ValueError("Expected one GFF and FASTA for exact assembly version")
        gff = z.read(gffs[0]).decode()
        fasta = z.read(fastas[0]).decode()
    proteins, name, lines = {}, None, []
    for line in fasta.splitlines()+[">"]:
        if line.startswith(">"):
            if name is not None:
                sequence = "".join(lines).rstrip("*").upper()
                if name in proteins:
                    raise ValueError("Duplicate protein FASTA accession")
                proteins[name] = sequence
            name = line[1:].split()[0] if line[1:].strip() else None
            lines = []
        else:
            lines.append(line.strip())
    return gff, proteins


def parse_records(gff, proteins):
    rows, by_id, cds_rows = [], defaultdict(list), defaultdict(list)
    for number, line in enumerate(gff.splitlines(), 1):
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 9:
            continue
        attrs = attributes(fields[8])
        row = dict(seqid=fields[0], kind=fields[2], start=int(fields[3]),
                   end=int(fields[4]), strand=fields[6], attrs=attrs, line=number)
        rows.append(row)
        ids = attrs.get("ID", [])
        if len(ids) == 1:
            by_id[ids[0]].append(row)
            if row["kind"] == "CDS":
                cds_rows[(row["seqid"], ids[0])].append(row)
    alias_loci = defaultdict(set)
    for row in rows:
        if row["kind"] != "gene":
            continue
        ids = row["attrs"].get("ID", [])
        if len(ids) != 1:
            continue
        owner = row["seqid"]+":gene:"+ids[0]
        for field in ALIAS_FIELDS:
            for alias in row["attrs"].get(field, []):
                alias_loci[alias].add(owner)
    records = []
    for (seqid, cds_id), segments in cds_rows.items():
        parents, visited, ancestors, invalid = [], set(), [], False
        for row in segments:
            parents.extend(row["attrs"].get("Parent", []))
        # Follow the actual parent graph. A repeated ancestor through two paths
        # is harmless; a cycle back to this CDS is not.
        queue = [(pid, frozenset([cds_id])) for pid in parents]
        while queue:
            parent, path = queue.pop()
            if parent in path:
                invalid = True
                break
            if parent in visited:
                continue
            visited.add(parent)
            candidates = by_id.get(parent, [])
            if not candidates:
                invalid = True
                continue
            for ancestor in candidates:
                if ancestor["seqid"] != seqid:
                    invalid = True
                ancestors.append(ancestor)
                queue.extend((pid, path | {parent}) for pid in ancestor["attrs"].get("Parent", []))
        genes = [row for row in ancestors if row["kind"] == "gene"]
        gene_owners = {seqid+":gene:"+row["attrs"]["ID"][0] for row in genes}
        aliases = defaultdict(set)
        for row in segments+genes:
            for field in ALIAS_FIELDS:
                for alias in row["attrs"].get(field, []):
                    aliases[alias].add(row["kind"]+"."+field)
        owner = next(iter(gene_owners)) if len(gene_owners) == 1 else seqid+":CDS:"+cds_id
        for alias in aliases:
            alias_loci[alias].add(owner)
        pids = {p for row in segments for p in row["attrs"].get("protein_id", [])}
        issues = []
        if invalid:
            issues.append("invalid_parent_chain")
        if len(pids) != 1:
            issues.append("missing_or_multiple_protein_ids")
        pid = next(iter(pids)) if len(pids) == 1 else ""
        sequence = proteins.get(pid, "")
        if pid not in proteins:
            issues.append("protein_not_in_fasta")
        for row in segments+genes:
            attrs = row["attrs"]
            if "true" in attrs.get("pseudo", []) or any("pseudogene" in v for v in attrs.get("gene_biotype", [])):
                issues.append("pseudo")
        if len(sequence) < 30:
            issues.append("short_sequence")
        if "*" in sequence or (sequence and not sequence.isalpha()):
            issues.append("invalid_sequence")
        records.append(dict(cds_key=seqid+":"+cds_id, seqid=seqid,
                            cds_id=cds_id, gene_ids=sorted(gene_owners),
                            protein_id=pid, sequence=sequence,
                            sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),
                            aliases={k: sorted(v) for k, v in aliases.items()},
                            literal_locus_tags=sorted({tag for row in segments+genes
                                                       for tag in row['attrs'].get('locus_tag', [])}),
                            partial=any("true" in row["attrs"].get("partial", []) for row in segments+genes),
                            issues=sorted(set(issues))))
    return records, dict(alias_loci), rows
