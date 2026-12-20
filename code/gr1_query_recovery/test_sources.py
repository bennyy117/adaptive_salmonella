import unittest
import numpy as np
from gff import attributes, parse_records
from source_lookup import choose_source


def line(kind, attrs, start=1, end=120):
    return '\t'.join(['contig', 'src', kind, str(start), str(end), '.', '+', '0', attrs])


class SourceTests(unittest.TestCase):
    def test_attribute_lists_split_before_percent_decoding(self):
        self.assertEqual(attributes('gene_synonym=one%2Ctwo,three')['gene_synonym'], ['one,two', 'three'])

    def test_gene_parent_synonym_reaches_correct_cds_and_fasta(self):
        gff = '\n'.join([line('gene', 'ID=g1;gene=current;gene_synonym=old;locus_tag=TAG_1'),
                          line('CDS', 'ID=c1;Parent=g1;protein_id=P1;locus_tag=TAG_1')])
        records, owners, _ = parse_records(gff, {'P1': 'M'*40})
        self.assertEqual(records[0]['issues'], [])
        self.assertIn('old', records[0]['aliases'])
        self.assertEqual(len(owners['old']), 1)
        self.assertEqual(records[0]['literal_locus_tags'], ['TAG_1'])

    def test_same_protein_accession_at_two_loci_stays_ambiguous(self):
        gff = '\n'.join([line('gene', 'ID=g1;gene=shared'), line('gene', 'ID=g2;gene=shared', 200, 320),
                          line('CDS', 'ID=c1;Parent=g1;protein_id=P1'),
                          line('CDS', 'ID=c2;Parent=g2;protein_id=P1', 200, 320)])
        records, owners, _ = parse_records(gff, {'P1': 'M'*40})
        self.assertEqual(len(records), 2)
        self.assertEqual(len(owners['shared']), 2)

    def test_parent_pseudogene_and_internal_stop_are_rejected(self):
        gff = '\n'.join([line('gene', 'ID=g1;gene=bad;pseudo=true'),
                          line('CDS', 'ID=c1;Parent=g1;protein_id=P1')])
        records, _, _ = parse_records(gff, {'P1': 'M'*20+'*'+'A'*20})
        self.assertIn('pseudo', records[0]['issues'])
        self.assertIn('invalid_sequence', records[0]['issues'])

    def test_owner_must_match_exact_source_version_and_presence(self):
        summary = {'result': {'uids': ['1'], '1': {'assemblyaccession': 'GCA_000001.2',
                                                  'synonym': {'genbank': 'GCA_000001.2'}}}}
        accession, _ = choose_source(summary, 'gene', {'GCA_000001.1': 0}, np.ones((1, 1)), 0)
        self.assertIsNone(accession)
        accession, _ = choose_source(summary, 'gene', {'GCA_000001.2': 0}, np.zeros((1, 1)), 0)
        self.assertIsNone(accession)
        accession, _ = choose_source(summary, 'gene', {'GCA_000001.2': 0}, np.ones((1, 1)), 0)
        self.assertEqual(accession, 'GCA_000001.2')


if __name__ == '__main__':
    unittest.main()
