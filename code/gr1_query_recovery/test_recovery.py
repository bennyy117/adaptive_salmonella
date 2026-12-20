import unittest
import numpy as np
import pandas as pd
from gff import parse_records
from recover import select_support, classify_feature_hits, HIT_COLUMNS
from test_sources import line


class RecoveryTests(unittest.TestCase):
    def test_alias_collision_with_another_present_cluster_is_blocked(self):
        gff = '\n'.join([line('gene', 'ID=g1;gene=legacy;gene_synonym=new'),
                          line('CDS', 'ID=c1;Parent=g1;protein_id=P1')])
        records, owners, _ = parse_records(gff, {'P1': 'M'*40})
        support, audit, blocked, _ = select_support(records, owners, ['legacy', 'new'], [1, 1], {'new'}, 'GCA_1.1')
        self.assertFalse(support)
        self.assertEqual(blocked, {'new'})
        self.assertEqual(audit[0]['status'], 'co_present_feature_collision')

    def test_alias_is_usable_when_unique_and_other_cluster_is_absent(self):
        gff = '\n'.join([line('gene', 'ID=g1;gene=legacy;gene_synonym=new'),
                          line('CDS', 'ID=c1;Parent=g1;protein_id=P1')])
        records, owners, _ = parse_records(gff, {'P1': 'M'*40})
        support, _, _, _ = select_support(records, owners, ['legacy', 'new'], [0, 1], {'new'}, 'GCA_1.1')
        self.assertEqual(len(support), 1)
        self.assertEqual(support[0]['feature'], 'new')

    def test_present_feature_is_required_and_suffix_is_not_guessed(self):
        gff = '\n'.join([line('gene', 'ID=g1;gene=foo;locus_tag=TAG_123'),
                          line('CDS', 'ID=c1;Parent=g1;protein_id=P1')])
        records, owners, _ = parse_records(gff, {'P1': 'M'*40})
        support, _, _, _ = select_support(records, owners, ['foo', 'foo_1', 'TAG_123'], [0, 1, 0],
                                           {'foo', 'foo_1', 'TAG_123'}, 'GCA_1.1')
        self.assertFalse(support)

    def test_every_sequence_must_have_same_unambiguous_reference_hit(self):
        rows = [dict(query_id='q1', string_id='s1', identity=99, query_coverage=100,
                     subject_coverage=100, evalue=1e-30, bitscore=100)]
        hits = pd.DataFrame(rows)
        self.assertEqual(classify_feature_hits(['q1', 'q2'], hits)['status'], 'incomplete_sequence_consistency')
        hits = pd.DataFrame(rows+[dict(rows[0], query_id='q2', string_id='s2')])
        self.assertEqual(classify_feature_hits(['q1', 'q2'], hits)['status'], 'discordant_targets_across_sequences')
        hits = pd.DataFrame(rows+[dict(rows[0], string_id='paralog', bitscore=95)])
        self.assertEqual(classify_feature_hits(['q1'], hits)['status'], 'ambiguous_homology')
        self.assertEqual(classify_feature_hits(['q1'], pd.DataFrame(rows))['status'], 'accepted_candidate')


if __name__ == '__main__':
    unittest.main()
