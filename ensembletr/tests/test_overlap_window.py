"""Regression cases for overlapping calls from the same genotyper."""
from types import SimpleNamespace as NS
from unittest.mock import patch
from ensembletr import vcfio


def clusters(entries):
    records = [NS(vcf_type=caller, pos=start, motif=motif, end=end)
               for caller, start, end, motif in entries]

    class Cluster:
        def __init__(self, members, reference, motif, samples):
            self.record_objs, self.motif = members, motif

        def AppendRecordObject(self, record, motif):
            self.record_objs.append(record)
            self.motif = motif

    reader = NS(samples=[], ref_genome=None)
    with patch.object(vcfio.recordcluster, "RecordCluster", Cluster):
        return [tuple(records.index(r) for r in c.record_objs)
                for c in vcfio.Readers._cluster_window(reader, records)]


def test_neighbor_does_not_hide_compatible_locus():
    assert clusters([('G', 2, 10, 'A'), ('G', 10, 18, 'AG'),
                     ('E', 10, 18, 'GA')]) == [(0,), (1, 2)]


def test_two_competing_records_without_exact_match():
    assert clusters([('G', 4, 14, 'AG'), ('G', 6, 16, 'AG'),
                     ('E', 5, 15, 'AG')]) == [(0,), (2,), (1,)]


def test_unique_exact_interval_wins():
    assert clusters([('G', 4, 14, 'AG'), ('G', 6, 16, 'AG'),
                     ('E', 6, 16, 'AG')]) == [(0,), (1, 2)]


def test_no_bridge_and_iupac():
    groups = clusters([('G', 2, 5, 'CCG'), ('E', 4, 9, 'NGC'), ('H', 8, 13, 'CCG')])
    assert sorted(i for g in groups for i in g) == [0, 1, 2]
    assert all(len(g) < 3 for g in groups)
    assert clusters([('G', 2, 5, 'CCG'), ('E', 3, 5, 'NGC')]) == [(0, 1)]


def test_adjacent_closed_intervals_and_one_base_gap():
    assert clusters([('H', 22, 55, 'AC'), ('G', 56, 67, 'CA')]) == [(0, 1)]
    assert clusters([('G', 56, 67, 'CA'), ('H', 22, 55, 'AC')]) == [(1, 0)]
    assert clusters([('H', 22, 55, 'AC'), ('G', 57, 67, 'CA')]) == [(0,), (1,)]
    assert clusters([('H', 22, 55, 'AC'), ('G', 56, 67, 'AG')]) == [(0,), (1,)]
    assert clusters([('G', 22, 55, 'AC'), ('G', 56, 67, 'CA')]) == [(0,), (1,)]


def test_adjacent_competitors_stay_separate_and_do_not_bridge():
    assert clusters([('G', 2, 5, 'AC'), ('E', 6, 9, 'AC'),
                     ('G', 10, 12, 'AC')]) == [(0,), (1,), (2,)]
    groups = clusters([('G', 2, 5, 'AC'), ('E', 6, 9, 'AC'), ('H', 10, 12, 'AC')])
    assert all(len(group) < 3 for group in groups)
    assert sorted(i for group in groups for i in group) == [0, 1, 2]
