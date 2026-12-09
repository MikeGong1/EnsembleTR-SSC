"""Regression cases for original-style grouping in complete local windows."""
from types import SimpleNamespace as NS
from unittest.mock import patch
from ensembletr import vcfio


class Cluster:
    def __init__(self, members, reference, motif, samples):
        self.record_objs, self.motif = members, motif

    def AppendRecordObject(self, record, motif):
        self.record_objs.append(record)
        self.motif = motif


def clusters(entries, stream=False):
    records = [NS(vcf_type=caller, pos=start, motif=motif, end=end,
                  cyvcf2_record=NS(CHROM="chr1", POS=start - (caller == 'E')))
               for caller, start, end, motif in entries]
    reader = vcfio.Readers.__new__(vcfio.Readers)
    reader.samples, reader.ref_genome = [], None
    with patch.object(vcfio.recordcluster, "RecordCluster", Cluster):
        if not stream:
            groups = list(reader._cluster_window(records))
        else:
            reader.vcfwrappers, reader.current_tr_records = [], []
            for caller in dict.fromkeys(r.vcf_type for r in records):
                raw = [r.cyvcf2_record for r in records if r.vcf_type == caller]
                raw.sort(key=lambda r: r.POS)

                class VCF:
                    samples = []

                    def __iter__(self):
                        return iter(self.records)

                vcf = VCF()
                vcf.records = raw[1:]
                reader.vcfwrappers.append(NS(vcfreader=vcf, vcftype=caller))
                reader.current_tr_records.append(NS(vcfrecord=raw[0]))
            by_raw = {id(r.cyvcf2_record): r for r in records}
            with patch.object(vcfio.utils, "GetContigs", return_value=["chr1"]), \
                 patch.object(vcfio.recordcluster, "RecordObj",
                              side_effect=lambda raw, *_: by_raw[id(raw)]):
                groups = list(reader.clusters())
    result = [tuple(sorted(records.index(r) for r in c.record_objs)) for c in groups]
    assert sorted(i for g in result for i in g) == list(range(len(records)))
    assert all(len({records[i].vcf_type for i in g}) == len(g) for g in result)
    return result


def test_neighbor_does_not_hide_compatible_locus():
    assert clusters([('G', 2, 10, 'A'), ('G', 10, 18, 'AG'),
                     ('E', 10, 18, 'GA')], stream=True) == [(0,), (1, 2)]


def test_competing_records_follow_genomic_order():
    assert clusters([('G', 4, 14, 'AG'), ('G', 6, 16, 'AG'),
                     ('E', 5, 15, 'AG')]) == [(0, 2), (1,)]


def test_exact_interval_does_not_override_original_grouping():
    assert clusters([('G', 4, 14, 'AG'), ('G', 6, 16, 'AG'),
                     ('E', 6, 16, 'AG')]) == [(0, 2), (1,)]


def test_iupac_and_same_motif_bridge():
    assert clusters([('G', 2, 5, 'CCG'), ('E', 4, 9, 'NGC'),
                     ('H', 8, 13, 'CCG')]) == [(0, 1, 2)]
    assert clusters([('G', 2, 5, 'CCG'), ('E', 3, 5, 'NGC')]) == [(0, 1)]


def test_different_motif_can_bridge_window():
    assert clusters([('H', 2, 30, 'AT'), ('G', 3, 6, 'AG'),
                     ('E', 24, 29, 'AG')], stream=True) == [(0,), (1, 2)]


def test_adjacent_and_separate_windows():
    assert clusters([('H', 22, 55, 'AC'), ('G', 56, 67, 'CA')],
                    stream=True) == [(0, 1)]
    assert clusters([('H', 22, 55, 'AC'), ('G', 57, 67, 'CA')],
                    stream=True) == [(0,), (1,)]
    assert clusters([('H', 22, 55, 'AC'), ('G', 56, 67, 'AG')],
                    stream=True) == [(0,), (1,)]
    assert clusters([('G', 22, 55, 'AC'), ('G', 56, 67, 'CA')],
                    stream=True) == [(0,), (1,)]


def test_eh_anchor_can_put_one_base_gap_in_same_window():
    assert clusters([('G', 22, 55, 'AC'), ('E', 57, 67, 'CA')],
                    stream=True) == [(0, 1)]


def test_multiple_callers_and_same_caller_records():
    assert clusters([('G', 2, 5, 'AC'), ('E', 6, 9, 'AC'),
                     ('G', 10, 12, 'AC')]) == [(0, 1), (2,)]
    assert clusters([('G', 2, 5, 'AC'), ('E', 6, 9, 'AC'),
                     ('H', 10, 12, 'AC')]) == [(0, 1, 2)]


def test_chr2_competing_gangstr_example():
    assert clusters([('H', 536, 556, 'AG'), ('G', 536, 551, 'AG'),
                     ('E', 553, 564, 'AG'), ('G', 553, 564, 'AG')],
                    stream=True) == [(0, 1, 2), (3,)]
