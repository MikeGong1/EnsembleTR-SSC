from types import SimpleNamespace as NS

from ensembletr.recordcluster import RecordResolver


def test_only_called_genotypes_contribute_alts():
    resolver = RecordResolver.__new__(RecordResolver)
    resolver.record_cluster = NS(motif="AC")
    resolver.ref, resolver.alts = "AC", []
    resolver.sample_to_info, resolver.empty_call = {}, {}

    def allele(index, seq):
        return NS(al_idx=index, allele_sequence=seq, exp_flag=False)

    ref, shared, unused, other, empty = (allele(i, s) for i, s in enumerate(
        ("AC", "ACAC", "ACACAC", "AT", "")))
    resolver.resolved_prealleles = {
        "missing_first": [empty, shared], "missing_last": [unused, empty],
        "valid_other": [ref, other], "valid_shared": [shared, shared], "nocall": []}
    resolver.update()
    assert resolver.alts == ["ACAC", "AT"]
    assert resolver.GetSampleGT("valid_other") == "0/2"
    assert resolver.GetSampleGT("valid_shared") == "1/1"
    for sample in ("missing_first", "missing_last", "nocall"):
        assert resolver.GetSampleGT(sample) == resolver.GetSampleNCOPY(sample) == "."

    resolver.resolved_prealleles = {"ref_only": [ref, ref], "missing": [unused, empty]}
    resolver.update()
    assert resolver.alts == [] and resolver.GetSampleGT("ref_only") == "0/0"
