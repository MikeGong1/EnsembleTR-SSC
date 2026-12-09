from types import SimpleNamespace

from ensembletr.recordcluster import RecordResolver


def test_ncopy_uses_final_gt_alleles():
    resolver = RecordResolver.__new__(RecordResolver)
    resolver.record_cluster = SimpleNamespace(motif="CAG")
    resolver.ref = "CAGCAGCA"
    resolver.alts = []
    resolver.sample_to_info = {}
    resolver.empty_call = {}
    # A caller-specific reference may differ from the reference emitted for GT=0.
    ref = SimpleNamespace(al_idx=0, reference_sequence="CAGCAG", allele_sequence="CAGCAG",
                          exp_flag=False, reference_ncopy=2.0, allele_ncopy=2.0)
    alt = SimpleNamespace(al_idx=1, reference_sequence=resolver.ref, allele_sequence="CAGCAGCAGCA",
                          exp_flag=True, reference_ncopy=2.0, allele_ncopy=3.0)
    resolver.resolved_prealleles = {"called": [alt, ref], "missing": []}
    resolver.update()

    fields = resolver.sample_to_info["called"]
    assert (fields["GT"], fields["GB"], fields["EXP"]) == ("1/0", "3/0", "1/0")
    assert fields["NCOPY"] == "3.67,2.67"
    assert resolver.GetSampleNCOPY("missing") == "."
