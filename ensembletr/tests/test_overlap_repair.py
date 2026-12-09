import io
from types import SimpleNamespace as NS
import pytest
from ensembletr import overlap_repair as repair


def line(pos, end, methods="0|0|0|1", motif="AG", chrom="chr1", sample="0/0:0/0"):
    return (f"{chrom}\t{pos}\t.\t{'A' * (end-pos+1)}\t.\t.\t.\t"
            f"START={pos};END={end};RU={motif};METHODS={methods}\tGT:GB\t{sample}\n")


def rows(*lines):
    return [repair.Row.parse(s) for s in lines]


def source(caller, pos, end, motif="AG"):
    return NS(vcf_type=caller, pos=pos, end=end, motif=motif)


def test_overlap_not_adjacency_and_transitive():
    data = [line(1, 5), line(5, 8), line(8, 11), line(12, 14), line(1, 6, chrom="chr2")]
    assert [len(g) for g in repair.overlap_components(data)] == [3, 1, 1]


def test_nonoverlapping_lines_verbatim_and_only_target_replaced():
    left, a, b, right = line(1, 2), line(10, 15), line(14, 18), line(19, 20)
    combined = line(10, 18, "0|1|0|1")
    called = []

    def merge(old):
        called.append([r.line for r in old])
        return [combined]

    out, audit = io.StringIO(), io.StringIO()
    repair.repair_records([left, a, b, right], out, audit, merge)
    assert called == [[a, b]]
    assert out.getvalue() == left + combined + right
    assert "\t2\t1\trepaired\t" in audit.getvalue()


@pytest.mark.parametrize("replacement", [[], [line(9, 18)], [line(10, 15), line(14, 18)]])
def test_unsafe_or_no_reduction_preserves_original(replacement):
    a, b = line(10, 15), line(14, 18)
    out, audit = io.StringIO(), io.StringIO()
    repair.repair_records([a, b], out, audit, lambda _: replacement)
    assert out.getvalue() == a + b
    assert "\t2\t2\tretained\t" in audit.getvalue()


def test_source_matching_and_whole_locus_merge():
    old = rows(line(10, 15, "0|0|0|1"), line(14, 18, "0|1|0|0"))
    a, b = source(3, 10, 15), source(1, 14, 18)
    m = repair.match_sources(old, [a, b], lambda r: r.vcf_type, lambda a, b: a == b)
    assert m == {id(a): 0, id(b): 1}
    group = NS(record_objs=[a, b])
    assert repair.coalesced_groups(old, [group], m) == [(group, {0, 1})]
    with pytest.raises(repair.Unresolved, match="counts"):
        repair.match_sources(old, [a], lambda r: r.vcf_type, lambda a, b: a == b)


def test_duplicate_caller_and_split_are_rejected():
    a, b, c = source(3, 10, 15), source(1, 10, 15), source(3, 14, 18)
    old = rows(line(10, 15, "0|1|0|1"), line(14, 18))
    m = {id(a): 0, id(b): 0, id(c): 1}
    with pytest.raises(repair.Unresolved, match="caller"):
        repair.coalesced_groups(old, [NS(record_objs=[a, b, c])], m)
    with pytest.raises(repair.Unresolved, match="split"):
        repair.coalesced_groups(old, [NS(record_objs=[a]), NS(record_objs=[b, c])], m)


def test_ambiguous_source_assignment_is_rejected():
    old = rows(line(10, 20), line(10, 20))
    records = [source(3, 11, 15), source(3, 16, 19)]
    with pytest.raises(repair.Unresolved, match="ambiguous"):
        repair.match_sources(old, records, lambda r: r.vcf_type, lambda a, b: a == b)


def test_counts_recomputed_from_gt():
    raw = "chr1\t10\t.\tAG\tAGAG\t.\t.\tRU=AG\tGT:GB\t0/1:0/2\t1/1:2/2\t.\n"
    result = repair.add_counts(raw, {"AC", "AN", "AF"}, 3)
    assert "RU=AG;AN=4;AC=3;AF=0.75\t" in result


def test_unsorted_baseline_fails():
    with pytest.raises(ValueError, match="sorted"):
        list(repair.overlap_components([line(10, 15), line(9, 14)]))
