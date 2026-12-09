import io
import ensembletr
from types import SimpleNamespace as NS
import pytest
from ensembletr import overlap_repair as repair


def line(pos, end, methods="0|0|0|1", motif="AG", chrom="chr1", sample="0/0:0/0"):
    return (f"{chrom}\t{pos}\t.\t{'A' * (end-pos+1)}\t.\t.\t.\t"
            f"START={pos};END={end};RU={motif};METHODS={methods}\tGT:GB\t{sample}\n")


def rows(*lines):
    return [repair.Row.parse(s) for s in lines]


def source(caller, pos, end, motif="AG"):
    return NS(vcf_type=caller, pos=pos, end=end, motif=motif,
              cyvcf2_record=NS(POS=pos, CHROM="chr1"))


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


@pytest.mark.parametrize("replacement", [
    [],
    [line(10, 15, "0|1|0|1"), line(14, 18, "0|0|1|0")],
    [line(10, 12), line(13, 15), line(16, 18)],
])
def test_regrouping_does_not_require_fewer_records(replacement):
    left, a, b, right = line(1, 2), line(10, 15), line(14, 18), line(19, 20)
    out, audit = io.StringIO(), io.StringIO()
    repair.repair_records([left, a, b, right], out, audit, lambda _: replacement)
    assert out.getvalue() == left + "".join(replacement) + right
    assert f"\t2\t{len(replacement)}\trepaired\t" in audit.getvalue()


def test_out_of_scope_replacement_preserves_original():
    a, b = line(10, 15), line(14, 18)
    out, audit = io.StringIO(), io.StringIO()
    repair.repair_records([a, b], out, audit, lambda _: [line(9, 18)])
    assert out.getvalue() == a + b
    assert "\t2\t2\tretained\t" in audit.getvalue()


def mock_resolver(monkeypatch):
    calls = []

    def cluster_window(reader, records):
        calls.append(list(records))
        return [NS(record_objs=[r]) for r in records]

    class Resolver:
        def __init__(self, group):
            self.record = group.record_objs[0]
            self.nocall = False

        def Resolve(self):
            return True

    class Writer:
        def WriteRecord(self, resolver):
            r = resolver.record
            self.vcf_writer.write(line(r.pos, r.end))

    monkeypatch.setattr(ensembletr, "recordcluster", NS(
        RecordObj=lambda raw, *_: raw, RecordResolver=Resolver), raising=False)
    monkeypatch.setattr(ensembletr, "vcfio", NS(
        _has_intervening_bases=lambda start, end: start > end + 1,
        Readers=NS(_cluster_window=cluster_window), Writer=Writer), raising=False)
    return calls


def test_regroup_uses_raw_records_without_methods_assignment(monkeypatch):
    calls = mock_resolver(monkeypatch)
    old = rows(line(10, 15), line(14, 18))
    records = [source(3, 10, 15), source(1, 12, 16), source(2, 14, 18)]

    class Reader:
        samples = ["S"]

        def __call__(self, region):
            return iter(records)

    # Different caller counts and METHODS from the baseline are accepted.
    result = repair.repair_component(old, [(Reader(), 3)], ["S"], None, set())
    assert calls == [records]
    assert len(result) == 3
    assert result == [line(r.pos, r.end) for r in records]


def test_no_source_records_retains_component(monkeypatch):
    mock_resolver(monkeypatch)

    class Reader:
        samples = ["S"]

        def __call__(self, region):
            return iter(())

    a, b = line(10, 15), line(14, 18)
    out, audit = io.StringIO(), io.StringIO()
    repair.repair_records([a, b], out, audit, lambda old:
        repair.repair_component(old, [(Reader(), 3)], ["S"], None, set()))
    assert out.getvalue() == a + b
    assert "no source records" in audit.getvalue()


def test_counts_recomputed_from_gt():
    raw = "chr1\t10\t.\tAG\tAGAG\t.\t.\tRU=AG\tGT:GB\t0/1:0/2\t1/1:2/2\t.\n"
    result = repair.add_counts(raw, {"AC", "AN", "AF"}, 3)
    assert "RU=AG;AN=4;AC=3;AF=0.75\t" in result


def test_no_called_alleles_are_valid():
    raw = "chr1\t10\t.\tAG\tAGAG\t.\t.\tRU=AG\tGT:GB\t.\t./.:."
    result = repair.add_counts(raw, {"AC", "AN", "AF"}, 2)
    assert "RU=AG;AN=0;AC=0;AF=.\t" in result


def test_unsorted_baseline_fails():
    with pytest.raises(ValueError, match="sorted"):
        list(repair.overlap_components([line(10, 15), line(9, 14)]))
