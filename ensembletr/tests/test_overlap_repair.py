import io
import ensembletr
from types import SimpleNamespace as NS
import pytest
from ensembletr import overlap_repair as repair


def line(pos, end, methods="0|0|0|1", motif="AG", chrom="chr1", sample="0/0:0/0", ref=None):
    ref = ref or "A" * (end - pos + 1)
    return (f"{chrom}\t{pos}\t.\t{ref}\t.\t.\t.\t"
            f"START={pos};END={end};RU={motif};METHODS={methods}\tGT:GB\t{sample}\n")


def rows(*lines):
    return [repair.Row.parse(s) for s in lines]


def source(caller, pos, end, motif="AG", raw_pos=None):
    return NS(vcf_type=caller, pos=pos, end=end, motif=motif,
              CHROM="chr1", POS=pos if raw_pos is None else raw_pos,
              cyvcf2_record=NS(POS=pos if raw_pos is None else raw_pos, CHROM="chr1"))


@pytest.mark.parametrize("a,b,expected", [
    ("AG", "GA", True), ("AG", "CT", True), ("AG", "TC", True),
    ("ag", "AG", True), ("TG", "AC", True), ("AS", "AC", True),
    ("AS", "AG", True), ("AS", "GT", True), ("AN", "AG", True),
    ("AR", "YT", True), ("AC", "AG", False), ("AG", "AGAG", False),
    ("1", "AG", False),
])
def test_matches_upstream_iupac_motifs(a, b, expected):
    assert repair.motif_match(a, b)[0] == expected
    if repair.valid_motif(a) and repair.valid_motif(b):
        from ensembletr.utils import MotifEquality
        assert repair.motif_match(a, b) == MotifEquality(a.upper(), b.upper())


@pytest.mark.parametrize("concrete", ["AC", "AG"])
def test_ambiguous_baseline_motif_is_duplicate(concrete):
    a, b = line(10, 15, motif="AS"), line(10, 15, motif=concrete)
    other = line(18, 22, motif=concrete)
    combined = line(10, 15, "0|1|0|1", concrete)
    out, audit = io.StringIO(), io.StringIO()
    calls = []

    def merge(old, motif, earlier):
        calls.append(([r.line for r in old], motif))
        return [combined]

    repair.repair_records([a, b, other], out, audit, merge)
    assert calls == [([a, b], concrete)]
    assert out.getvalue() == combined + other


def test_no_transitive_merging_through_iupac():
    a, b, c = line(10, 15, motif="AS"), line(10, 15, motif="AC"), line(10, 15, motif="AG")
    out, audit = io.StringIO(), io.StringIO()
    calls = []

    def merge(old, motif, earlier):
        calls.append(([r.line for r in old], motif))
        return [b]

    repair.repair_records([a, b, c], out, audit, merge)
    assert calls == [([a, b], "AC")]
    assert out.getvalue() == b + c


def test_overlapping_and_adjacent_targets_repaired_and_gap_verbatim():
    a = line(10, 15, "0|0|0|1", "AG")
    other_motif = line(10, 15, motif="AC")
    b = line(13, 18, "0|1|0|0", "CT", ref="G" * 6)
    gap = line(20, 25, motif="AG")
    other_chrom = line(10, 15, chrom="chr2")
    combined = line(10, 18, "0|1|0|1", "AG")
    called = []

    def merge(old, motif, earlier):
        called.append([r.line for r in old])
        return [combined]

    out, audit = io.StringIO(), io.StringIO()
    repair.repair_records([a, other_motif, b, gap, other_chrom], out, audit, merge)
    assert called == [[a, b]]
    assert out.getvalue() == combined + other_motif + gap + other_chrom
    assert "\tAG\t2\t1\trepaired\t" in audit.getvalue()


def test_adjacent_zero_bp_gap_is_repaired_but_one_bp_gap_is_not():
    a = line(22, 55, "0|0|1|0", "AC")
    b = line(56, 67, "0|0|0|1", "CA")
    far = line(69, 75, "0|0|0|1", "AC")
    combined = line(22, 67, "0|0|1|1", "AC")
    called = []

    def merge(old, motif, earlier):
        called.append([r.line for r in old])
        return [combined]

    out, audit = io.StringIO(), io.StringIO()
    repair.repair_records([a, b, far], out, audit, merge)
    assert called == [[a, b]]
    assert out.getvalue() == combined + far


def test_incompatible_overlaps_not_reprocessed():
    data = [line(1, 5, motif="AG"), line(5, 8, motif="AC"),
            line(8, 11, motif="AT"), line(13, 15, motif="AG")]
    out, audit = io.StringIO(), io.StringIO()
    repair.repair_records(data, out, audit, lambda *_: pytest.fail("not a compatible target"))
    assert out.getvalue() == "".join(data)
    assert len(audit.getvalue().splitlines()) == 1


def test_distinct_duplicate_keys_at_same_position():
    a, b = line(10, 15), line(10, 15, motif="GA")
    c, d = line(10, 15, motif="AC"), line(10, 15, motif="TG")
    out, audit = io.StringIO(), io.StringIO()
    repair.repair_records([a, c, b, d], out, audit, lambda old, *_: [old[0].line])
    assert out.getvalue() == a + c
    assert len(audit.getvalue().splitlines()) == 3


@pytest.mark.parametrize("bad", [line(1, 5, motif="AG"), line(30, 35, motif="AG"), line(10, 15, motif="AC")])
def test_out_of_scope_replacement_preserves_original(bad):
    a, b = line(10, 15), line(10, 15, "0|1|0|0")
    out, audit = io.StringIO(), io.StringIO()
    repair.repair_records([a, b], out, audit, lambda *_: [bad])
    assert out.getvalue() == a + b
    assert "\t2\t2\tretained\t" in audit.getvalue()


def mock_resolver(monkeypatch):
    calls = []

    def cluster_window(reader, records):
        calls.append(list(records))
        return [NS(record_objs=list(records))]

    class Resolver:
        def __init__(self, group):
            self.records = group.record_objs
            self.nocall = False

        def Resolve(self):
            return True

    class Writer:
        def WriteRecord(self, resolver):
            r0 = resolver.records[0]
            start = min(r.pos for r in resolver.records)
            end = max(r.end for r in resolver.records)
            callers = {record.vcf_type for record in resolver.records}
            methods = "|".join(str(int(i in callers)) for i in range(4))
            self.vcf_writer.write(line(start, end, methods, r0.motif))

    monkeypatch.setattr(ensembletr, "recordcluster", NS(
        RecordObj=lambda raw, *_: raw, RecordResolver=Resolver,
        convert_type_to_idx={i: i for i in range(4)}), raising=False)
    monkeypatch.setattr(ensembletr, "vcfio", NS(
        Readers=NS(_cluster_window=cluster_window), Writer=Writer), raising=False)
    return calls


class Reader:
    samples = ["S"]

    def __init__(self, records):
        self.records = records

    def __call__(self, region):
        return iter(self.records)


def test_raw_sources_overlapping_and_adjacent(monkeypatch):
    calls = mock_resolver(monkeypatch)
    old = rows(line(10, 15), line(13, 18, "0|1|0|0"))
    a, b = source(3, 10, 15), source(1, 13, 18, "TC", raw_pos=12)
    far = [source(3, 20, 25, "AG"), source(2, 10, 15, "AC")]
    result = repair.repair_component(old, [(Reader([a] + far), 3), (Reader([b]), 1)], ["S"], None, set(), "AG")
    assert calls == [[a, b]]
    assert len(result) == 1
    key = repair.Row.parse(result[0]).key
    assert key[:3] == ("chr1", 10, 18) and repair.motif_match(key[3], "AG")[0]


def test_no_source_records_retains_target(monkeypatch):
    mock_resolver(monkeypatch)
    a, b = line(10, 15), line(10, 15, "0|1|0|0")
    out, audit = io.StringIO(), io.StringIO()
    repair.repair_records([a, b], out, audit, lambda old, motif, earlier:
        repair.repair_component(old, [(Reader([]), 3)], ["S"], None, set(), motif, earlier))
    assert out.getvalue() == a + b
    assert "no matching source" in audit.getvalue()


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
        list(repair.interval_blocks([line(10, 15), line(9, 14)]))
