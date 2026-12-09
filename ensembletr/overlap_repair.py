"""Repair only overlapping records in an existing EnsembleTR VCF."""
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace
import gzip
import io
import os
import tempfile


class Unresolved(ValueError):
    """Insufficient evidence to replace a baseline component."""


@dataclass(frozen=True)
class Row:
    line: str
    chrom: str
    pos: int
    end: int
    info: dict

    @classmethod
    def parse(cls, line):
        fields = line.rstrip("\r\n").split("\t", 8)
        if len(fields) < 8 or not fields[3] or fields[3] == ".":
            raise ValueError("Invalid baseline VCF record")
        pos = int(fields[1])
        info = dict(item.split("=", 1) for item in fields[7].split(";") if "=" in item)
        return cls(line, fields[0], pos, pos + len(fields[3]) - 1, info)


def overlap_components(lines):
    """Connected components of actual overlapping REF spans; touching is not overlap."""
    group, chrom, end, previous = [], None, -1, -1
    seen = set()
    for line in lines:
        row = Row.parse(line)
        if row.chrom != chrom:
            if row.chrom in seen:
                raise ValueError("Baseline chromosomes are not contiguous")
            seen.add(row.chrom)
            previous = -1
        if row.pos < previous:
            raise ValueError("Baseline VCF is not position sorted")
        if group and (row.chrom != chrom or row.pos > end):
            yield group
            group, end = [], -1
        chrom, previous = row.chrom, row.pos
        end = max(end, row.end)
        group.append(row)
    if group:
        yield group


def match_sources(old, records, caller_index, motif_equal):
    """Map each raw record to its unique original METHODS slot, or decline repair."""
    slots = []
    for i, row in enumerate(old):
        bits = row.info.get("METHODS", "").split("|")
        if (len(bits) != 4 or any(b not in ("0", "1") for b in bits)
                or "1" not in bits or not row.info.get("RU")
                or int(row.info.get("START", row.pos)) != row.pos
                or int(row.info.get("END", row.end)) != row.end):
            raise Unresolved("invalid baseline METHODS/RU/coordinates")
        slots.extend((i, k) for k, b in enumerate(bits) if b == "1")
    if Counter(caller_index(r) for r in records) != Counter(k for _, k in slots):
        raise Unresolved("raw caller counts differ from baseline METHODS")
    options = []
    for r in records:
        options.append([j for j, (i, k) in enumerate(slots)
                        if k == caller_index(r) and old[i].pos <= r.pos
                        and r.end <= old[i].end and motif_equal(r.motif, old[i].info["RU"])])

    def solve(forbidden=None):
        owners = {}

        def visit(i, seen):
            for j in options[i]:
                if j in seen or forbidden == (i, j):
                    continue
                seen.add(j)
                if j not in owners or visit(owners[j], seen):
                    owners[j] = i
                    return True
            return False

        for i in sorted(range(len(records)), key=lambda i: len(options[i])):
            if not visit(i, set()):
                return None
        return {i: j for j, i in owners.items()}

    match = solve()
    if match is None:
        raise Unresolved("cannot match raw records to baseline loci")
    if any(solve((i, j)) is not None for i, j in match.items()):
        raise Unresolved("ambiguous source-to-baseline assignment")
    return {id(records[i]): slots[j][0] for i, j in match.items()}


def coalesced_groups(old, groups, source_map):
    """Only coalesce whole baseline rows; never split or redistribute them."""
    owners, used = {}, set()
    result = []
    for gi, group in enumerate(groups):
        indices = set()
        callers = set()
        for record in group.record_objs:
            ident = id(record)
            if ident in used or ident not in source_map or record.vcf_type in callers:
                raise Unresolved("duplicate raw record or caller in candidate group")
            used.add(ident)
            callers.add(record.vcf_type)
            i = source_map[ident]
            if i in owners and owners[i] != gi:
                raise Unresolved("candidate would split an original locus")
            owners[i] = gi
            indices.add(i)
        result.append((group, indices))
    if used != set(source_map) or set(owners) != set(range(len(old))):
        raise Unresolved("candidate does not cover all original loci")
    if len(groups) >= len(old):
        raise Unresolved("no reduction in overlapping records")
    return result


def repair_records(lines, output, audit, repair):
    """Copy all unaffected data lines verbatim; audit every overlap component."""
    audit.write("CHROM\tSTART\tEND\tOLD_N\tNEW_N\tSTATUS\tREASON\n")
    for old in overlap_components(lines):
        if len(old) == 1:
            output.write(old[0].line)
            continue
        start, end = old[0].pos, max(r.end for r in old)
        chrom = old[0].chrom
        try:
            new = [Row.parse(line) for line in repair(old)]
            if not new or len(new) >= len(old):
                raise Unresolved("no reduction in overlapping records")
            if any(r.chrom != chrom or r.pos < start or r.end > end for r in new):
                raise Unresolved("replacement extends beyond baseline overlap region")
            new.sort(key=lambda r: r.pos)
            status, reason = "repaired", "whole baseline loci coalesced"
        except (Unresolved, ValueError, TypeError, KeyError, IndexError, SystemExit) as exc:
            new = old
            status, reason = "retained", str(exc) or type(exc).__name__
        output.writelines(r.line for r in new)
        reason = " ".join(reason.split())
        audit.write(f"{chrom}\t{start}\t{end}\t{len(old)}\t{len(new)}\t{status}\t{reason}\n")


def add_counts(line, count_fields, sample_count):
    """Recompute AC/AN/AF if these are declared in the baseline header."""
    fields = line.rstrip("\r\n").split("\t")
    if len(fields) != 9 + sample_count:
        raise Unresolved("replacement sample columns differ from baseline")
    nalt = 0 if fields[4] == "." else len(fields[4].split(","))
    counts = [0] * (nalt + 1)
    for sample in fields[9:]:
        gt = sample.split(":", 1)[0].replace("|", "/")
        for a in gt.split("/"):
            if a == ".":
                continue
            i = int(a)
            if not 0 <= i <= nalt:
                raise Unresolved("replacement GT index out of bounds")
            counts[i] += 1
    an = sum(counts)
    if not an:
        raise Unresolved("replacement has no called alleles")
    info = []
    if "AN" in count_fields:
        info.append(f"AN={an}")
    if nalt and "AC" in count_fields:
        info.append("AC=" + ",".join(map(str, counts[1:])))
    if nalt and "AF" in count_fields:
        info.append("AF=" + ",".join(format(c / an, ".8g") for c in counts[1:]))
    if info:
        fields[7] += ";" + ";".join(info)
    return "\t".join(fields) + "\n"


def repair_component(old, readers, samples, fasta, count_fields):
    from . import recordcluster, utils, vcfio

    chrom, start, end = old[0].chrom, old[0].pos, max(r.end for r in old)
    records = []
    for reader, vcftype in readers:
        for raw in reader(f"{chrom}:{max(1, start - 1)}-{end + 1}"):
            r = recordcluster.RecordObj(raw, vcftype, reader.samples)
            if r.end < start or r.pos > end:
                continue
            if r.pos < start or r.end > end:
                raise Unresolved("raw record crosses baseline overlap boundary")
            records.append(r)
    records.sort(key=lambda r: r.cyvcf2_record.POS)
    source_map = match_sources(old, records, lambda r: recordcluster.convert_type_to_idx[r.vcf_type],
                               lambda a, b: utils.MotifEquality(a.upper(), b.upper())[0])
    reader = SimpleNamespace(samples=samples, ref_genome=fasta)
    groups, window, window_end = [], [], -1
    for r in records:
        if window and vcfio._has_intervening_bases(r.cyvcf2_record.POS, window_end):
            groups.extend(vcfio.Readers._cluster_window(reader, window))
            window, window_end = [], -1
        window.append(r)
        window_end = max(window_end, r.end)
    if window:
        groups.extend(vcfio.Readers._cluster_window(reader, window))
    result = []
    for group, indices in coalesced_groups(old, groups, source_map):
        if len(indices) == 1:
            result.append(old[next(iter(indices))].line)
            continue
        resolver = recordcluster.RecordResolver(group)
        if not resolver.Resolve() or resolver.nocall:
            raise Unresolved("coalesced group has no resolved calls")
        writer = vcfio.Writer.__new__(vcfio.Writer)
        writer.vcf_writer = io.StringIO()
        writer.WriteRecord(resolver)
        line = writer.vcf_writer.getvalue()
        if not line:
            raise Unresolved("coalesced group produced no VCF record")
        result.append(add_counts(line, count_fields, len(samples)))
    return result


def run(args, fasta):
    import cyvcf2
    from trtools.utils import tr_harmonizer as trh

    baseline, out = Path(args.baseline_vcf), Path(args.out)
    audit = Path(str(out) + ".overlap_audit.tsv")
    if out.exists() or audit.exists():
        raise FileExistsError("Output or overlap audit already exists")
    opener = gzip.open if baseline.suffix in (".gz", ".bgz", ".bgzip") else open
    readers = []
    try:
        with opener(baseline, "rt", encoding="utf-8", newline="") as source:
            header = []
            for line in source:
                if line.startswith("#CHROM\t"):
                    columns = line.rstrip("\r\n").split("\t")
                    break
                if not line.startswith("##"):
                    raise ValueError("Invalid baseline VCF header")
                header.append(line)
            else:
                raise ValueError("Missing baseline #CHROM header")
            samples = columns[9:]
            if len(columns) < 10 or columns[8] != "FORMAT" or len(set(samples)) != len(samples):
                raise ValueError("Baseline must contain unique sample columns")
            ids = {kind: {s.split("=", 2)[2].split(",", 1)[0] for s in header
                          if s.startswith(f"##{kind}=<ID=")} for kind in ("INFO", "FORMAT")}
            if not ({"START", "END", "PERIOD", "RU", "METHODS"} <= ids["INFO"]
                    and {"GT", "GB", "NCOPY", "EXP", "SCORE", "GTS", "ALS", "INPUTS"} <= ids["FORMAT"]):
                raise ValueError("Baseline lacks required EnsembleTR VCF field definitions")
            count_fields = ids["INFO"] & {"AC", "AN", "AF"}
            for path in args.vcfs.split(","):
                if not any(Path(path + suffix).exists() for suffix in (".tbi", ".csi")):
                    raise ValueError(f"Indexed caller VCF required: {path}")
                reader = cyvcf2.VCF(path, samples=samples)
                readers.append((reader, trh.TRRecordHarmonizer(reader).vcftype))
                if set(reader.samples) != set(samples):
                    raise ValueError(f"Caller sample set does not contain the baseline samples: {path}")
            if len({kind for _, kind in readers}) != len(readers):
                raise ValueError("Provide one VCF per caller")
            with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
                data_tmp, audit_tmp = Path(tmp) / "result.vcf", Path(tmp) / "audit.tsv"
                with data_tmp.open("w", encoding="utf-8", newline="") as output, audit_tmp.open("w", encoding="utf-8", newline="") as log:
                    output.writelines(header)
                    output.write('##EnsembleTR_overlap_repair="Unchanged data lines retained; new NCOPY is GT-selected length/PERIOD"\n')
                    output.write(line)
                    repair_records(source, output, log,
                                   lambda old: repair_component(old, readers, samples, fasta, count_fields))
                # Link completed files without overwriting existing outputs.
                os.link(audit_tmp, audit)
                try:
                    os.link(data_tmp, out)
                except BaseException:
                    audit.unlink()
                    raise
    finally:
        for reader, _ in readers:
            reader.close()
    return 0
