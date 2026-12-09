"""Repair only duplicate locus identities in an existing EnsembleTR VCF."""
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace
import gzip
import io
import os
import tempfile


class Unresolved(ValueError):
    """Cannot repair this target without leaving the requested scope."""


@lru_cache(maxsize=4096)
def canonical_motif(motif):
    """Canonical rotation on either strand; retain literal IUPAC ambiguity."""
    motif = motif.upper()
    alphabet = "ACGTRYSWKMBDHVN"
    if not motif or any(base not in alphabet for base in motif):
        return None
    complement = str.maketrans(alphabet, "TGCAYRSWMKVHDBN")
    reverse = motif.translate(complement)[::-1]
    return min(s[i:] + s[:i] for s in (motif, reverse) for i in range(len(s)))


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

    @property
    def key(self):
        """Exact CHROM/START/END/canonical RU; inconsistent rows stay untouched."""
        try:
            start, end = int(self.info["START"]), int(self.info["END"])
            motif = canonical_motif(self.info["RU"])
        except (KeyError, ValueError):
            return None
        if (start, end) != (self.pos, self.end) or motif is None:
            return None
        return self.chrom, start, end, motif


def position_blocks(lines):
    """Buffer only rows with the same chromosome and POS, preserving row order."""
    group, chrom, previous = [], None, -1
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
        if group and (row.chrom != chrom or row.pos != previous):
            yield group
            group = []
        chrom, previous = row.chrom, row.pos
        group.append(row)
    if group:
        yield group


def repair_records(lines, output, audit, repair):
    """Replace only duplicated exact keys; copy every other row verbatim."""
    audit.write("CHROM\tSTART\tEND\tRU\tOLD_N\tNEW_N\tSTATUS\tREASON\n")
    for block in position_blocks(lines):
        by_key = {}
        for i, row in enumerate(block):
            if row.key is not None:
                by_key.setdefault(row.key, []).append(i)
        replacements = {}
        for key, indices in by_key.items():
            if len(indices) < 2:
                continue
            old = [block[i] for i in indices]
            chrom, start, end, motif = key
            try:
                new = [Row.parse(line) for line in repair(old)]
                if any(r.key != key for r in new):
                    raise Unresolved("replacement changes the target locus identity")
                if [r.line for r in new] == [r.line for r in old]:
                    status, reason = "retained", "regrouped records identical to baseline"
                else:
                    status, reason = "repaired", "duplicate locus regrouped"
                    replacements[indices[0]] = [r.line for r in new]
                    for i in indices[1:]:
                        replacements[i] = []
            except (ValueError, TypeError, KeyError, IndexError, SystemExit) as exc:
                new = old
                status, reason = "retained", str(exc) or type(exc).__name__
            reason = " ".join(reason.split())
            audit.write(f"{chrom}\t{start}\t{end}\t{motif}\t{len(old)}\t{len(new)}\t{status}\t{reason}\n")
        for i, row in enumerate(block):
            output.writelines(replacements.get(i, [row.line]))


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
    info = []
    if "AN" in count_fields:
        info.append(f"AN={an}")
    if nalt and "AC" in count_fields:
        info.append("AC=" + ",".join(map(str, counts[1:])))
    if nalt and "AF" in count_fields:
        info.append("AF=" + ",".join(format(c / an, ".8g") if an else "." for c in counts[1:]))
    if info:
        fields[7] += ";" + ";".join(info)
    return "\t".join(fields) + "\n"


def repair_component(old, readers, samples, fasta, count_fields):
    from . import recordcluster, vcfio

    key = old[0].key
    chrom, start, end, motif = key
    records = []
    for reader, vcftype in readers:
        for raw in reader(f"{chrom}:{max(1, start - 1)}-{end + 1}"):
            # EH/adVNTR may have a preceding anchor; other nearby loci are not targets.
            if raw.CHROM != chrom or raw.POS not in (start - 1, start):
                continue
            r = recordcluster.RecordObj(raw, vcftype, reader.samples)
            if (r.pos, r.end, canonical_motif(r.motif)) == (start, end, motif):
                records.append(r)
    if not records:
        raise Unresolved("no exact-key source records")
    # Do not silently lose caller evidence when an old row was formed from
    # nonidentical input boundaries. This is a presence check, not a count
    # comparison or unique mapping to the old rows.
    required = set()
    for row in old:
        bits = row.info.get("METHODS", "").split("|")
        if len(bits) != 4 or any(b not in ("0", "1") for b in bits):
            raise Unresolved("invalid baseline METHODS")
        required.update(i for i, bit in enumerate(bits) if bit == "1")
    available = {recordcluster.convert_type_to_idx[r.vcf_type] for r in records}
    if not required <= available:
        raise Unresolved("missing exact-key source for a baseline caller")
    records.sort(key=lambda r: r.cyvcf2_record.POS)
    reader = SimpleNamespace(samples=samples, ref_genome=fasta)
    result = []
    for group in vcfio.Readers._cluster_window(reader, records):
        resolver = recordcluster.RecordResolver(group)
        if not resolver.Resolve() or resolver.nocall:
            continue
        writer = vcfio.Writer.__new__(vcfio.Writer)
        writer.vcf_writer = io.StringIO()
        writer.WriteRecord(resolver)
        line = writer.vcf_writer.getvalue()
        if line:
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
                    output.write('##EnsembleTR_overlap_repair="Exact duplicate CHROM/START/END/canonical RU only; unchanged data lines retained; new NCOPY is GT-selected length/PERIOD"\n')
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
