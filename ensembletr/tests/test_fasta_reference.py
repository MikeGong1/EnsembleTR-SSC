from types import SimpleNamespace as NS

from pyfaidx import Fasta
from trtools.utils.tr_harmonizer import VcfTypes
from ensembletr.recordcluster import Allele, RecordCluster


def test_interrupted_reference_and_flanks(tmp_path):
    path = tmp_path / "ref.fa"
    path.write_text(">chr1\nTACGACCGTTGA\n")
    eh = NS(pos=3, end=8, vcf_type=VcfTypes.eh, cyvcf2_record=NS(CHROM="chr1"),
            hm_record=NS(full_alleles=None, ref_allele="CGACGA",
                         alt_alleles=["CGACGA", "CGACGACGA"], ref_allele_length=2,
                         alt_allele_lengths=[2, 3]))
    seq = NS(pos=2, end=10, vcf_type=VcfTypes.gangstr, cyvcf2_record=NS(CHROM="chr1"),
             hm_record=NS(full_alleles=None, ref_allele="ACGACCGTT",
                          alt_alleles=["ACGACCGTC"], ref_allele_length=3,
                          alt_allele_lengths=[3]))
    with Fasta(str(path)) as fasta:
        cluster = RecordCluster([eh], fasta, "CGA", [])
        cluster.AppendRecordObject(seq, "CGA")
        assert cluster.reference_sequence == "ACGACCGTT"
        assert (eh.prepend_seq, eh.append_seq) == ("A", "TT")
        assert Allele(eh, 0).allele_sequence == cluster.reference_sequence
        assert Allele(eh, 1).allele_sequence == cluster.reference_sequence
        assert Allele(eh, 2).allele_sequence == "ACGACGACGATT"
        assert Allele(seq, 1).allele_sequence == "ACGACCGTC"
