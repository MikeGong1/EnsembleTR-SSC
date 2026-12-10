"""
This file contains classes for reading/writing 
VCF files.
"""

import trtools.utils.common as common
import trtools.utils.utils as utils
from . import utils as ensembleutils
import trtools.utils.mergeutils as mergeutils
import trtools.utils.tr_harmonizer as trh
import cyvcf2
import heapq
import itertools
from collections import defaultdict

from . import recordcluster as recordcluster


convert_type_to_idx = {trh.VcfTypes.advntr: 0,
                       trh.VcfTypes.eh: 1,
                       trh.VcfTypes.hipstr: 2,
                       trh.VcfTypes.gangstr: 3,
                       }

##################################################
#
#       Reader classes
#
##################################################

class VCFWrapper:
    """
    Simple class to keep track of VCF files and
    associated attributes

    Parameters
    ----------
    reader : cyvcf2.VCF
       VCF Reader
    vcftype : trh.TRRecordHarmonizer.vcftype
       Type of the VCF file (e.g. Hipstr, GangSTR, etc.)

    Attributes
    ----------
    vcfreader : cyvcf2.VCF
       VCF Reader
    vcftype : trh.TRRecordHarmonizer.vcftype
       Type of the VCF file (e.g. Hipstr, GangSTR, etc.)
    """
    def __init__(self, reader, vcftype):
        self.vcfreader = reader
        self.vcftype = vcftype

def _has_intervening_bases(start, end):
    """Closed, one-based intervals may touch without sharing a base."""
    return start > end + 1


class Readers:
    """
    Class to keep track of VCF readers being merged

    Parameters
    ----------
    vcfpaths : list of str
       List of paths to each of the input VCF files
    ref_genome : pyfaidx.Fasta
       Reference genome

    Attributes
    ----------
    ref_genome : pyfaidx.Fasta
       Reference genome
    vcfwrappers : list of VCFWrapper
       VCF wrappers for each input VCF 
    samples : list of str
       Samples shared by input VCF files
    """
    def __init__(self, vcfpaths, ref_genome):
        self.ref_genome = ref_genome
        self.vcfwrappers = []
        self.samples = []

        # first pass, determine shared samples across all vcf files
        for invcf in vcfpaths:
            vcffile = cyvcf2.VCF(invcf)
            hm = trh.TRRecordHarmonizer(vcffile)
            if len(self.samples) == 0:
                self.samples = vcffile.samples
            else:
                # setting sample list to overlap of sample lists
                self.samples = list(set(self.samples).intersection(set(vcffile.samples)))
        # Second pass, only load the shared samples
        for invcf in vcfpaths:
            vcffile = cyvcf2.VCF(invcf, samples = self.samples)
            hm = trh.TRRecordHarmonizer(vcffile)
            self.vcfwrappers.append(VCFWrapper(vcffile, hm.vcftype))
        # Get chroms and check if valid
        self.chroms = []
        for wrapp in self.vcfwrappers:
            if len(self.chroms) == 0:
                self.chroms = utils.GetContigs(wrapp.vcfreader)
            else:
                self.chroms = list(set(self.chroms) | set(utils.GetContigs(wrapp.vcfreader)))

        # Load current records
        self.current_tr_records = []
        self.samples_list = []
        for wrapper in self.vcfwrappers:
            self.samples_list.append(wrapper.vcfreader.samples)
            try:
                new_record = trh.HarmonizeRecord(wrapper.vcftype, next(wrapper.vcfreader))
                self.current_tr_records.append(new_record)
            except StopIteration:
                self.current_tr_records.append(None)

        if not self.areChromsValid():
            raise ValueError('Invalid CHROM detected in record.')

        self.done = all([item.vcfrecord is None for item in self.current_tr_records if item])
        self.is_min_pos_list = mergeutils.GetMinRecords(self.getCurrentRecordVCFRecs(),
                                                        self.chroms)
        self.cur_range_chrom, self.cur_range_start_pos, self.cur_range_end_pos = \
            self.getCurrentRange()
        self.is_overlap_min = self.getOverlapMinRecords()

    def clusters(self):
        """Buffer one connected interval before assigning records to clusters."""
        contigs = dict.fromkeys(chrom for wrapper in self.vcfwrappers
                                for chrom in utils.GetContigs(wrapper.vcfreader))
        rank = {chrom: i for i, chrom in enumerate(contigs)}

        def stream(first, wrapper):
            previous = (-1, -1)
            samples = wrapper.vcfreader.samples
            first_records = () if first is None else (first.vcfrecord,)
            for record in itertools.chain(first_records, wrapper.vcfreader):
                key = (rank[record.CHROM], record.POS)
                if key < previous:
                    raise ValueError("VCFs must be sorted in a common contig order")
                previous = key
                yield key, recordcluster.RecordObj(record, wrapper.vcftype, samples)

        window = []
        chrom = None
        end = -1
        streams = (stream(first, wrapper) for first, wrapper in
                   zip(self.current_tr_records, self.vcfwrappers))
        for (_, pos), record in heapq.merge(*streams, key=lambda item: item[0]):
            if window and (record.cyvcf2_record.CHROM != chrom or _has_intervening_bases(pos, end)):
                yield from self._cluster_window(window)
                window = []
                end = -1
            chrom = record.cyvcf2_record.CHROM
            end = max(end, record.end)
            window.append(record)
        if window:
            yield from self._cluster_window(window)

    def _cluster_window(self, window):
        """Group compatible motifs using exact-first mutual-unique matching.

        Records must overlap or touch (0bp gap) pairwise, belong to distinct
        callers, and have compatible motifs. Exact interval matches take
        precedence; ambiguous competing records remain separate.
        """
        candidates = defaultdict(list)
        for i, left in enumerate(window):
            for j in range(i + 1, len(window)):
                right = window[j]
                if left.vcf_type == right.vcf_type:
                    continue
                if _has_intervening_bases(max(left.pos, right.pos), min(left.end, right.end)):
                    continue
                if not ensembleutils.MotifEquality(left.motif, right.motif)[0]:
                    continue
                exact = (left.pos, left.end) == (right.pos, right.end)
                candidates[i, right.vcf_type].append((exact, j))
                candidates[j, left.vcf_type].append((exact, i))

        choices = set()
        for (i, _), options in candidates.items():
            best = [j for exact, j in options if exact] or [j for _, j in options]
            if len(best) == 1:
                choices.add((i, best[0]))

        groups = []
        for i, record in sorted(enumerate(window), key=lambda x: (x[1].pos, x[0])):
            compatible = []
            for group, members in groups:
                if all((i, j) in choices and (j, i) in choices for j in members):
                    equal, motif = ensembleutils.MotifEquality(record.motif, group.motif)
                    if equal:
                        compatible.append((group, members, motif))
            if len(compatible) == 1:
                group, members, motif = compatible[0]
                group.AppendRecordObject(record, motif)
                members.append(i)
            else:
                group = recordcluster.RecordCluster([record], self.ref_genome, record.motif, self.samples)
                groups.append((group, [i]))
        for group, _ in groups:
            yield group


    def areChromsValid(self):
        r"""
        Check if chromosomes of current records are valid

        Returns
        -------

        is_valid : bool
           Equal to true if all are valid, else False
        """
        is_valid = True
        for r, wrapper in zip(self.current_tr_records, self.vcfwrappers):
            if r is None or r.vcfrecord is None:
                continue
            if r.vcfrecord.CHROM not in self.chroms:
                common.WARNING((
                                   "Error: found a record in file {} with "
                                    "chromosome '{}' which was not found in the contig list "
                                    "({})".format(wrapper.vcftype.name, r.vcfrecord.CHROM,
                                                  ", ".join(self.chroms))))
                is_valid = False
        return is_valid

    def getCurrentRecordVCFRecs(self):
        r"""
        Get list of the current records for each VCF reader

        Returns
        -------
        ret : list of trh.TRRecord
           List of VCF records for each reader
        """
        ret = []
        for i in range(len(self.current_tr_records)):
            item = self.current_tr_records[i]
            if item is None or item.vcfrecord is None:
                ret.append(None)
            else:
               ret.append(item.vcfrecord)
        return ret

    def getCurrentRange(self):
        r"""
        Get range (chrom, start, end) of current records

        Returns
        -------

        chrom : str
            Chromosome of current range
        start_pos : int
            Start position of the list of records
        end_pos : int
            Largest end position of the group of records
        """
        start_pos = None
        end_pos = -1
        chrom = None
        for i in range(len(self.is_min_pos_list)):
            if self.is_min_pos_list[i]:
                chrom = self.current_tr_records[i].vcfrecord.CHROM
                start_pos = self.current_tr_records[i].vcfrecord.POS
                end = start_pos + len(trh.HarmonizeRecord(self.vcfwrappers[i].vcftype,
                                                          self.current_tr_records[i].vcfrecord).ref_allele)
                if end > end_pos:
                    end_pos = end
        return chrom, start_pos, end_pos

    def getOverlapMinRecords(self):
        r"""
        Check of each record overlaps the min record

        Returns
        -------
        is_overlap_min : list of bool
           One entry for each VCF reader. Set to True
           if the current record for that reader overlaps
           the min record
        """
        # Set is_overlap_min for anything overlapping
        is_overlap_min = []
        for i in range(len(self.current_tr_records)):
            if self.current_tr_records[i] is None:
                is_overlap_min.append(False)
                continue
            if self.current_tr_records[i].vcfrecord.CHROM != self.cur_range_chrom:
                is_overlap_min.append(False)
                continue
            start_pos = self.current_tr_records[i].vcfrecord.POS
            end = start_pos + len(self.current_tr_records[i].vcfrecord.REF)
            if (self.cur_range_start_pos <= start_pos <= self.cur_range_end_pos) or \
                    (self.cur_range_start_pos <= end <= self.cur_range_end_pos):
                is_overlap_min.append(True)
            else:
                is_overlap_min.append(False)
        return is_overlap_min

    def getMergableCalls(self):
        r"""
        Determine which calls are mergeable
        Make one list of record clusters for each motif

        Returns
        -------
        ov_region : recordcluster.OverlappingRegion
           contains VCF records in an overlapping region
        """
        record_cluster_list = []
        for i in range(len(self.current_tr_records)):
            if self.is_overlap_min[i] and self.current_tr_records[i] is not None:
                curr_ro = recordcluster.RecordObj(self.current_tr_records[i].vcfrecord, self.vcfwrappers[i].vcftype,
                                                  self.samples_list[i])
                motif = curr_ro.hm_record.motif
                added = False
                for rc in record_cluster_list:
                    equal, mutual_motif = ensembleutils.MotifEquality(motif, rc.motif)
                    if equal:
                        rc.AppendRecordObject(curr_ro, mutual_motif)
                        added = True
                if not added:
                    record_cluster_list.append(recordcluster.RecordCluster([curr_ro], self.ref_genome,
                                                                           motif, self.samples))
        ov_region = recordcluster.OverlappingRegion(record_cluster_list)
        return ov_region

    def goToNext(self, vcf_list):
        r"""
        Get next records for each reader
        """
        prev_records = self.current_tr_records
        new_records = []
        for idx, rec in enumerate(prev_records):
            if vcf_list[convert_type_to_idx[self.vcfwrappers[idx].vcftype]]:
                try:
                    new_records.append(trh.HarmonizeRecord(self.vcfwrappers[idx].vcftype,
                                                     next(self.vcfwrappers[idx].vcfreader)))

                except StopIteration:
                    new_records.append(None)
            else:
                if prev_records[idx] is None:
                    new_records.append(None)
                else:
                    new_records.append(
                        trh.HarmonizeRecord(self.vcfwrappers[idx].vcftype,
                                            prev_records[idx].vcfrecord)
                    )
        self.current_tr_records = new_records


        # Update
        if not self.areChromsValid():
            raise ValueError('Invalid CHROM detected in record.')
        self.done = all([item is None or item.vcfrecord is None for item in self.current_tr_records])
        self.is_min_pos_list = mergeutils.GetMinRecords(self.getCurrentRecordVCFRecs(), self.chroms)
        self.cur_range_chrom, self.cur_range_start_pos, self.cur_range_end_pos = \
            self.getCurrentRange()
        self.is_overlap_min = self.getOverlapMinRecords()

##################################################
#
#       Writer classes
#
##################################################

class Writer:
    """
    Class to write the merged VCF file

    Parameters
    ----------
    out_path : str
          Name of the output VCF file
    samples : list of str
          IDs of samples to be included in the output
    command : str
          Command used to invoke this tool

    Attributes
    ----------
    vcf_writer : file
          Writeable file object to write VCF file to
    """
    
    def __init__(self, out_path, samples, command):
        self.vcf_writer = open(out_path, "w")
        self.vcf_writer.write('##fileformat=VCFv4.1\n')
        self.vcf_writer.write('##command=%s\n'%command)
        self.vcf_writer.write('##INFO=<ID=START,Number=1,Type=Integer,Description="First position in all alleles">\n')
        self.vcf_writer.write('##INFO=<ID=END,Number=1,Type=Integer,Description="Last position in all alleles">\n')
        self.vcf_writer.write('##INFO=<ID=PERIOD,Number=1,Type=Integer,Description="Length of motif (repeat unit)">\n')
        self.vcf_writer.write('##INFO=<ID=RU,Number=1,Type=String,Description="Motif (repeat unit)">\n')
        self.vcf_writer.write('##INFO=<ID=METHODS,Number=1,Type=String,Description="Methods that attempted to genotype this locus (AdVNTR, EH, HipSTR, GangSTR)">\n')
        self.vcf_writer.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        self.vcf_writer.write('##FORMAT=<ID=GB,Number=1,Type=String,Description="Base pair difference from ref allele">\n')
        self.vcf_writer.write('##FORMAT=<ID=NCOPY,Number=1,Type=String,Description="Length of each GT-selected consensus allele divided by PERIOD, rounded to two decimals">\n')
        self.vcf_writer.write('##FORMAT=<ID=EXP,Number=1,Type=String,Description="1 if consensus allele was expanded">\n')
        self.vcf_writer.write('##FORMAT=<ID=SCORE,Number=1,Type=Float,Description="Score of the consensus call based on gentoypes">\n')
        self.vcf_writer.write('##FORMAT=<ID=GTS,Number=1,Type=String,Description="Method(s) that support the consensus call (AdVNTR, EH, HipSTR, GangSTR)">\n')
        self.vcf_writer.write('##FORMAT=<ID=ALS,Number=1,Type=String,Description="Number of times each bp difference was seen across all calls">\n')
        self.vcf_writer.write('##FORMAT=<ID=INPUTS,Number=1,Type=String,Description="Raw calls">\n')
        self.vcf_writer.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + '\t'.join(samples) + '\n')

    def WriteRecord(self, rcres):
        r"""
        Write a VCF record for the record cluster

        Parameters
        ----------

        rcres : recordcluster.RecordResolver
            resolver of record cluster 
        """
        if not rcres.resolved:
            common.WARNING("Warning: attempting to write record for unresolved record cluster")
            return
        if rcres.nocall == True:
            return
        CHROM = rcres.record_cluster.chrom
        POS = rcres.record_cluster.first_pos # TODO check this
        RECID = "."
        REF = rcres.ref
        ALTS = rcres.alts
        if len(ALTS) == 0: ALTS.append(".")
        QUAL = "."
        FILTER = "."
        INFO_DICT = {'START': rcres.record_cluster.first_pos,
                     'END': rcres.record_cluster.first_pos + len(REF) - 1,
                     'PERIOD': len(rcres.record_cluster.motif),
                     'RU': rcres.record_cluster.motif,
                     'METHODS': "|".join([str(int(item)) for item in rcres.record_cluster.vcf_types])}
        INFO = ";".join(["%s=%s"%(key, INFO_DICT[key]) for key in INFO_DICT])
        FORMAT = ['GT','GB', 'NCOPY','EXP','SCORE','GTS','ALS','INPUTS']

        SAMPLE_DATA=[]
        raw_calls = rcres.record_cluster.GetRawCalls()
        for sample in rcres.record_cluster.samples:
            SAMPLE_DATA.append(':'.join(
                [rcres.GetSampleGT(sample),
                 rcres.GetSampleGB(sample),
                 rcres.GetSampleNCOPY(sample),
                 rcres.GetExpandedFlag(sample),
                 rcres.GetSampleScore(sample),
                 rcres.GetSampleGTS(sample),
                 rcres.GetSampleALS(sample),
                 raw_calls[sample]
                ]
                ))
        self.vcf_writer.write('\t'.join([CHROM, str(POS), RECID,
            REF, ",".join(ALTS), QUAL, FILTER, INFO,
            ':'.join(FORMAT),
            '\t'.join(SAMPLE_DATA)]) + '\n')
    def Close(self):
        r"""
        Close the writer file object
        """
        self.vcf_writer.close()
