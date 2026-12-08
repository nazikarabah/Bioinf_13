# FastQC comparison before and after trimming

# ERR4553390

- Sequence duplication: The FastQC duplication module was flagged as FAIL before and after trimming.
- GC content: The per-sequence GC content module showed a warning in both reports. The overall GC content was 43% before and after trimming.
- Overrepresented sequences: The same sequence was reported in both runs, with 105,037 reads in each report (about 0.290%). FastQC listed Illumina PCR Primer Index 1 as a possible source (96% match over 29 bp).
- Read retention: Cutadapt detected adapters in 3.4% of reads and retained all 36,249,280 reads. FaQCs then discarded 141 reads, leaving 36,249,139 reads.

# Other five samples

- Sequence duplication: All five samples failed the FastQC sequence duplication check before and after trimming.
- GC content: All five samples passed the per-sequence GC content check before and after trimming. Overall GC content stayed at 42% for ERR4553381, ERR4553382 and ERR4553383, and at 43% for ERR4553389 and ERR4553391.
- Overrepresented sequences: FastQC reported no overrepresented sequences in ERR4553381, ERR4553389 or ERR4553391 before or after trimming.
- ERR4553382: The same overrepresented sequence was present before and after trimming, with 28,830 reads in both reports (about 0.100%). FastQC listed RNA PCR Primer, Index 36 as a possible source (100% match over 29 bp).
- ERR4553383: The same overrepresented sequence was present before and after trimming, with 38,169 reads in both reports (about 0.109%). FastQC listed TruSeq Adapter, Index 18 as a possible source (96% match over 29 bp).

# Summary

The FastQC statuses for sequence duplication, per-sequence GC content and overrepresented sequences were unchanged after trimming across all six samples. Cutadapt detected adapters in 2.7% to 3.6% of reads and retained all reads. FaQCs discarded 915 reads in total. Each of the three overrepresented sequences reported before trimming had the same read count after trimming.