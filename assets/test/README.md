# Test data (`-profile test`)

A tiny subset of the metaGT paper's Simple7 simulation (Zenodo
[10.5281/zenodo.7152149](https://doi.org/10.5281/zenodo.7152149)), built by
[`tests/data/make_ci_subset.py`](../../tests/data/make_ci_subset.py) with its defaults (parameters and checksums in
`provenance.json`). Regenerating with the same arguments gives identical reads.

| File                           | Content                                                                                                                  |
| ------------------------------ | ------------------------------------------------------------------------------------------------------------------------ |
| `metaG_R{1,2}.fastq.gz`        | metagenome, _C. acnes_ chromosome window 1–200,000, ~20×, no reads in 12,248–14,248, 120,000–135,000 and 172,543–174,000 |
| `metaT_S{1,2}_R{1,2}.fastq.gz` | two metatranscriptome samples, 12,000 pairs each; S2 has a per-gene fold change of up to 4× vs S1                        |
| `genome_window.fasta`          | the window sequence (truth only)                                                                                         |
| `genes.gff3`                   | RefSeq genes in the window (truth only)                                                                                  |
| `truth_transcripts.fasta`      | expressed transcripts in the window (capture truth)                                                                      |
| `truth_counts.tsv`             | true read-pair counts per transcript in S1 and S2, and the S2 weight                                                     |

The holes in the metagenome are deliberate, so the small run exercises every extraction path:

- complete CDS;
- partial CDS at contig ends, including short ones removed by `--min_partial_cds_len`;
- the contig-edge rule, giving a `metaT_ORF_extends_metaG` entry;
- ORFs from metagenome-absent transcripts.

The S2 skew makes a sample swap visible: on the test run, S1 estimates correlate 0.998 with S1 truth and 0.79 with
S2 truth.
