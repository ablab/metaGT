# ablab/metagt: migrating from v1 to v2

v2.0.0 is a re-implementation of metaGT on the nf-core template. Inputs, parameters, outputs and parts of the
algorithm changed. This page maps v1.0.0 usage to v2 and explains what to do with catalogues made by v1.

## Advisory: v1 catalogues contain antisense CDS

metaGT v1 (every release up to and including v1.0.0) writes metagenome CDS on the minus strand **reverse-complemented**:
the sequence in the catalogue is the antisense of the gene. This affects about 35–39% of the entries of a v1
catalogue (all metagenome CDS on the minus strand). Translating those entries gives wrong proteins. Their
nucleotide clustering and quantification are not affected, because salmon/kallisto count reads on both strands.

To repair a v1 catalogue, reverse-complement every entry that came from a minus-strand metagenome CDS. These are the
entries whose ID is a Prokka locus tag with strand `-` in v1's `prokka/*.gff`:

```bash
# v1 output directory: results/
awk -F'\t' '$3 == "CDS" && $7 == "-" { match($9, /ID=[^;]+/); print substr($9, RSTART + 3, RLENGTH - 3) }' \
    results/prokka/*.gff > minus_strand_ids.txt
seqkit grep -f minus_strand_ids.txt results/rep_seq/*.rep_seq.fasta | seqkit seq -r -p -t dna > fixed_minus.fa
seqkit grep -v -f minus_strand_ids.txt results/rep_seq/*.rep_seq.fasta > fixed_rest.fa
cat fixed_rest.fa fixed_minus.fa > rep_seq.fixed.fasta
```

v2 writes every CDS in coding orientation and also provides proteins (`catalogue/<group>/<group>.catalogue.faa`).

## Running v1 today

v1 needs Nextflow ≤ 25.04 and does not run on 25.10+ (issue #7). Its unpinned dependencies also changed:
TransDecoder ≥ 5.7 breaks it, kallisto 0.50.1 crashes on some CPUs, SPAdes 3.15.0 needs Python ≤ 3.9 and Prokka 1.13
fails with BLAST 2.9. The overrides that make v1.0.0 run are in
[`tests/baseline_v1/v1_overrides.config`](../tests/baseline_v1/v1_overrides.config):

```bash
NXF_VER=25.04.4 nextflow run ablab/metagt -r v1.0.0 -profile conda -c v1_overrides.config \
    --dna_reads 'dna_R{1,2}.fastq.gz' --rna_reads 'rna_R{1,2}.fastq.gz' --outdir results_v1
```

v1.0.0 also differs from the paper: its coverage threshold was effectively 0.25 (the paper: 0.5), and it sent all
"unused" transcripts to TransDecoder (the paper: unaligned transcripts only). The paper's description matches the
code of 2022-09-26 (tag `paper-2022`).

## Parameters and inputs

| v1                                         | v2                                                                                                            |
| ------------------------------------------ | ------------------------------------------------------------------------------------------------------------- |
| `--dna_reads`, `--rna_reads` (globs)       | Samplesheet (`--input`), or the same flags as one-group shortcuts. Globs need `{1,2}`; paired-end reads only. |
| `--genome`, `--transcriptome`              | Samplesheet `assembly` rows, or the same flags as shortcuts.                                                  |
| `--gff`                                    | Samplesheet `gff` column (with a metagenome `assembly`).                                                      |
| `--sam`                                    | Removed (alignment is always computed).                                                                       |
| `--yaml`                                   | Removed.                                                                                                      |
| `--threshold` (never applied; 0.25)        | `--cds_min_coverage`, default **0.5** (the paper's value): fewer metagenome CDS than v1 at its defaults.      |
| `--cluster_idy`                            | `--cluster_min_seq_id` (and `--cluster_min_cov`).                                                             |
| single-end reads                           | Not supported in v2.0.                                                                                        |
| one RNA sample quantified                  | Every metatranscriptome sample is quantified; samples are organised in groups.                                |
| `--max_cpus`, `--max_memory`, `--max_time` | Nextflow `process.resourceLimits` in your config (nf-core convention).                                        |

New in v2: `group` and `strandedness` columns, extraction parameters (`--aln_min_identity`, `--aln_min_mapq`,
`--aln_min_len`, `--min_unexplained_len`, `--min_transcript_len`, `--min_transcript_cov`, `--orf_metag_unexplained`,
`--min_partial_cds_len`, `--orf_short_partial`).

## Outputs

| v1                                     | v2                                                                           |
| -------------------------------------- | ---------------------------------------------------------------------------- |
| `spades/` (assemblies)                 | `assembly/<group>/`                                                          |
| `prokka/` (annotation)                 | `genes/<group>/` (pyrodigal GFF and proteins)                                |
| `minimap2/` (BAM)                      | not published                                                                |
| `covered/` (covered CDS, coverage csv) | `extraction/<group>/` (`cds.tsv`, `transcripts.tsv`, `edge.tsv`)             |
| `transdecoder/`                        | not published (ORFs are in the catalogue, label `metaT_ORF`)                 |
| `rep_seq/` (catalogue FASTA)           | `catalogue/<group>/` (`.fna`, `.faa`, `.tsv` with provenance, `members.tsv`) |
| `kallisto/abudance.tsv` (one sample)   | `quantification/<group>/` (salmon per sample, `counts.tsv`, `tpm.tsv`)       |

Catalogue entry IDs: metagenome CDS keep the gene caller's ID (pyrodigal: `<contig>_<n>`; your own GFF: its `ID`),
transcript ORFs are `<transcript>.orfN`.

See [usage.md](usage.md) for the samplesheet and [output.md](output.md) for all files. The full list of algorithmic
changes is in the [CHANGELOG](../CHANGELOG.md).
