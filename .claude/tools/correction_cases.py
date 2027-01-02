#!/usr/bin/env python3
"""Synthetic test cases for metaGT transcript extraction ("correction").

Generates genome.fasta, genes.gff, transcripts.fasta (SPAdes-style names), names.tsv (case -> name) and
cases.tsv (gene, locus, case description, true coding-strand sequence) in the current directory.
Cases: fragmented (T1+T2), partial (T3), operon/intergenic (T4), over-extended (T5), 88%-identity homolog (T6),
unaligned (T7), novel tail beyond metaG (T9), unaligned low-cov (T10), reverse-oriented transcript (T11),
plus an unexpressed 95%-identity strain copy (gene8).

Run as in the 2026-11-27 check (env = metaGT conda env with minimap2/samtools/pysam/gffutils):
  python3 correction_cases.py
  minimap2 -aY --MD genome.fasta transcripts.fasta | samtools sort -o aln.bam && samtools index aln.bam
  extract_covered_cds.py --gff genes.gff --bam aln.bam --genome genome.fasta --output out
  extract_unused.py out.used_contigs.list transcripts.fasta unused.fasta
Expected-correct behaviour: see .claude/docs/bugs.md "Correction check".
"""
import random
random.seed(7)
B = 'ACGT'
rnd = lambda n: ''.join(random.choice(B) for _ in range(n))
comp = str.maketrans('ACGT', 'TGCA')
rc = lambda s: s.translate(comp)[::-1]
def mutate(s, rate):
    return ''.join((random.choice([b for b in B if b != c]) if random.random() < rate else c) for c in s)
g = {'ctg1': rnd(6000), 'ctg2': rnd(3000)}
# ctg3 carries gene8 = 95%-identity copy of gene1 (a related strain)
g['ctg3'] = rnd(400) + mutate(g['ctg1'][500:1700], 0.05) + rnd(400)
cds = [  # id, contig, start, end (1-based incl), strand, case
 ('gene1','ctg1', 501,1700,'+','A: fragmented (T1+T2, ~75% union)'),
 ('gene2','ctg1',2001,2900,'+','B: partial (T3 33%) + operon T4 tail'),
 ('gene3','ctg1',3101,4000,'-','D: operon T4 head only (22%)'),
 ('gene4','ctg1',4501,5400,'+','excessive: T5 = CDS +/-100bp'),
 ('gene6','ctg2',1001,2000,'+','T6: 88%-identity homolog only'),
 ('gene7','ctg2',2101,2600,'-','reverse-oriented transcript T11'),
 ('gene8','ctg3', 401,1600,'+','95% strain copy of gene1, NOT expressed'),
]
sl = lambda c, s, e: g[c][s-1:e]
T = {
 'T1': sl('ctg1',451,950),
 'T2': sl('ctg1',1251,1750),
 'T3': sl('ctg1',2001,2300),
 'T4': sl('ctg1',2701,3300),
 'T5': sl('ctg1',4401,5500),
 'T6': mutate(sl('ctg2',901,2100), 0.12),
 'T7': rnd(800),
 'T9': sl('ctg2',1801,2000) + rnd(900),
 'T10': rnd(700),
 'T11': rc(sl('ctg2',2101,2600)),
}
covs = {'T10': 0.5}
with open('genome.fasta','w') as f:
    for k,v in g.items(): f.write(f'>{k}\n{v}\n')
with open('genes.gff','w') as f:
    f.write('##gff-version 3\n')
    for i,c,s,e,st,_ in cds: f.write(f'{c}\tsim\tCDS\t{s}\t{e}\t.\t{st}\t0\tID={i};Name={i}\n')
with open('transcripts.fasta','w') as f, open('names.tsv','w') as n:
    for i,(k,v) in enumerate(T.items(), 1):
        name = f'NODE_{i}_length_{len(v)}_cov_{covs.get(k,10.0)}_g{i}_i0'
        f.write(f'>{name}\n{v}\n'); n.write(f'{k}\t{name}\n')
with open('cases.tsv','w') as f:
    for i,c,s,e,st,case in cds: f.write(f'{i}\t{c}:{s}-{e}({st})\t{case}\t{sl(c,s,e) if st=="+" else rc(sl(c,s,e))}\n')
