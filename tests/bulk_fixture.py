#!/usr/bin/env python3
"""Deterministic paired-end bulk fixture; no third-party Python packages."""
import argparse
import gzip
import random
from pathlib import Path


def generate(root):
    rng = random.Random(412)
    seq = list(''.join(rng.choices('ACGT', k=4096)))
    seq[499] = 'C'
    seq[799] = 'G'
    seq = ''.join(seq)
    (root / 'genome.fa').write_text('>chrTest\n' + '\n'.join(seq[i:i+80] for i in range(0, len(seq), 80)) + '\n')
    attrs = 'gene_id "gene1"; transcript_id "tx1"; gene_name "Gene1";'
    (root / 'genes.gtf').write_text(''.join(f'chrTest\tfixture\t{kind}\t101\t1500\t.\t+\t.\t{attrs}\n' for kind in ('gene', 'transcript', 'exon')))
    rows = ['sample\tr1\tr2\tdiscover_mutations']
    for sample in ('treated', 'control'):
        paths = [root / f'{sample}_R{i}.fastq.gz' for i in (1, 2)]
        with gzip.open(paths[0], 'wt') as r1, gzip.open(paths[1], 'wt') as r2:
            for i in range(24):
                start = 450 + i % 12
                first = list(seq[start:start+100])
                if sample == 'treated' and i < 8:
                    first[499-start] = 'T'
                # Nonoverlapping mate; control-only G>A is a selection sentinel.
                mate_start = 750 + i % 12
                second = list(seq[mate_start:mate_start+100])
                if sample == 'control' and i < 8:
                    second[799-mate_start] = 'A'
                second = ''.join(second).translate(str.maketrans('ACGT', 'TGCA'))[::-1]
                for handle, read in ((r1, ''.join(first)), (r2, second)):
                    handle.write(f'@{sample}_{i:03d}\n{read}\n+\n{"I"*100}\n')
        rows.append(f'{sample}\t{paths[0]}\t{paths[1]}\t{str(sample == "treated").lower()}')
    (root / 'samples.tsv').write_text('\n'.join(rows) + '\n')


def matrix_total(folder):
    with gzip.open(folder / 'matrix.mtx.gz', 'rt') as handle:
        lines = (line.split() for line in handle if line.strip() and not line.startswith('%'))
        _, _, nnz = map(int, next(lines))
        entries = list(lines)
        assert len(entries) == nnz, folder
        return sum(float(row[2]) for row in entries)


def check(root, reuse):
    if not reuse:
        assert (root / 'mutations/discovery-samples.txt').read_text().split() == ['treated']
        with (root / 'mutations/targets.vcf').open() as handle:
            records = [line.split('\t') for line in handle if not line.startswith('#')]
        assert [(r[0], int(r[1]), r[3], r[4]) for r in records] == [('chrTest', 500, 'C', 'T')], records
    for sample, ref, alt in [('treated', 16, 8), ('control', 24, 0)]:
        if not reuse:
            assert (root / sample / 'star/nelrune.mapper.bam').stat().st_size > 0
        raw = root / sample / 'nelrune/raw'
        for layer, expected in [('exprs', 24), ('ref', ref), ('alt', alt)]:
            observed = matrix_total(raw / layer)
            assert observed == expected, (sample, layer, observed, expected)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['generate', 'check'])
    parser.add_argument('root', type=Path)
    parser.add_argument('--reuse', action='store_true')
    args = parser.parse_args()
    if args.action == 'generate':
        generate(args.root.resolve())
    else:
        check(args.root, args.reuse)
