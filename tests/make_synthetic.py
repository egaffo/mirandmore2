#!/usr/bin/env python
"""Build a small synthetic miR&moRe2 project with known small RNA read counts.

OUTDIR gets genome.fa (2 random chromosomes with designed hairpins),
hsa_test.gff3 (miRBase-like annotation), the reads of 2 samples in data/,
meta.csv, vars.py and truth.tsv (the inserted small RNAs and read counts).
check_results.py compares the pipeline results with the designed counts.

Hairpins (RNA orientation, 1-based on the 144-nt EXTENDED precursor, EXTENDED_N=30):
  31-40 pre flank | 41-62 5p arm | 63-82 loop | 83-104 3p arm | 105-114 pre flank
Read inserts (extended precursor coordinates):
  5' moR 19-38, 5p 41-62, loop 64-81, 3p 83-104, 3' moR 107-126.

Annotated precursors: hsa-mir-A (5p and 3p matures), hsa-mir-B (single 5p
mature), hsa-mir-C (single 3p mature), hsa-mir-D-1/hsa-mir-D-2 (identical
paralogs, same mature name), hsa-mir-E (minus strand, 5p and 3p matures).
The 3' moR of hsa-mir-A is sequenced as 20-nt reads in the first sample and
as 18-nt reads in the second one.
"""
import random, gzip, os, argparse

ap = argparse.ArgumentParser(description = __doc__,
                             formatter_class = argparse.RawDescriptionHelpFormatter)
ap.add_argument('out', metavar = 'OUTDIR')
ap.add_argument('--trimmed', action = 'store_true',
                help = 'reads without adapter (for NOADAPTER = True), plus long '
                       '(35 nt), short (10 nt) and empty reads')
ap.add_argument('--novel', action = 'store_true',
                help = 'add an UNANNOTATED minus-strand hairpin (chr2:40001-40084) '
                       "with reads of its mature (5p arm) and star (3p arm, 2-nt 3' overhang)")
ap.add_argument('--nomature', action = 'store_true',
                help = 'add a precursor (hsa-mir-F) annotated without mature '
                       'miRNAs, with reads on its 5p arm')
ap.add_argument('--gtf', action = 'store_true',
                help = 'write genes.gtf: a gene annotation NOT sorted by chromosome, '
                       'with an exon in two transcripts, over the --novel locus')
ap.add_argument('--same-file-names', action = 'store_true',
                help = 'write the reads of every sample to a file with the same name, '
                       'in a directory per sample: data/<sample>/reads.fastq.gz')
ap.add_argument('--names', default = 'sampleA,sampleB',
                help = 'the two sample names (default: %(default)s)')
ap.add_argument('--vars', default = '',
                help = "extra lines for vars.py, separated by ';'")
ap.add_argument('--gff-prefix', default = '', metavar = 'PREFIX',
                help = 'prepend PREFIX to the chromosome names of the GFF '
                       '(for CHRM_PREFIX_TO_REMOVE)')
ap.add_argument('--seed', type = int, default = 7,
                help = 'the random seed: another seed makes another genome and '
                       'other reads (default: %(default)s)')
args = ap.parse_args()

random.seed(args.seed)
out = args.out
os.makedirs(os.path.join(out, 'data'), exist_ok=True)

COMP = str.maketrans('ACGT', 'TGCA')
def rc(s): return s.translate(COMP)[::-1]
def rnd(n): return ''.join(random.choice('ACGT') for _ in range(n))

def hairpin():
    arm5 = rnd(22)
    loop = rnd(20)  # unique 20-nt loop per hairpin
    return rnd(10) + arm5 + loop + rc(arm5) + rnd(10)   # 84 nt

chrom = {'chr1': list(rnd(60000)), 'chr2': list(rnd(60000))}
D = hairpin()                      # paralog pair D-1 / D-2 share the same 84-nt hairpin
# name, chrom, genomic start (1-based) of the 84-nt precursor, strand, hairpin, annotated matures
pres = [
    ('hsa-mir-A',   'chr1',  5001, '+', hairpin(), ['5p', '3p']),
    ('hsa-mir-B',   'chr1', 15001, '+', hairpin(), ['5p']),        # single 5p mature
    ('hsa-mir-D-1', 'chr1', 25001, '+', D,         ['5p']),        # paralog 1
    ('hsa-mir-E',   'chr1', 35001, '-', hairpin(), ['5p', '3p']),  # minus strand
    ('hsa-mir-C',   'chr2',  5001, '+', hairpin(), ['3p']),        # single 3p mature
    ('hsa-mir-D-2', 'chr2', 20001, '+', D,         ['5p']),        # paralog 2
]
F = hairpin()
NOVEL = hairpin()
if args.nomature:
    pres.append(('hsa-mir-F', 'chr2', 30001, '+', F, []))         # no annotated mature
for name, c, start, strand, hp, _ in pres:
    seq = hp if strand == '+' else rc(hp)
    chrom[c][start - 1:start - 1 + len(seq)] = list(seq)
NOVEL_START = 40001
if args.novel:                                                    # unannotated, minus strand
    chrom['chr2'][NOVEL_START - 1:NOVEL_START - 1 + 84] = list(rc(NOVEL))

with open(os.path.join(out, 'genome.fa'), 'w') as f:
    for c, s in chrom.items():
        s = ''.join(s)
        f.write('>' + c + '\n' + '\n'.join(s[i:i + 60] for i in range(0, len(s), 60)) + '\n')

def ext_seq(c, start, strand):  # 144-nt extended precursor in RNA orientation
    g = ''.join(chrom[c][start - 31:start - 1 + 84 + 30])
    return g if strand == '+' else rc(g)

gff = ['##gff-version 3']
mid = 1
mature_names = {}
for i, (name, c, start, strand, hp, arms) in enumerate(pres, 1):
    end = start + 83
    gff.append('\t'.join([args.gff_prefix + c, '.', 'miRNA_primary_transcript', str(start), str(end), '.', strand, '.',
                          'ID=MI%07d;Alias=MI%07d;Name=%s' % (i, i, name)]))
    for arm in arms:
        rs, re_ = (11, 32) if arm == '5p' else (53, 74)          # coords within the 84-nt precursor
        if strand == '+':
            gs, ge = start + rs - 1, start + re_ - 1
        else:
            gs, ge = end - re_ + 1, end - rs + 1
        base = name.replace('mir', 'miR')
        if name.startswith('hsa-mir-D'):
            base = 'hsa-miR-D'
        mname = base + '-' + arm
        mimat = 'MIMAT%07d' % (mid if not name.endswith('D-2') else mature_names['hsa-miR-D-5p'])
        if name.endswith('D-2'):
            mimat += '_1'
        else:
            mature_names[mname] = mid
            mid += 1
        gff.append('\t'.join([args.gff_prefix + c, '.', 'miRNA', str(gs), str(ge), '.', strand, '.',
                              'ID=%s;Alias=%s;Name=%s;Derives_from=MI%07d' % (mimat, mimat.split('_')[0], mname, i)]))
open(os.path.join(out, 'hsa_test.gff3'), 'w').write('\n'.join(gff) + '\n')

if args.gtf:
    ## chr2 before chr1 (not sorted) and an exon shared by two transcripts
    gtf = ['#!genome-build synthetic',
           'chr2\tsrc\texon\t39990\t40100\t.\t-\t.\tgene_id "NOV1"; transcript_id "NOV1.1"; gene_name "novel_gene";',
           'chr2\tsrc\texon\t39990\t40100\t.\t-\t.\tgene_id "NOV1"; transcript_id "NOV1.2"; gene_name "novel_gene";',
           'chr1\tsrc\texon\t100\t200\t.\t+\t.\tgene_id "G1"; transcript_id "G1.1"; gene_name "gene1";']
    open(os.path.join(out, 'genes.gtf'), 'w').write('\n'.join(gtf) + '\n')

ADAPTER = '' if args.trimmed else 'TGGAATTCTCGGGTGCCAAGG' + 'ATCTCGTATGCCGTCTTCTGCTTGAAAAAAAAAAAAA'
def fq_records(insert, n, tag):
    read = (insert + ADAPTER)[:50]
    return ['@%s_%d\n%s\n+\n%s\n' % (tag, k, read, 'I' * len(read)) for k in range(n)]

E = {p[0]: ext_seq(p[1], p[2], p[3]) for p in pres}
if args.novel:
    E['novel'] = ext_seq('chr2', NOVEL_START, '-')
def sub(pre, s, e): return E[pre][s - 1:e]

common = [  # (pre, start, end, count) in extended-precursor coordinates
    ('hsa-mir-A', 41, 62, 200), ('hsa-mir-A', 83, 104, 100), ('hsa-mir-A', 64, 81, 25),
    ('hsa-mir-B', 41, 62, 150), ('hsa-mir-B', 64, 81, 40), ('hsa-mir-B', 83, 104, 30), ('hsa-mir-B', 107, 126, 25),
    ('hsa-mir-C', 19, 38, 20), ('hsa-mir-C', 41, 62, 30), ('hsa-mir-C', 64, 81, 30), ('hsa-mir-C', 83, 104, 120),
    ('hsa-mir-D-1', 41, 62, 60),
    ('hsa-mir-E', 19, 38, 15), ('hsa-mir-E', 41, 62, 80), ('hsa-mir-E', 83, 104, 50),
]
if args.nomature:
    common.append(('hsa-mir-F', 41, 62, 50))
if args.novel:
    # mature on the 5p arm (RNA orientation) and star with 2-nt 3' overhangs (ext 85-106)
    common += [('novel', 41, 62, 300), ('novel', 85, 106, 60)]
names = args.names.split(',')
samples = {
    names[0]: common + [('hsa-mir-A', 107, 126, 30)],   # 3' moR of mir-A as 20-nt reads
    names[1]: common + [('hsa-mir-A', 107, 124, 30)],   # same moR locus, 18-nt reads (2 nt shorter)
}
extra = []
if args.trimmed:   # reads only the NOADAPTER path sees: too long, too short, empty
    extra = [('@long_%d\n%s\n+\n%s\n' % (k, rnd(35), 'I' * 35)) for k in range(5)] + \
            [('@short_%d\n%s\n+\n%s\n' % (k, rnd(10), 'I' * 10)) for k in range(3)] + \
            ['@empty_0\n\n+\n\n']
meta = ['sample;file;condition']
for s, spec in samples.items():
    recs = []
    for pre, a, b, n in spec:
        recs += fq_records(sub(pre, a, b), n, '%s_%s_%d' % (s, pre, a))
    recs += extra
    random.shuffle(recs)
    fn = os.path.join('data', s, 'reads.fastq.gz') if args.same_file_names \
         else os.path.join('data', s + '.fastq.gz')
    os.makedirs(os.path.dirname(os.path.join(out, fn)), exist_ok = True)
    with gzip.open(os.path.join(out, fn), 'wt') as f:
        f.writelines(recs)
    meta.append('%s;%s;%s' % (s, fn, s[-1]))
open(os.path.join(out, 'meta.csv'), 'w').write('\n'.join(meta) + '\n')
v = ("CPUS = '2'\nGFF_FILE = 'hsa_test.gff3'\nGENOME = 'genome.fa'\n"
     "ADAPTER = 'TGGAATTCTCGGGTGCCAAGG'\nMETA = 'meta.csv'\n")
for kv in [x for x in args.vars.split(';') if x.strip()]:
    v += kv.strip() + '\n'
open(os.path.join(out, 'vars.py'), 'w').write(v)
# truth table of inserted sRNAs for later comparison
with open(os.path.join(out, 'truth.tsv'), 'w') as f:
    f.write('sample\tpre\text_start\text_end\treads\tseq\n')
    for s, spec in samples.items():
        for pre, a, b, n in spec:
            f.write('%s\t%s\t%d\t%d\t%d\t%s\n' % (s, pre, a, b, n, sub(pre, a, b)))
