#!/usr/bin/env python
"""Compare results/raw_data.txt of a synthetic project (see make_synthetic.py)
with the read counts the project was designed with.

usage: check_results.py PROJECT_DIR [--novel] [--samples A,B]

  --novel    the project was made with --novel and run with
             PREDICT_NOVEL_PREMIRS = True: also expect the novel miRNA and
             its sister (the miRDeep2 precursor number is not checked)
  --samples  the sample names (default sampleA,sampleB)

Exit status: 0 if every expected small RNA has the designed count in every
sample and nothing unexpected is reported, 1 otherwise, 2 if the results
are missing.
"""
import sys, re, csv, os, argparse

ap = argparse.ArgumentParser(description = 'Check a synthetic project results')
ap.add_argument('project')
ap.add_argument('--novel', action = 'store_true')
ap.add_argument('--samples', default = 'sampleA,sampleB')
args = ap.parse_args()
samples = args.samples.split(',')

## designed read counts, the same in every sample (see make_synthetic.py)
expected = {
    'hsa-loop-A': 25, 'hsa-loop-B': 40, 'hsa-loop-C': 30,
    'hsa-miR-A-3p': 100, 'hsa-miR-A-5p': 200, 'hsa-miR-B-3p': 30, 'hsa-miR-B-5p': 150,
    'hsa-miR-C-3p': 120, 'hsa-miR-C-5p': 30, 'hsa-miR-D-5p': 60,
    'hsa-miR-E-3p': 50, 'hsa-miR-E-5p': 80,
    'hsa-moR-A-3p': 30, 'hsa-moR-B-3p': 25, 'hsa-moR-C-5p': 20, 'hsa-moR-E-5p': 15,
}
if args.novel:
    expected['putative_new-miR-chr2_NN-5p'] = 300
    expected['putative_new-miR-chr2_NN-3p'] = 60

raw_data = os.path.join(args.project, 'results', 'raw_data.txt')
if not os.path.exists(raw_data):
    print('FAIL: %s not found' % raw_data)
    sys.exit(2)

got = {}
with open(raw_data) as f:
    for r in csv.DictReader(f, delimiter = '\t'):
        name = re.sub(r'(putative_new-miR-chr2)_\d+', r'\1_NN', r['name'])
        got[name] = dict((s, int(r[s])) for s in samples if s in r)

problems = []
for name, n in sorted(expected.items()):
    counts = got.get(name)
    if counts is None:
        problems.append('missing %s (expected %d reads per sample)' % (name, n))
    elif any(counts.get(s) != n for s in samples):
        problems.append('%s: expected %d reads per sample, got %s' % (name, n, counts))
for name in sorted(set(got) - set(expected)):
    problems.append('unexpected %s: %s' % (name, got[name]))

for p in problems:
    print('  ' + p)
print('%s: %d/%d expected small RNAs correct in %s' %
      ('PASS' if not problems else 'FAIL',
       sum(1 for k in expected if got.get(k) and all(got[k].get(s) == expected[k] for s in samples)),
       len(expected), ', '.join(samples)))
sys.exit(1 if problems else 0)
