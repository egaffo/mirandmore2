#!/usr/bin/env python
"""Unit tests of miR&moRe2 components that run without the external tools.

    python tests/test_units.py      (exit status 1 if any test fails)
    pytest tests/                   (same tests, if pytest is installed)

Only Python is needed; test_filter_trimmed also needs HTSeq, and
test_run_parameters and test_run_info_parameters need SCons: they are
skipped without them.

The precursor tests use a 140-nt (extended) precursor folded as:
flank 1-30, 5p arm 31-52 paired with the 3p arm 88-109, loop 53-87,
flank 110-140. Read packs are given as (start, end, read count).
"""
import os, re, sys, pickle, subprocess, tempfile, unittest, hashlib

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
MIRANDMORE_HOME = os.path.dirname(TESTS_DIR)
LIB = os.path.join(MIRANDMORE_HOME, 'lib')
UTILS = os.path.join(MIRANDMORE_HOME, 'src', 'utils')
sys.path.insert(0, LIB)

import rna
from rna import PreAnnotation, PreExactResultSet
from RNAMachine import rna_generator
from reference import (make_manifest, write_manifest, read_manifest, compare,
                       parse_tool_version, version_from_output, tool_versions,
                       version_note, sha256_file,
                       hairpin_parameters, hairpin_files, HAIRPIN_FOLDER_FILES,
                       cleaned_folder, project_cleaned_ancestor, genome_index_files,
                       missing_files, MANIFEST_NAME, STAMP_NAME, LOCK_NAME)

PRE_LEN = 140
STRUCTURE = '.' * 30 + '(' * 22 + '.' * 35 + ')' * 22 + '.' * 31
SLOTS = ['five_prime_mor', 'five_prime_mir', 'loop', 'three_prime_mir', 'three_prime_mor']
## 5p arm, loop, 3p arm, 3' flank (moR)
FULL = [(31, 52, 100), (60, 80, 50), (88, 109, 30), (112, 131, 20)]


def make_presummary(tmp, pre, matures, packs, min_morna_len = 18):
    '''Assign the read packs to the elements of a precursor with the given
    known matures [(name, start, end)], as mir_discretizer.py does.
    Returns (PreSummary, assignment errors, mature table file).'''
    mature_table = os.path.join(tmp, pre + '_mature-table.txt')
    with open(mature_table, 'w') as f:
        for name, start, end in matures:
            f.write('\t'.join(['chr1', pre, name, '+', str(start), str(end),
                               str(PRE_LEN)]) + '\n')
    annotations = os.path.join(tmp, pre + '_annotations.blob')
    with open(annotations, 'wb') as f:
        pickle.dump({pre: PreAnnotation(pre, 'N' * PRE_LEN, STRUCTURE, -40.0)}, f)
    exact = PreExactResultSet()
    for start, end, count in packs:
        exact.add((b'N' * (end - start + 1), pre, start, end, count))
    presummary = rna.PreSummary(pre, rna.build_pre_to_mature_table(mature_table),
                                rna.Oracle(mature_table, annotations),
                                min_morna_len, 'hsa', 3, 14, 3)
    errors = presummary.populate(rna_generator(exact[pre], 4))
    return presummary, errors, mature_table


def assigned(presummary):
    '''{element slot: (name, start, end)} of the assigned elements'''
    elements = {}
    for slot in SLOTS:
        obj = getattr(presummary, slot)
        if obj:
            elements[slot] = (obj.name, obj.start, obj.end)
    return elements


def read_names(fastq):
    '''names of the reads in a FASTQ file (4 lines per read)'''
    with open(fastq) as f:
        return [l[1:].strip() for i, l in enumerate(f) if i % 4 == 0]


def run_script(script, args, cwd):
    env = dict(os.environ)
    env['PYTHONPATH'] = LIB + os.pathsep + env.get('PYTHONPATH', '')
    return subprocess.run([sys.executable, os.path.join(UTILS, script)] + args,
                          cwd = cwd, env = env, stdout = subprocess.PIPE,
                          stderr = subprocess.PIPE, universal_newlines = True)


## ---------- small RNA assignment in the precursors (lib/rna.py) ----------

def test_loop_single_5p_mature():
    '''loop of a precursor whose only known mature is the 5p one'''
    with tempfile.TemporaryDirectory() as tmp:
        ps, errors, _ = make_presummary(tmp, 'hsa-mir-A-ext',
                                        [('hsa-miR-A-5p', 31, 52)], FULL)
    got = assigned(ps)
    assert got['loop'] == ('hsa-loop-A', 60, 80), got
    assert got['three_prime_mir'] == ('hsa-miR-A-3p', 88, 109), got
    assert got['three_prime_mor'] == ('hsa-moR-A-3p', 112, 131), got
    assert not errors, errors


def test_loop_single_3p_mature():
    '''loop of a precursor whose only known mature is the 3p one'''
    with tempfile.TemporaryDirectory() as tmp:
        ps, errors, _ = make_presummary(tmp, 'hsa-mir-B-ext',
                                        [('hsa-miR-B-3p', 88, 109)], FULL)
    got = assigned(ps)
    assert got['loop'] == ('hsa-loop-B', 60, 80), got
    assert got['five_prime_mir'] == ('hsa-miR-B-5p', 31, 52), got
    assert not errors, errors


def test_loop_single_5p_mature_without_3p_reads():
    '''the loop is placed using the shadow of the known mature (mock)'''
    with tempfile.TemporaryDirectory() as tmp:
        ps, errors, _ = make_presummary(tmp, 'hsa-mir-H-ext',
                                        [('hsa-miR-H-5p', 31, 52)],
                                        [(31, 52, 100), (60, 80, 50)])
    got = assigned(ps)
    assert got['loop'] == ('hsa-loop-H', 60, 80), got
    assert 'three_prime_mir' not in got, got
    assert not errors, errors


def test_two_known_matures():
    with tempfile.TemporaryDirectory() as tmp:
        ps, errors, _ = make_presummary(tmp, 'hsa-mir-K-ext',
                                        [('hsa-miR-K-5p', 31, 52),
                                         ('hsa-miR-K-3p', 88, 109)], FULL)
    assert assigned(ps) == {'five_prime_mir': ('hsa-miR-K-5p', 31, 52),
                            'loop': ('hsa-loop-K', 60, 80),
                            'three_prime_mir': ('hsa-miR-K-3p', 88, 109),
                            'three_prime_mor': ('hsa-moR-K-3p', 112, 131)}
    assert not errors, errors


def test_unassignable_pack_does_not_drop_others():
    '''the 5' moR waits in the stack for the 5p sister: an unassignable
    pack (18 nt, shorter than MIN_MORNA_LEN = 19) must not drop it'''
    with tempfile.TemporaryDirectory() as tmp:
        ps, errors, _ = make_presummary(tmp, 'hsa-mir-G-ext',
                                        [('hsa-miR-G-3p', 88, 109)],
                                        [(8, 27, 20), (31, 52, 30),
                                         (88, 109, 120), (112, 129, 15)],
                                        min_morna_len = 19)
    got = assigned(ps)
    assert got['five_prime_mor'] == ('hsa-moR-G-5p', 8, 27), got
    assert got['five_prime_mir'] == ('hsa-miR-G-5p', 31, 52), got
    assert len(errors) == 1, errors


def test_min_morna_len_is_inclusive():
    matures = [('hsa-miR-M-5p', 31, 52), ('hsa-miR-M-3p', 88, 109)]
    with tempfile.TemporaryDirectory() as tmp:
        ps18, errors18, _ = make_presummary(tmp, 'hsa-mir-M-ext', matures,
                                            [(31, 52, 100), (88, 109, 30), (112, 129, 20)])
        ps17, errors17, _ = make_presummary(tmp, 'hsa-mir-M-ext', matures,
                                            [(31, 52, 100), (88, 109, 30), (112, 128, 20)])
    assert assigned(ps18)['three_prime_mor'] == ('hsa-moR-M-3p', 112, 129)
    assert errors18 == [], errors18
    assert 'three_prime_mor' not in assigned(ps17)
    assert len(errors17) == 1, errors17


def test_precursor_without_known_mature():
    '''the packs cannot be assigned: errors are returned, nothing raised'''
    with tempfile.TemporaryDirectory() as tmp:
        ps, errors, _ = make_presummary(tmp, 'hsa-mir-F-ext', [], [(31, 52, 50)])
    assert assigned(ps) == {}
    assert len(errors) == 1, errors


def test_sister_names():
    mature_5p = rna.Mature('x', 'x-5p', 31, 52, '5p')
    expected = {'hsa-mir-21-ext': 'hsa-miR-21-3p',
                'rno-mir-21-ext': 'rno-miR-21-3p',
                'dre-mir-21-ext': 'dre-miR-21-3p',
                'hsa-mir-548ar-ext': 'hsa-miR-548ar-3p',
                'hsa-let-7a-1-ext': 'hsa-let-7a-1-3p',
                'putative_new-mir-chr2_27-ext': 'putative_new-miR-chr2_27-3p'}
    for pre, name in expected.items():
        assert rna.name_of_sister(pre, mature_5p) == name, (pre, rna.name_of_sister(pre, mature_5p))


## ---------- utilities (src/utils) ----------

def test_merged_srna_table():
    '''pre_summary_to_mature_table.py merges the elements of all samples:
    one row per small RNA, with the coordinates supported by more reads'''
    matures = [('hsa-miR-A-5p', 31, 52), ('hsa-miR-A-3p', 88, 109)]
    with tempfile.TemporaryDirectory() as tmp:
        ps1, _, mature_table = make_presummary(tmp, 'hsa-mir-A-ext', matures,
                                               [(31, 52, 100), (88, 109, 30), (112, 131, 20)])
        ps2, _, _ = make_presummary(tmp, 'hsa-mir-A-ext', matures,
                                    [(31, 52, 100), (88, 109, 30), (112, 129, 50)])
        ps_nomature, _, _ = make_presummary(tmp, 'hsa-mir-F-ext', [], [(31, 52, 50)])
        blobs = []
        for i, data in enumerate([{'hsa-mir-A-ext': ps1},
                                  {'hsa-mir-A-ext': ps2, 'hsa-mir-F-ext': ps_nomature}]):
            blobs.append(os.path.join(tmp, 'sample%d_pre_summary.blob' % i))
            with open(blobs[-1], 'wb') as f:
                pickle.dump(data, f)
        out = os.path.join(tmp, 'merged.txt')
        r = run_script('pre_summary_to_mature_table.py',
                       ['-m', mature_table, '-o', out, '-p'] + blobs, tmp)
        assert r.returncode == 0, r.stderr
        assert 'hsa-mir-F-ext' in r.stderr          # warned and skipped
        rows = [l.rstrip('\n').split('\t') for l in open(out)]
    assert [(r[1], r[2], r[4], r[5]) for r in rows] == \
        [('hsa-mir-A-ext', 'hsa-miR-A-5p', '31', '52'),
         ('hsa-mir-A-ext', 'hsa-miR-A-3p', '88', '109'),
         ('hsa-mir-A-ext', 'hsa-moR-A-3p', '112', '129')], rows


def test_novel_mature_coordinates():
    '''parse_mrd_to_gff.py: miRDeep2 offsets are relative to the precursor
    5' end, i.e. to the genomic end on the minus strand'''
    exp = 'f' * 10 + 'M' * 22 + 'l' * 20 + 'S' * 22 + 'f' * 10   # mature on the 5' arm
    with tempfile.TemporaryDirectory() as tmp:
        for strand, coords in (('-', ('1053', '1074')), ('+', ('1011', '1032'))):
            mrd = os.path.join(tmp, 'output.mrd')
            with open(mrd, 'w') as f:
                f.write('>chr1_7\nscore total\t\t\t 12.3\nexp                      ' + exp + '\n')
            pre_coords = os.path.join(tmp, 'precursors.coords')
            with open(pre_coords, 'w') as f:
                f.write('>chr1_7\t%s\t1001\t1084\n' % strand)
            out = os.path.join(tmp, 'predicted.gff3')
            r = run_script('parse_mrd_to_gff.py', ['-i', mrd, '-c', pre_coords,
                                                   '-p', 'putative_new', '-o', out], tmp)
            assert r.returncode == 0, r.stderr
            mature = [l.split('\t') for l in open(out) if '\tmiRNA\t' in l][0]
            assert (mature[3], mature[4]) == coords, (strand, mature)
            assert 'Name=putative_new-miR-chr1_7-5p;' in mature[8], (strand, mature)


def test_results_gff_reports_paralogous_loci():
    '''gff2maturetable.py -r: a mature name annotated in two precursors is
    reported at both loci'''
    gff = ['chr1\t.\tmiRNA_primary_transcript\t971\t1114\t.\t+\t.\tID=MI1;Alias=MI1;Name=hsa-mir-X-1-ext',
           'chr2\t.\tmiRNA_primary_transcript\t1971\t2114\t.\t+\t.\tID=MI2;Alias=MI2;Name=hsa-mir-X-2-ext',
           'chr1\t.\tmiRNA\t1011\t1032\t.\t+\t.\tID=MIMAT1;Alias=MIMAT1;Name=hsa-miR-X-5p;Derives_from=MI1',
           'chr2\t.\tmiRNA\t2011\t2032\t.\t+\t.\tID=MIMAT1_1;Alias=MIMAT1;Name=hsa-miR-X-5p;Derives_from=MI2']
    table = ['mock\thsa-mir-X-1-ext\thsa-miR-X-5p\t.\t41\t62',
             'mock\thsa-mir-X-2-ext\thsa-miR-X-5p\t.\t41\t62']
    with tempfile.TemporaryDirectory() as tmp:
        with open(os.path.join(tmp, 'ext.gff3'), 'w') as f:
            f.write('\n'.join(gff) + '\n')
        with open(os.path.join(tmp, 'table.txt'), 'w') as f:
            f.write('\n'.join(table) + '\n')
        r = run_script('gff2maturetable.py', ['-r', '-g', 'ext.gff3', '-m', 'table.txt'], tmp)
    assert r.returncode == 0, r.stderr
    loci = sorted((l.split('\t')[0], l.split('\t')[3]) for l in r.stdout.splitlines())
    assert loci == [('chr1', '1011'), ('chr2', '2011')], loci


def test_filter_trimmed():
    '''mean quality without uint8 overflow (NumPy >= 2), empty/short reads
    discarded, long reads saved apart, parallel workers (-j 2)'''
    try:
        import HTSeq
    except ImportError:
        raise unittest.SkipTest('HTSeq is not installed')
    reads = [('ok', 'ACGTACGTACGTACGTACGTAC', 'I' * 22),     # Q40
             ('q31', 'ACGTACGTACGTACGTACGTAC', '@' * 22),    # Q31: mean above 30
             ('empty', '', ''),
             ('short', 'ACGTACGTAC', 'I' * 10),
             ('long', 'ACGT' * 8 + 'ACG', 'I' * 35),
             ('lowq', 'ACGTACGTACGTACGTACGTAC', 'IIIII##IIIIIIIIIIIIIII')]
    with tempfile.TemporaryDirectory() as tmp:
        fq = os.path.join(tmp, 'reads.fq')
        with open(fq, 'w') as f:
            for name, seq, qual in reads:
                f.write('@%s\n%s\n+\n%s\n' % (name, seq, qual))
        r = run_script('filter_trimmed.py', ['-i', fq, '-o', 'kept.fq', '-L', 'long.fq',
                                             '-r', 'report.txt', '-l', '30', '-m', '15',
                                             '-q', '30', '-e', 'phred', '-p', '20', '-j', '2'], tmp)
        assert r.returncode == 0, r.stderr
        kept = read_names(os.path.join(tmp, 'kept.fq'))
        long_reads = read_names(os.path.join(tmp, 'long.fq'))
        report = open(os.path.join(tmp, 'report.txt')).read()
    assert kept == ['ok', 'q31'], kept
    assert long_reads == ['long'], long_reads
    for line in ['6 processed reads',
                 '1 reads discarded because 2 or more bases had quality < 20',
                 '0 reads discarded because mean quality was < 30',
                 '1 reads were > 30 nt long',
                 '2 reads discarded because empty or < 15 nt long']:
        assert line in report, report


def _requirements(lines):
    '''{package: version constraint} from YAML list items ("- name spec"),
    with the constraint written without spaces and "=1.2" written "1.2".'''
    reqs = {}
    for line in lines:
        item = line.split('#')[0].strip()
        if not item.startswith('- '):
            continue
        item = item[2:].strip()
        name = re.match(r'[A-Za-z0-9_.\-]+', item).group(0)
        spec = item[len(name):].replace(' ', '')
        if spec.startswith('=') and not spec.startswith('=='):
            spec = spec[1:]
        reqs[name] = spec
    return reqs


def test_conda_recipe_in_sync():
    '''environment.yml and the conda recipe list the same dependencies,
    with the same constraints (except for Python), and the recipe has the
    version in VERSION. Skipped in an installed package (no recipe).'''
    env_file = os.path.join(MIRANDMORE_HOME, 'environment.yml')
    recipe_file = os.path.join(MIRANDMORE_HOME, 'conda', 'recipe', 'meta.yaml')
    if not (os.path.exists(env_file) and os.path.exists(recipe_file)):
        raise unittest.SkipTest('no environment.yml or conda recipe')
    env_lines = open(env_file).read().split('\n')
    env = _requirements(env_lines[env_lines.index('dependencies:') + 1:])
    recipe = open(recipe_file).read()
    run = recipe.split('\n  run:\n', 1)[1].split('\n\n', 1)[0].split('\n')
    run = _requirements(run)
    assert sorted(env) == sorted(run), \
        'only in environment.yml: %s; only in the recipe: %s' % \
        (sorted(set(env) - set(run)), sorted(set(run) - set(env)))
    differ = [p for p in env if p != 'python' and env[p] != run[p]]
    assert not differ, 'different constraints: ' + \
        ', '.join('%s %r vs %r' % (p, env[p], run[p]) for p in differ)
    version = open(os.path.join(MIRANDMORE_HOME, 'VERSION')).read().strip()
    assert '{%% set version = "%s" %%}' % version in recipe, \
        'the recipe version is not the one in VERSION (%s)' % version


def _manifest_fixture(tmp):
    g = os.path.join(tmp, 'g.fa')
    a = os.path.join(tmp, 'a.gff')
    open(g, 'w').write('>c\nACGT\n')
    open(a, 'w').write('x\n')
    params = {'EXTENDED_N': '30', 'CHRM_PREFIX_TO_REMOVE': ''}
    tools = {'bedtools': '2.31.1', 'RNAfold': '2.6.4'}
    m = make_manifest('hairpins', {'GENOME': g, 'GFF_FILE': a}, params, tools, '0.4.0')
    return g, a, params, tools, m


def test_manifest_round_trip_and_match():
    with tempfile.TemporaryDirectory() as d:
        g, a, params, tools, m = _manifest_fixture(d)
        write_manifest(d, m)
        assert read_manifest(d) == m
        assert read_manifest(os.path.join(d, 'nowhere')) is None
        assert m['format'] == 1 and m['kind'] == 'hairpins'
        assert m['mirandmore_version'] == '0.4.0'
        assert m['inputs']['GENOME']['sha256'] == hashlib.sha256(b'>c\nACGT\n').hexdigest()
        assert m['inputs']['GENOME']['size'] == 8
        assert compare(m, 'hairpins', {'GENOME': sha256_file(g), 'GFF_FILE': sha256_file(a)},
                       params, tools) == []


def test_manifest_differences():
    with tempfile.TemporaryDirectory() as d:
        g, a, params, tools, m = _manifest_fixture(d)
        sums = {'GENOME': sha256_file(g), 'GFF_FILE': hashlib.sha256(b'other').hexdigest()}
        msgs = compare(m, 'hairpins', sums, dict(params, EXTENDED_N='25'),
                       dict(tools, RNAfold='2.7.0'))
        assert "EXTENDED_N: folder '30', run '25'" in msgs
        assert any(x.startswith('GFF_FILE: folder built from ') for x in msgs)
        assert "RNAfold: folder '2.6.4', run '2.7.0'" in msgs
        assert len(msgs) == 3
        assert compare(None, 'hairpins', {}, {}, {})[0].startswith('no mirandmore_reference.json')
        assert compare(dict(m, kind='genome_index'), 'hairpins', sums, params, tools) == \
            ['kind: folder genome_index, expected hairpins']
        assert compare(dict(m, format=2), 'hairpins', sums, params, tools) == \
            ['format: folder 2, this miR&moRe2 1']


def test_manifest_robustness():
    with tempfile.TemporaryDirectory() as d:
        g, a, params, tools, m = _manifest_fixture(d)
        sums = {'GENOME': sha256_file(g), 'GFF_FILE': sha256_file(a)}
        # int run value against the str stored in the folder
        assert compare(m, 'hairpins', sums, dict(params, EXTENDED_N=30), tools) == []
        # input / parameter / tool missing from the folder
        msgs = compare(m, 'hairpins', dict(sums, EXTRA='f' * 64),
                       dict(params, NEW='1'), dict(tools, bowtie='1.3.1'))
        assert 'EXTRA: folder has no EXTRA, run uses a file with sha256 ' + 'f' * 12 in msgs
        assert "NEW: folder None, run '1'" in msgs
        assert "bowtie: folder None, run '1.3.1'" in msgs and len(msgs) == 3
        # unreadable manifests
        open(os.path.join(d, 'mirandmore_reference.json'), 'w').write('{oops')
        bad = read_manifest(d)
        msgs = compare(bad, 'hairpins', sums, params, tools)
        assert len(msgs) == 1 and msgs[0].startswith('mirandmore_reference.json is unreadable: ')
        open(os.path.join(d, 'mirandmore_reference.json'), 'w').write('[1]')
        assert compare(read_manifest(d), 'hairpins', sums, params, tools)[0].startswith(
            'mirandmore_reference.json is unreadable')
        # null / malformed sections
        n = dict(m, inputs=None, parameters=None, tools=[1])
        msgs = compare(n, 'hairpins', sums, params, tools)
        assert len(msgs) == 6 and 'GENOME: folder has no GENOME, run uses a file with sha256 ' + sums['GENOME'][:12] in msgs
        n = dict(m, inputs={'GENOME': {}, 'GFF_FILE': {'sha256': 'abc'}})
        assert len(compare(n, 'hairpins', sums, params, tools)) == 2


def test_parse_tool_version():
    assert parse_tool_version('bedtools v2.31.1') == '2.31.1'
    assert parse_tool_version('RNAfold 2.6.4') == '2.6.4'
    assert parse_tool_version('/opt/bin/bowtie-align-s version 1.3.1') == '1.3.1'
    assert parse_tool_version('/envs/mnm2-0.4/bin/bowtie-align-s version 1.3.1') == '1.3.1'
    assert parse_tool_version('no version') == ''


def test_version_note():
    with tempfile.TemporaryDirectory() as d:
        m = _manifest_fixture(d)[4]
    assert version_note(m, '0.4.0') is None
    assert version_note(m, '0.5.0') == 'note: folder built with miR&moRe2 0.4.0, this is 0.5.0'


def test_run_parameters():
    try:
        from SCons.Variables import Variables
    except ImportError:
        raise unittest.SkipTest('SCons is not installed')
    import parameters
    v = Variables(None)
    parameters.add_run_parameters(v)
    keys = list(v.keys())
    assert 'HAIRPINS_DIR' in keys and 'BOWTIE_GENOME_INDEX' in keys
    assert keys.index('HAIRPINS_DIR') == keys.index('BOWTIE_GENOME_INDEX') + 1
    assert len(keys) == 38   # the 37 of main.py before, plus HAIRPINS_DIR
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, 'vars.py')
        with open(path, 'w') as f:
            f.write("GENOME = 'g.fa'\nNO_ADAPTER = True\nx = 1\n")
        assert parameters.unknown_vars_py_names(path, v.keys()) == ['NO_ADAPTER']
        assert parameters.unknown_vars_py_names(os.path.join(d, 'none.py'), keys) == []
        assert parameters.vars_py_names(path) == {'GENOME', 'NO_ADAPTER'}
        assert parameters.vars_py_names(os.path.join(d, 'none.py')) == set()


def test_version_from_output():
    # the output of the version commands of reference._VERSION_COMMANDS
    assert version_from_output('samtools 1.24\nUsing htslib 1.24\n') == '1.24'
    assert version_from_output('5.2\n') == '5.2'
    assert version_from_output('Rscript (R) version 4.5.3 (2026-03-11)\n', 'version') == '4.5.3'
    banner = ('#####################################\n#                                   #\n'
              '# miRDeep2.0.1.3                   #\n#                                   #\n'
              '# last change: 08/11/2019           #\n')
    assert version_from_output(banner, r'miRDeep\s*\d') == '2.0.1.3'
    assert version_from_output('usage: fastx_clipper [-h]\nPart of FASTX Toolkit 0.0.14 by A. '
                               'Gordon\n', 'FASTX Toolkit') == '0.0.14'
    assert version_from_output('') == ''
    assert version_from_output('no match here\n', 'FASTX Toolkit') == ''


def test_tool_versions_missing_tool():
    # a tool that is not on the PATH: an empty version
    from unittest import mock
    with tempfile.TemporaryDirectory() as d:
        with mock.patch.dict(os.environ, {'PATH': d}):
            assert tool_versions(['bowtie', 'miRDeep2']) == {'bowtie': '', 'miRDeep2': ''}


def test_version_string():
    # an unreleased commit must not report the release
    import parameters
    v = parameters.version_string
    assert v('0.4.0', None) == '0.4.0'
    assert v('0.4.0', 'v0.4.0') == '0.4.0'
    assert v('0.4.0', 'v0.4.0-3-geea6a83') == '0.4.0-3-geea6a83'
    assert v('0.4.0', 'v0.4.0-dirty') == '0.4.0-dirty'
    assert v('0.5.0', 'v0.4.0-5-g1234567') == '0.4.0-5-g1234567'
    assert v('0.4.0', 'eea6a83') == '0.4.0+eea6a83'
    with tempfile.TemporaryDirectory() as d:
        with open(os.path.join(d, 'VERSION'), 'w') as f:
            f.write('0.4.0\n')
        assert parameters.git_describe(d) is None and parameters.read_version(d) == '0.4.0'
        # a Docker image: the GIT_DESCRIBE file
        path = os.path.join(d, parameters.GIT_DESCRIBE_FILE)
        for describe, version in (('v0.4.0\n', '0.4.0'), ('v0.4.0-3-geea6a83\n', '0.4.0-3-geea6a83'),
                                  ('unknown\n', '0.4.0'), ('', '0.4.0')):
            with open(path, 'w') as f:
                f.write(describe)
            assert parameters.read_version(d) == version, describe
        # a git checkout: git describe (not the file)
        try:
            git = lambda *args: subprocess.run(['git', '-C', d] + list(args), check = True,
                                               stdout = subprocess.DEVNULL, stderr = subprocess.DEVNULL)
            git('init', '-q')
            git('-c', 'user.name=t', '-c', 'user.email=t@t', 'commit', '-q', '--allow-empty', '-m', 'a')
            git('tag', 'v0.4.0')
        except (OSError, subprocess.CalledProcessError):
            return   # no git
        os.remove(path)
        assert parameters.read_version(d) == '0.4.0'   # VERSION untracked: not dirty
        git('add', 'VERSION')
        git('-c', 'user.name=t', '-c', 'user.email=t@t', 'commit', '-q', '-m', 'b')
        assert parameters.read_version(d) == '0.4.0-1-g' + subprocess.run(
            ['git', '-C', d, 'rev-parse', '--short', 'HEAD'], stdout = subprocess.PIPE,
            universal_newlines = True).stdout.strip()


def test_parameter_sources():
    # command line (SCons ARGUMENTS) wins over vars.py, which wins over
    # the default
    import parameters
    names = ['CPUS', 'MIN_COUNT', 'GENOME', 'SPECIES']
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, 'vars.py')
        with open(path, 'w') as f:
            f.write("CPUS = 8\nMIN_COUNT = 5\nhelper = 1\n")
        assert parameters.parameter_sources(names, path, {'CPUS': '4', 'SPECIES': 'mmu'}) == \
            {'CPUS': 'command line', 'MIN_COUNT': 'vars.py', 'GENOME': 'default',
             'SPECIES': 'command line'}
        assert parameters.parameter_sources(names, os.path.join(d, 'none.py'), {}) == \
            dict((n, 'default') for n in names)


def test_run_tools():
    import parameters
    env = {'NOADAPTER': False, 'TRIMMER': 'cutadapt', 'PREDICT_NOVEL_PREMIRS': False}
    assert parameters.run_tools(env) == ['bowtie', 'samtools', 'bedtools', 'RNAfold', 'R', 'cutadapt']
    env['TRIMMER'] = 'fastxtoolkit'
    assert parameters.run_tools(env)[-1] == 'fastx_clipper'
    env.update(NOADAPTER = True, PREDICT_NOVEL_PREMIRS = True)
    assert parameters.run_tools(env) == ['bowtie', 'samtools', 'bedtools', 'RNAfold', 'R', 'miRDeep2']
    import reference
    assert all(t in reference._VERSION_COMMANDS for t in
               parameters.run_tools({'NOADAPTER': False, 'TRIMMER': 'fastxtoolkit',
                                     'PREDICT_NOVEL_PREMIRS': True}) + ['cutadapt'])


def test_run_info_file():
    # the keys and values that mnm2tools' read_run_info() reads
    import parameters, json
    info = parameters.make_run_info({'CPUS': 4, 'NOADAPTER': False, 'CHRM_PREFIX_TO_REMOVE': "''"},
                                    {'CPUS': 'command line', 'NOADAPTER': 'default',
                                     'CHRM_PREFIX_TO_REMOVE': 'vars.py'},
                                    {'bowtie': '1.3.1', 'miRDeep2': ''}, '0.4.0',
                                    created = '2026-12-11')
    with tempfile.TemporaryDirectory() as d:
        write_manifest(d, info, parameters.RUN_INFO_NAME)
        assert os.listdir(d) == ['mirandmore_run.json']
        text = open(os.path.join(d, 'mirandmore_run.json')).read()
    assert json.loads(text) == {
        'format': 1, 'kind': 'run', 'created': '2026-12-11', 'mirandmore_version': '0.4.0',
        'parameters': {'CPUS': '4', 'NOADAPTER': 'False', 'CHRM_PREFIX_TO_REMOVE': "''"},
        'parameter_sources': {'CPUS': 'command line', 'NOADAPTER': 'default',
                              'CHRM_PREFIX_TO_REMOVE': 'vars.py'},
        'tools': {'bowtie': '1.3.1', 'miRDeep2': ''}}
    assert text.startswith('{\n  "created": "2026-12-11",\n') and text.endswith('}\n')
    assert re.match(r'\d{4}-\d\d-\d\d$', parameters.make_run_info({}, {}, {}, 'x')['created'])


def test_run_info_parameters():
    # the parameter values and sources as main.py records them: every run
    # parameter, from the SCons environment built from vars.py and ARGUMENTS
    try:
        from SCons.Variables import Variables
        from SCons.Environment import Environment
    except ImportError:
        raise unittest.SkipTest('SCons is not installed')
    import parameters
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, 'vars.py')
        with open(path, 'w') as f:
            f.write("CPUS = 8\nMIN_COUNT = 5\nPREDICT_NOVEL_PREMIRS = 'yes'\n")
        arguments = {'CPUS': '4'}
        v = Variables(path, arguments)
        parameters.add_run_parameters(v)
        env = Environment(variables = v, tools = [])
        values = dict((k, str(env[k])) for k in v.keys())
        sources = parameters.parameter_sources(v.keys(), path, arguments)
    assert set(values) == set(sources) == set(v.keys()) and len(values) == 38
    assert values['CPUS'] == '4' and sources['CPUS'] == 'command line'
    assert values['MIN_COUNT'] == '5' and sources['MIN_COUNT'] == 'vars.py'
    assert values['PREDICT_NOVEL_PREMIRS'] == 'True' and sources['PREDICT_NOVEL_PREMIRS'] == 'vars.py'
    assert values['MULTIPLE_GENOMIC_HITS_THRESHOLD'] == '5'
    assert values['CHRM_PREFIX_TO_REMOVE'] == "''" and values['NOADAPTER'] == 'False'
    assert sources['NOADAPTER'] == 'default' and values['BOWTIE_GENOME_INDEX'] == ''


def test_hairpin_parameters():
    # the values a hairpins folder records and a run compares, normalized
    # as main.py does: '' and "''" (the default) both mean no prefix
    assert hairpin_parameters({'EXTENDED_N': '30', 'CHRM_PREFIX_TO_REMOVE': "''"}) == \
        {'EXTENDED_N': '30', 'CHRM_PREFIX_TO_REMOVE': ''}
    assert hairpin_parameters({'EXTENDED_N': 30, 'CHRM_PREFIX_TO_REMOVE': ' "" '}) == \
        {'EXTENDED_N': '30', 'CHRM_PREFIX_TO_REMOVE': ''}
    assert hairpin_parameters({'EXTENDED_N': '25', 'CHRM_PREFIX_TO_REMOVE': 'chr'}) == \
        {'EXTENDED_N': '25', 'CHRM_PREFIX_TO_REMOVE': 'chr'}


def test_hairpin_files():
    # a hairpins folder gives the run the same files as hairpins.py, as
    # nodes without builders (here the paths the fake env.File returns)
    class FakeEnv(object):
        def File(self, path):
            return 'File:' + path
    src = open(os.path.join(MIRANDMORE_HOME, 'src', 'sconstructs', 'hairpins.py')).read()
    built_keys = set(re.findall(r"^    '([A-Z_]+)':", src, re.M))
    folder = os.path.join(os.sep, 'refs', 'hp')
    files = hairpin_files(folder, FakeEnv())
    assert set(files) == built_keys and len(built_keys) == 8
    assert files['EXT_PRE_BWT_IDX'] == os.path.join(folder, 'bwt_ext_hairpins_index', 'hairpin.extended')
    assert files['MATURE_TABLE'] == 'File:' + os.path.join(
        folder, 'annotation_files', 'extended_annotation', 'mature-table.txt')
    assert files['EXT_HAIRPINS_FASTA'] == ['File:' + os.path.join(
        folder, 'annotation_files', 'extended_annotation', 'hairpin.extended.fa')]
    assert files['PRECURSORS_FASTA'] == 'File:' + os.path.join(folder, 'hairpins.fa')
    assert len(files['ALL']) == 17 and len(set(files['ALL'])) == 17
    assert all(f.startswith('File:' + folder + os.sep) for f in files['ALL'])
    assert set(f[len('File:' + folder + os.sep):] for f in files['ALL']) <= set(HAIRPIN_FOLDER_FILES)


def test_cleaned_folder():
    # a reference folder inside a folder that mirandmore -c deletes
    with tempfile.TemporaryDirectory() as d:
        cleaned = ['mirandmore_dbs', 'samples', 'results']
        assert cleaned_folder(os.path.join(d, 'mirandmore_dbs', 'hp'), d, cleaned) == 'mirandmore_dbs'
        assert cleaned_folder(os.path.join(d, 'results'), d, cleaned) == 'results'
        assert cleaned_folder(os.path.join(d, 'refs', 'hp'), d, cleaned) is None
        assert cleaned_folder(os.path.join(d, 'samples_hp'), d, cleaned) is None
        assert cleaned_folder(d, d, cleaned) is None
        # another name of an existing cleaned folder (on macOS, 'Results'
        # for 'results'), here a symlink with the path comparison disabled:
        # os.path.samefile still finds it
        os.mkdir(os.path.join(d, 'results'))
        os.symlink(os.path.join(d, 'results'), os.path.join(d, 'Results'))
        from unittest import mock
        with mock.patch('reference.os.path.realpath', side_effect = os.path.abspath):
            assert cleaned_folder(os.path.join(d, 'Results', 'hp'), d, cleaned) == 'results'
            assert cleaned_folder(os.path.join(d, 'Results'), d, cleaned) == 'results'
            assert cleaned_folder(os.path.join(d, 'refs', 'hp'), d, cleaned) is None


def test_parameters_helpers():
    # the helpers shared by main.py and build_reference.py; the module
    # loads without SCons
    r = subprocess.run([sys.executable, '-c', "import sys; sys.modules['SCons'] = None; "
                        "sys.path.insert(0, %r); import parameters" % LIB],
                       stdout = subprocess.PIPE, stderr = subprocess.STDOUT,
                       universal_newlines = True)
    assert r.returncode == 0, r.stdout
    import parameters, io, contextlib
    with tempfile.TemporaryDirectory() as d:
        assert parameters.read_version(d) == 'unknown'
        with open(os.path.join(d, 'VERSION'), 'w') as f:
            f.write('0.4.0\n')
        assert parameters.read_version(d) == '0.4.0'
        path = os.path.join(d, 'vars.py')
        with open(path, 'w') as f:
            f.write("GENOME = 'g.fa'\nNO_ADAPTER = True\n")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            assert parameters.check_vars_py(path, ['GENOME', 'NOADAPTER']) is False
        assert out.getvalue() == 'ERROR: unknown parameter(s) in ' + path + ': NO_ADAPTER. '\
                                 'Check the parameter names in the README.\n'
        with contextlib.redirect_stdout(io.StringIO()) as out:
            assert parameters.check_vars_py(path, ['GENOME', 'NO_ADAPTER']) is True
            assert parameters.check_vars_py(os.path.join(d, 'none.py'), []) is True
        assert out.getvalue() == ''
    calls = []
    env = {'SPAWN': lambda sh, escape, cmd, args, spawn_env: calls.append((sh, cmd, args)) or 0}
    parameters.setup_pipefail(env)
    assert env['SHELL'] == '/bin/bash'
    assert env['SPAWN']('/bin/bash', None, '/bin/bash', ('/bin/bash', '-c', 'a | b'), {}) == 0
    assert calls == [('/bin/bash', '/bin/bash', ['set -o pipefail;', '/bin/bash', '-c', 'a | b'])]


def test_project_cleaned_ancestor():
    # OUT inside a folder that mirandmore -c deletes in another project
    with tempfile.TemporaryDirectory() as d:
        cleaned = ['mirandmore_dbs', 'samples', 'results']
        p = os.path.join(d, 'p')
        os.makedirs(os.path.join(p, 'results'))
        assert project_cleaned_ancestor(os.path.join(p, 'results', 'hp'), cleaned) is None
        open(os.path.join(p, 'meta.csv'), 'w').close()
        results = os.path.realpath(os.path.join(p, 'results'))
        assert project_cleaned_ancestor(os.path.join(p, 'results', 'hp', 'x'), cleaned) == results
        assert project_cleaned_ancestor(os.path.join(p, 'results'), cleaned) == results
        assert project_cleaned_ancestor(os.path.join(p, 'Results', 'hp'), cleaned) == \
            os.path.join(os.path.realpath(p), 'Results')
        assert project_cleaned_ancestor(os.path.join(p, 'refs', 'hp'), cleaned) is None
        assert project_cleaned_ancestor(os.path.join(p, 'results_hp'), cleaned) is None
        # through a symlink
        os.symlink(os.path.join(p, 'results'), os.path.join(d, 'link'))
        assert project_cleaned_ancestor(os.path.join(d, 'link', 'hp'), cleaned) == results
        # vars.py also marks a project
        q = os.path.join(d, 'q')
        os.makedirs(os.path.join(q, 'mirandmore_dbs'))
        open(os.path.join(q, 'vars.py'), 'w').close()
        assert project_cleaned_ancestor(os.path.join(q, 'mirandmore_dbs', 'g'), cleaned) == \
            os.path.realpath(os.path.join(q, 'mirandmore_dbs'))


def test_stamp_and_folder_files():
    # the stamp of an unfinished build is written and read like a manifest
    with tempfile.TemporaryDirectory() as d:
        m = _manifest_fixture(d)[4]
        write_manifest(d, m, STAMP_NAME)
        assert read_manifest(d, STAMP_NAME) == m
        assert read_manifest(d) is None          # not the manifest
        assert not [f for f in os.listdir(d) if f.startswith(STAMP_NAME + '.')]   # no temp file
        # make_manifest reuses the checksums already computed
        g = os.path.join(d, 'g.fa')
        with open(g, 'w') as f:
            f.write('>c\nACGT\n')
        m1 = make_manifest('genome_index', {'GENOME': g}, {}, {}, '0.4.0', index='g')
        m2 = make_manifest('genome_index', {'GENOME': g}, {}, {}, '0.4.0', index='g',
                           checksums={'GENOME': sha256_file(g)})
        assert m1 == m2
        # (not the bowtie-build logs: a missing log must not rebuild the index)
        assert genome_index_files('g') == ['g.1.ebwt', 'g.2.ebwt', 'g.rev.1.ebwt', 'g.rev.2.ebwt']
        assert missing_files(d, ['g.fa', 'g.1.ebwt', STAMP_NAME]) == ['g.1.ebwt']


def test_folder_unchanged():
    # "up to date" only if, after the (slow) checks, the manifest is the
    # same and no build has started (stamp) meanwhile
    import reference
    with tempfile.TemporaryDirectory() as d:
        m = _manifest_fixture(d)[4]
        assert reference.folder_snapshot(d) == (None, False)
        write_manifest(d, m)
        before = reference.folder_snapshot(d)
        assert before[0] is not None and before[1] is False
        assert reference.folder_unchanged(before, reference.folder_snapshot(d))
        write_manifest(d, m, STAMP_NAME)                  # a repair started
        assert not reference.folder_unchanged(before, reference.folder_snapshot(d))
        os.remove(os.path.join(d, STAMP_NAME))
        os.remove(os.path.join(d, MANIFEST_NAME))         # manifest removed
        assert not reference.folder_unchanged(before, reference.folder_snapshot(d))
        write_manifest(d, dict(m, created='2000-01-01'))  # rewritten
        assert not reference.folder_unchanged(before, reference.folder_snapshot(d))
        assert not reference.folder_unchanged((None, False), (None, False))


def test_lock_folder():
    # one build per folder: a second process cannot take the lock
    with tempfile.TemporaryDirectory() as d:
        code = ("import sys; sys.path.insert(0, %r); import reference; "
                "print(reference.lock_folder(%r))" % (LIB, d))
        def other():
            return subprocess.run([sys.executable, '-c', code], stdout = subprocess.PIPE,
                                  universal_newlines = True).stdout.strip()
        assert other() == 'locked'   # released when the process ends
        import reference
        assert reference.lock_folder(d) == 'locked'
        try:
            assert os.path.isfile(os.path.join(d, LOCK_NAME))
            assert other() == 'busy'
        finally:
            for f in reference._LOCKS:
                f.close()
            del reference._LOCKS[:]
        assert other() == 'locked'
    # a folder the user cannot write (as root, every folder is writable)
    with tempfile.TemporaryDirectory() as d:
        os.chmod(d, 0o555)
        try:
            if not os.access(d, os.W_OK):
                assert reference.lock_folder(d) == 'unwritable'
                assert not os.path.exists(os.path.join(d, LOCK_NAME))
        finally:
            os.chmod(d, 0o755)


TESTS = [f for name, f in list(globals().items()) if name.startswith('test_') and callable(f)]

if __name__ == '__main__':
    failed = skipped = 0
    for test in TESTS:
        try:
            test()
            print('PASS  ' + test.__name__)
        except unittest.SkipTest as e:
            skipped += 1
            print('SKIP  %s: %s' % (test.__name__, e))
        except (KeyboardInterrupt, SystemExit):
            raise
        except BaseException as e:   # rna's assignment errors are BaseExceptions
            failed += 1
            print('FAIL  %s: %s %s' % (test.__name__, type(e).__name__, e))
    print('unit tests: %d passed, %d failed, %d skipped' %
          (len(TESTS) - failed - skipped, failed, skipped))
    sys.exit(1 if failed else 0)
