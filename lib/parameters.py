"""The run parameters and helpers shared by the SConstructs (main.py and
build_reference.py, the commands that build reference folders).

SCons is imported only where it is needed, so that the module loads
without it (the unit tests need Python only)."""
import datetime
import os
import re


def add_run_parameters(vars):
    """Declare every miR&moRe2 run parameter on the SCons Variables `vars`."""
    from SCons.Script import BoolVariable

    vars.Add('META', 
            ''''The metadata table file where you specify the project samples, conditions, etc..''', 
            'meta.csv')
    vars.Add('CPUS','The number of cores to be used by multithreaded tools','1')
    vars.Add('ADAPTER','Read adapter to trim. Either "classic", "truseq", "bmr", "vigneault", or '\
            'the adapter sequence itself. Only reads bearing the adapter will be kept to search '\
            'the small RNAs.', 'truseq')
    vars.Add('QUALITY_ENCODING','Quality encoding of the reads.','phred')

    ## serialize alignemts parameters and multiple mapping
    vars.Add('MULTIPLE_GENOMIC_HITS_THRESHOLD','multiple genomic hits threshold', 5)
    vars.Add('MIN_COUNT','minimum number of unique reads', 10)
    vars.Add('ALLOWED_OVERHANG','allowed overhang', 3)
    vars.Add('ALLOWED_OVERHANG_MORNA','allowed overhang morna', 3)
    vars.Add('EXACT','EXACT CONSTANT', 0)
    vars.Add('SHORTER_OR_LONGER','SHORTER_OR_LONGER CONSTANT', 1)
    vars.Add('MIS_1','MISMATCH_1 CONSTANT', 2)
    vars.Add('MIS_2','MISMATCH 2 CONSTANT', 3)
    vars.Add('FIVE_PRIME','five prime CONSTANT', 5)
    vars.Add('THREE_PRIME','three prime CONSTANT', 6)
    vars.Add('MIN_MORNA_LEN','min morna len', 18)
    vars.Add('EXTENDED_N', 'Number of positions for extended hairpins', '30') 

    ## mir discretization and assignment
    vars.Add('NEW_RNA_OBJECT_THRESHOLD', 'new rna object threshold',4)
    vars.Add('SISTER_OVERHANG_LEN','sister overhang len',3)
    vars.Add('SISTER_MATCHES_THRESHOLD','sister matches threshold',14)
    vars.Add('SPECIES','Species analyzed','hsa')

    ## filter_trimmed.py parameters
    vars.Add('MAX_LEN_FILTER','max len filter',30)
    vars.Add('MIN_LEN_FILTER','Minimum read length (after adapter trimming, if any). '\
             'Shorter and empty reads are discarded', 15)
    vars.Add('MEAN_QUAL_FILTER','mean qual filter',30)

    ## genome sequence in fasta format
    vars.Add('GENOME', 'genome in fasta', 'hg38.fa')
    vars.Add('PRECURSORS_FASTA', 'The miRNA precursor sequences in FASTA', 'hairpins.fa.gz')
    vars.Add('GFF_FILE', 'The miRNA annotation file in GFF3', 'hsa.gff3')
    vars.Add('CHRM_PREFIX_TO_REMOVE', "Pattern string to remove from annotation chromosomes."\
             "Needed if annotation and genome chromosome names differ (e.g. set 'chr' with "\
             "Ensembl genomes). Leave '' if no changes needed.", "''")

    ## miRDeep2 parameters
    vars.Add('MRD_SCORE_THRESHOLD', 'score threshold for miRDeep2 precursors', '50')

    ## pre-computed Bowtie genome index
    vars.Add('BOWTIE_GENOME_INDEX', 'The path and name of an already computed Bowtie genome index. '\
         'Setting this parameter will skip the (long) generation of the index', '')

    ## a reusable folder of extended hairpins and miRNA annotation files
    vars.Add('HAIRPINS_DIR', 'A folder made by mirandmore build-hairpins, to use instead of '\
             'building the miRNA annotation files in the project. '\
             'Not with PREDICT_NOVEL_PREMIRS', '')

    ## workflow logic
    vars.Add(BoolVariable('PREDICT_NOVEL_PREMIRS', 'Wether to enable novel precursor prediction', False))

    vars.Add('GENE_ANNOTATION', 'Gene annotation GTF file to characterize '\
             'non-miRNA reads. Leave empty to only map length discarded reads', '')
    vars.Add('NM_BOWTIE_PARAMS', 'Parameters to be passed to Bowtie to align non-miRNA reads.', 
             '-n 0 -l 26 -e 70 --best --strata -k 5 -m 5 --mm')

    vars.Add(BoolVariable('NOADAPTER', 'Set True if adapters were already trimmed in input reads. '\
                 'This will skip adapter trimming step.', False))

    vars.Add('TRIMMER', 'The tool to use for trimming read adapter. '\
                        'Chose between cutadapt and fastxtoolkit', 
             'cutadapt')

    vars.Add('CUTADAPT_EXTRA_PARAMS', '', '')
    vars.Add(BoolVariable('NON_MIRNAS',
             'Enable characterization of reads not aligned to miRNA precursors', 
             False))
    vars.Add('MORFILTER', 'Whether to account (permissive) or not (conservative) '\
                          'isomiR equivalent sequences in moR read counts', 
                          'conservative')


def vars_py_names(path):
    """The parameter names (upper case) that vars.py sets; an empty set if
    `path` does not exist."""
    if not os.path.exists(path):
        return set()
    user_vars = {}
    with open(path) as vars_file:
        exec(vars_file.read(), {}, user_vars)
    return set(k for k in user_vars if k.isupper())


def unknown_vars_py_names(path, known):
    """Names of vars.py (upper case) that are not in `known`, sorted.
    SCons silently ignores undeclared variables, e.g. misspelled names.
    Returns [] if `path` does not exist."""
    known = set(known)   # SCons' Variables.keys() is a generator
    return sorted(k for k in vars_py_names(path) if k not in known)


def check_vars_py(path, known):
    """SCons silently ignores the variables of vars.py that are not declared,
    e.g. misspelled parameter names: print an error naming them. Returns
    False if there are any (the caller stops), True otherwise."""
    unknown = unknown_vars_py_names(path, known)
    if unknown:
        print('ERROR: unknown parameter(s) in ' + path + ': ' + ', '.join(unknown) +\
              '. Check the parameter names in the README.')
        return False
    return True


def setup_pipefail(env):
    """Run the commands of `env` (a SCons environment) with bash and 'set -o
    pipefail', so that the failure of any command in a pipeline (e.g. bowtie
    in 'zcat | bowtie | gzip') stops the build instead of being masked by
    the exit status of the last command. Commands that tolerate a
    non-matching grep say so explicitly ('|| true')."""
    env['SHELL'] = '/bin/bash'
    default_spawn = env['SPAWN']
    def pipefail_spawn(sh, escape, cmd, args, spawn_env):
        return default_spawn(sh, escape, cmd, ['set -o pipefail;'] + list(args), spawn_env)
    env['SPAWN'] = pipefail_spawn


def release_version(home):
    """The release in the VERSION file of `home` (e.g. '0.4.0'), or 'unknown'."""
    try:
        with open(os.path.join(home, 'VERSION')) as version_file:
            return version_file.read().strip()
    except OSError:
        return 'unknown'


## a Docker image has no .git: docker/Dockerfile writes the git describe
## of the commit it was built from to this file
GIT_DESCRIBE_FILE = 'GIT_DESCRIBE'


def git_describe(home):
    """`git describe --tags --dirty` of the miR&moRe2 code in `home` (e.g.
    'v0.4.0', 'v0.4.0-3-geea6a83'): from git in a git checkout, from the
    GIT_DESCRIBE_FILE in a Docker image; None if unknown (e.g. a conda
    package, git missing, a worktree whose repository is not reachable)."""
    if os.path.exists(os.path.join(home, '.git')):
        import subprocess
        try:
            out = subprocess.run(['git', '-C', home, 'describe', '--tags', '--always', '--dirty',
                                  '--match', 'v[0-9]*'],
                                 stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                                 stdin=subprocess.DEVNULL, universal_newlines=True, timeout=30)
        except (OSError, subprocess.TimeoutExpired):
            return None
        if out.returncode != 0:
            return None
        return out.stdout.strip() or None
    try:
        with open(os.path.join(home, GIT_DESCRIBE_FILE)) as describe_file:
            describe = describe_file.read().strip()
    except OSError:
        return None
    return describe if describe not in ('', 'unknown') else None


def version_string(release, describe):
    """The version to report: `release` (VERSION) for the tagged release
    (`describe` 'v' + release) or when `describe` is None; otherwise
    `describe` without the 'v' (e.g. '0.4.0-3-geea6a83', '0.4.0-dirty'),
    so that a build of an unreleased commit is not taken for the release.
    A describe without a tag (a bare commit id) gives release + '+' + id."""
    if describe is None or describe == 'v' + release:
        return release
    if re.match(r'v\d', describe):
        return describe[1:]
    return release + '+' + describe


def read_version(home):
    """The miR&moRe2 version of the code in `home` (see version_string())."""
    return version_string(release_version(home), git_describe(home))


## The run-info file that every run writes in results/ (see main.py)
RUN_INFO_NAME = 'mirandmore_run.json'
RUN_INFO_FORMAT = 1


def parameter_sources(names, vars_py_path, arguments):
    """{name: source} for the parameter `names`: 'command line' if set in
    `arguments` (SCons ARGUMENTS, e.g. mirandmore CPUS=4; they win over
    vars.py), else 'vars.py' if vars.py sets it, else 'default'."""
    in_vars_py = vars_py_names(vars_py_path)
    sources = {}
    for name in names:
        if name in arguments:
            sources[name] = 'command line'
        elif name in in_vars_py:
            sources[name] = 'vars.py'
        else:
            sources[name] = 'default'
    return sources


def run_tools(env):
    """The external tools (names known to reference.tool_versions) that a
    run with the parameters `env` (a SCons environment or a dict) uses."""
    tools = ['bowtie', 'samtools', 'bedtools', 'RNAfold', 'R']
    if not env['NOADAPTER']:
        tools.append('fastx_clipper' if env['TRIMMER'] == 'fastxtoolkit' else 'cutadapt')
    if env['PREDICT_NOVEL_PREMIRS']:
        tools.append('miRDeep2')
    return tools


def make_run_info(parameters, sources, tools, version, created=None):
    """The content of the run-info file: `parameters` {name: value} (written
    as str()), `sources` {name: source} (see parameter_sources()), `tools`
    {tool: version}, `version` the miR&moRe2 version."""
    return {
        'format': RUN_INFO_FORMAT,
        'kind': 'run',
        'created': created or datetime.date.today().isoformat(),
        'mirandmore_version': version,
        'parameters': {k: str(v) for k, v in parameters.items()},
        'parameter_sources': dict(sources),
        'tools': dict(tools),
    }
