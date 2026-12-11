"""Manifest of a reusable reference folder (genome index or extended hairpins).

A folder built by `mirandmore build-...` holds a mirandmore_reference.json
that records the inputs (path, size, sha256), parameters and tool versions
it was built with; compare() tells whether a run may reuse it.
"""
import datetime
import errno
import fcntl
import hashlib
import json
import os
import re
import subprocess
import tempfile

MANIFEST_NAME = 'mirandmore_reference.json'
## written when a build starts (same content as the manifest), removed when
## the manifest is written: an unfinished build of these inputs
STAMP_NAME = 'mirandmore_reference.building.json'
## locked (flock) by a build for its whole duration: one build per folder
LOCK_NAME = '.mirandmore_build.lock'
FORMAT = 1

## the command that prints the version of each tool, and a pattern that
## picks the output line with the version (None: the first line)
_VERSION_COMMANDS = {
    'bowtie': (['bowtie', '--version'], None),
    'bedtools': (['bedtools', '--version'], None),
    'RNAfold': (['RNAfold', '--version'], None),
    'samtools': (['samtools', '--version'], None),
    'cutadapt': (['cutadapt', '--version'], None),
    'fastx_clipper': (['fastx_clipper', '-h'], r'FASTX Toolkit'),
    'R': (['Rscript', '--version'], r'version'),
    ## no option prints the version: without arguments, miRDeep2.pl prints
    ## its usage after a banner '# miRDeep2.0.1.3' (and writes no files)
    'miRDeep2': (['miRDeep2.pl'], r'miRDeep\s*\d'),
}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def parse_tool_version(text):
    m = (re.search(r'(?:\bversion\s+|\bv)(\d+(?:\.\d+)+)', text) or
         re.search(r'(\d+(?:\.\d+)+)', text))
    return m.group(1) if m else ''


def version_from_output(text, line_pattern=None):
    """The version in the output `text` of a version command: in its first
    line, or in the first line that matches `line_pattern`; '' if none."""
    lines = text.splitlines()
    if line_pattern is not None:
        lines = [line for line in lines if re.search(line_pattern, line)]
    return parse_tool_version(lines[0]) if lines else ''


def tool_versions(tools):
    """{tool: version} for the tool names (keys of _VERSION_COMMANDS); ''
    for a tool that is not installed or whose version cannot be read."""
    versions = {}
    for name in tools:
        command, line_pattern = _VERSION_COMMANDS[name]
        try:
            out = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 stdin=subprocess.DEVNULL, universal_newlines=True,
                                 errors='replace', timeout=60).stdout
            versions[name] = version_from_output(out, line_pattern)
        except (OSError, subprocess.TimeoutExpired):
            versions[name] = ''
    return versions


def make_manifest(kind, inputs, parameters, tools, version, index=None, checksums=None):
    """`checksums`: the sha256 of the inputs by name, if already computed."""
    checksums = checksums or {}
    manifest = {
        'format': FORMAT,
        'kind': kind,
        'created': datetime.date.today().isoformat(),
        'mirandmore_version': version,
        'inputs': {name: {'path': os.path.abspath(path),
                          'size': os.path.getsize(path),
                          'sha256': checksums.get(name) or sha256_file(path)}
                   for name, path in inputs.items()},
        'parameters': {k: str(v) for k, v in parameters.items()},
        'tools': dict(tools),
    }
    if index is not None:
        manifest['index'] = index
    return manifest


def write_manifest(folder, manifest, name=MANIFEST_NAME):
    """Write `manifest` to folder/name atomically (also the STAMP_NAME)."""
    fd, tmp = tempfile.mkstemp(dir=folder, prefix=name + '.')
    try:
        with os.fdopen(fd, 'w') as f:
            json.dump(manifest, f, indent=2, sort_keys=True)
            f.write('\n')
            f.flush()
            os.fsync(f.fileno())
        umask = os.umask(0)
        os.umask(umask)
        os.chmod(tmp, 0o666 & ~umask)
        os.replace(tmp, os.path.join(folder, name))
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


def read_manifest(folder, name=MANIFEST_NAME):
    path = os.path.join(folder, name)
    if not os.path.exists(path):
        return None
    try:
        with open(path) as f:
            manifest = json.load(f)
    except (OSError, ValueError) as e:
        return {'kind': None, '_error': str(e)}
    if not isinstance(manifest, dict):
        return {'kind': None, '_error': 'not a JSON object'}
    return manifest


def _section(manifest, name):
    value = manifest.get(name)
    return value if isinstance(value, dict) else {}


def compare(manifest, kind, checksums, parameters, tools):
    if manifest is None:
        return ['no %s: the folder was not built by mirandmore build-…, '
                'or its build did not finish' % MANIFEST_NAME]
    if not isinstance(manifest, dict):
        return ['%s is unreadable: not a JSON object' % MANIFEST_NAME]
    if '_error' in manifest:
        return ['%s is unreadable: %s' % (MANIFEST_NAME, manifest['_error'])]
    if manifest.get('kind') != kind:
        return ['kind: folder %s, expected %s' % (manifest.get('kind'), kind)]
    if manifest.get('format') != FORMAT:
        return ['format: folder %s, this miR&moRe2 %s' % (manifest.get('format'), FORMAT)]
    msgs = []
    inputs = _section(manifest, 'inputs')
    for name, run_sum in checksums.items():
        entry = inputs.get(name)
        if not isinstance(entry, dict) or not entry.get('sha256'):
            msgs.append('%s: folder has no %s, run uses a file with sha256 %s' %
                        (name, name, run_sum[:12]))
        elif entry['sha256'] != run_sum:
            msgs.append('%s: folder built from %s (sha256 %s), run uses a file with sha256 %s' %
                        (name, entry.get('path'), str(entry['sha256'])[:12], run_sum[:12]))
    for section, run_vals in (('parameters', parameters), ('tools', tools)):
        folder_vals = _section(manifest, section)
        for name, run_val in run_vals.items():
            if section == 'parameters':
                run_val = str(run_val)
                folder_val = folder_vals.get(name)
                if folder_val is not None:
                    folder_val = str(folder_val)
            else:
                folder_val = folder_vals.get(name)
            if folder_val != run_val:
                msgs.append('%s: folder %r, run %r' % (name, folder_val, run_val))
    return msgs


def version_note(manifest, version):
    built = manifest.get('mirandmore_version')
    if built != version:
        return 'note: folder built with miR&moRe2 %s, this is %s' % (built, version)
    return None


def chrm_prefix(value):
    """CHRM_PREFIX_TO_REMOVE as main.py uses it: both '' and "''" (the
    default) mean that chromosome names are not changed."""
    if str(value).strip() in ("''", '""'):
        return ''
    return value


def hairpin_parameters(env):
    """The parameters a hairpins folder records and a run compares with it,
    normalized the same way on both sides: {'EXTENDED_N': str,
    'CHRM_PREFIX_TO_REMOVE': str}. `env` is a SCons environment or a dict."""
    return {'EXTENDED_N': str(env['EXTENDED_N']),
            'CHRM_PREFIX_TO_REMOVE': str(chrm_prefix(env['CHRM_PREFIX_TO_REMOVE']))}


def fix_chrom_names(env, gff, prefix, target_dir):
    """Build a copy of the GFF without `prefix` at the start of the chromosome
    names: target_dir/chrmfixed_<GFF file name>. Returns the SCons nodes.

    `env` is a SCons environment (SCons is not imported here, so that the
    module loads without it); `gff` a path or a node."""
    cmd = '''sed 's#^''' + prefix + '''##' $SOURCE > $TARGET'''
    return env.Command(os.path.join(target_dir, 'chrmfixed_${SOURCE.file}'),
                       env.File(gff), cmd)


## The files of a hairpins folder (built by hairpins.py, see build_reference.py)
_EXT = os.path.join('annotation_files', 'extended_annotation')
_ANN = os.path.join('annotation_files', 'annotation')
_EXT_IDX = os.path.join('bwt_ext_hairpins_index', 'hairpin.extended')
_INDEX_FILES = [_EXT_IDX + s for s in ('.1.ebwt', '.2.ebwt', '.rev.1.ebwt', '.rev.2.ebwt')] + \
               [os.path.join('bwt_ext_hairpins_index', f) for f in ('bwt.log', 'bwt.err')]
_ANNOTATION_FILES = ['mature-table.txt', 'hairpin.species.folded',
                     'hairpin.species.annotations.blob', 'hairpin.species.blob']
## in the order of hairpins.py's ALL
_ALL_FILES = _INDEX_FILES + \
             [os.path.join(_ANN, f) for f in _ANNOTATION_FILES] + \
             [os.path.join(_EXT, f) for f in _ANNOTATION_FILES] + \
             [os.path.join(_EXT, f) for f in ('hairpin.extended.gff3', 'hairpin.extended.fa',
                                              'hairpin.extended.fa.fai')]
HAIRPIN_FOLDER_FILES = _ALL_FILES + ['hairpins.fa']


def hairpin_files(folder, env):
    """The files of the hairpins folder `folder` (an absolute path), as
    hairpins.py returns them in a run: a dict with the same keys, whose nodes
    are env.File() nodes without builders, so that mirandmore -c does not
    delete them and the Depends on ALL still rebuild the samples if a
    folder file changes."""
    def node(path):
        return env.File(os.path.join(folder, path))
    return {
        'MATURE_TABLE': node(os.path.join(_EXT, 'mature-table.txt')),
        'HAIRPIN_EXTENDED_TO_FOLD': node(os.path.join(_EXT, 'hairpin.species.folded')),
        'HAIRPIN_ANNOTATION_BLOB': node(os.path.join(_EXT, 'hairpin.species.annotations.blob')),
        'EXT_HAIRPINS_FASTA': [node(os.path.join(_EXT, 'hairpin.extended.fa'))],
        'EXT_PRE_BWT_IDX': os.path.join(folder, _EXT_IDX),
        'EXTENDED_GFF': node(os.path.join(_EXT, 'hairpin.extended.gff3')),
        'PRECURSORS_FASTA': node('hairpins.fa'),
        'ALL': [node(path) for path in _ALL_FILES],
    }


def cleaned_folder(path, project_dir, cleaned_dirs):
    """The folder of cleaned_dirs (relative to project_dir: the folders that
    mirandmore -c deletes) that is or holds `path`, or None. Besides the
    paths, the existing folders are compared with os.path.samefile, so
    that e.g. 'Results/hp' is found on a case-insensitive file system."""
    real = os.path.realpath(path)
    tops = [(name, os.path.join(project_dir, name)) for name in cleaned_dirs]
    for name, top in tops:
        real_top = os.path.realpath(top)
        if real == real_top or real.startswith(real_top + os.sep):
            return name
    existing = [(name, top) for name, top in tops if os.path.isdir(top)]
    folder = os.path.abspath(path)
    while existing:
        if os.path.isdir(folder):
            for name, top in existing:
                if os.path.samefile(folder, top):
                    return name
        parent = os.path.dirname(folder)
        if parent == folder:
            break
        folder = parent
    return None


def genome_index_files(index):
    """The files of a genome index folder (built by bowtie_index.py, see
    build_reference.py) that a build rebuilds if missing: the index
    `index`. Not the bowtie-build logs (a missing log must not cost hours
    of indexing) nor the symlink to the genome FASTA (it dangles if the
    genome is moved)."""
    return [index + s for s in ('.1.ebwt', '.2.ebwt', '.rev.1.ebwt', '.rev.2.ebwt')]


def missing_files(folder, files):
    return [f for f in files if not os.path.isfile(os.path.join(folder, f))]


def project_cleaned_ancestor(path, cleaned_dirs, project_files=('vars.py', 'meta.csv')):
    """The folder named as one of cleaned_dirs (the folders that mirandmore -c
    deletes, compared case-insensitively) that is or holds `path`, in a
    project (its parent holds one of project_files), or None. For a path
    inside another project than the current one."""
    names = set(name.lower() for name in cleaned_dirs)
    folder = os.path.realpath(path)
    while True:
        parent = os.path.dirname(folder)
        if parent == folder:
            return None
        if os.path.basename(folder).lower() in names and \
           any(os.path.exists(os.path.join(parent, f)) for f in project_files):
            return folder
        folder = parent


def folder_snapshot(folder):
    """(the manifest bytes or None, whether the stamp exists) of `folder`."""
    try:
        with open(os.path.join(folder, MANIFEST_NAME), 'rb') as f:
            manifest = f.read()
    except OSError:
        manifest = None
    return manifest, os.path.exists(os.path.join(folder, STAMP_NAME))


def folder_unchanged(before, after):
    """Whether a folder checked without its lock may be reported up to date:
    the folder_snapshot() taken before and after the checks are equal,
    with a manifest and no stamp (no build started meanwhile)."""
    return before == after and after[0] is not None and not after[1]


_LOCKS = []


def lock_folder(folder):
    """Take an exclusive flock on folder/LOCK_NAME, held until the process
    ends. Returns 'locked' if taken, 'busy' if another process holds it,
    'unwritable' if the lock file cannot be created or opened (a folder
    the user cannot write), 'unsupported' if the file system does not
    support locks."""
    try:
        lock_file = open(os.path.join(folder, LOCK_NAME), 'a')
    except OSError as e:
        if e.errno in (errno.EACCES, errno.EPERM, errno.EROFS):
            return 'unwritable'
        raise
    try:
        fcntl.flock(lock_file, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError as e:
        lock_file.close()
        if e.errno in (errno.EAGAIN, errno.EACCES):
            return 'busy'
        return 'unsupported'
    _LOCKS.append(lock_file)
    return 'locked'
