"""Manifest of a reusable reference folder (genome index or extended hairpins).

A folder built by `mirandmore build-...` holds a mirandmore_reference.json
that records the inputs (path, size, sha256), parameters and tool versions
it was built with; compare() tells whether a run may reuse it.
"""
import datetime
import hashlib
import json
import os
import re
import subprocess
import tempfile

MANIFEST_NAME = 'mirandmore_reference.json'
FORMAT = 1

_VERSION_COMMANDS = {
    'bowtie': ['bowtie', '--version'],
    'bedtools': ['bedtools', '--version'],
    'RNAfold': ['RNAfold', '--version'],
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


def tool_versions(tools):
    versions = {}
    for name in tools:
        try:
            out = subprocess.run(_VERSION_COMMANDS[name], stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, universal_newlines=True).stdout
            lines = out.splitlines()
            versions[name] = parse_tool_version(lines[0]) if lines else ''
        except OSError:
            versions[name] = ''
    return versions


def make_manifest(kind, inputs, parameters, tools, version, index=None):
    manifest = {
        'format': FORMAT,
        'kind': kind,
        'created': datetime.date.today().isoformat(),
        'mirandmore_version': version,
        'inputs': {name: {'path': os.path.abspath(path),
                          'size': os.path.getsize(path),
                          'sha256': sha256_file(path)}
                   for name, path in inputs.items()},
        'parameters': {k: str(v) for k, v in parameters.items()},
        'tools': dict(tools),
    }
    if index is not None:
        manifest['index'] = index
    return manifest


def write_manifest(folder, manifest):
    fd, tmp = tempfile.mkstemp(dir=folder, prefix=MANIFEST_NAME + '.')
    try:
        with os.fdopen(fd, 'w') as f:
            json.dump(manifest, f, indent=2, sort_keys=True)
            f.write('\n')
            f.flush()
            os.fsync(f.fileno())
        umask = os.umask(0)
        os.umask(umask)
        os.chmod(tmp, 0o666 & ~umask)
        os.replace(tmp, os.path.join(folder, MANIFEST_NAME))
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


def read_manifest(folder):
    path = os.path.join(folder, MANIFEST_NAME)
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
