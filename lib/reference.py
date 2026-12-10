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
    m = re.search(r'\d+(?:\.\d+)+', text)
    return m.group(0) if m else ''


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
        'version': version,
        'inputs': {name: {'path': os.path.abspath(path),
                          'size': os.path.getsize(path),
                          'sha256': sha256_file(path)}
                   for name, path in inputs.items()},
        'parameters': dict(parameters),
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
        os.chmod(tmp, 0o644)
        os.rename(tmp, os.path.join(folder, MANIFEST_NAME))
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


def read_manifest(folder):
    path = os.path.join(folder, MANIFEST_NAME)
    if not os.path.exists(path):
        return None
    with open(path) as f:
        return json.load(f)


def compare(manifest, kind, checksums, parameters, tools):
    if manifest is None:
        return ['no %s: the folder was not built by mirandmore build-…, '
                'or its build did not finish' % MANIFEST_NAME]
    if manifest.get('kind') != kind:
        return ['kind: folder %s, expected %s' % (manifest.get('kind'), kind)]
    if manifest.get('format') != FORMAT:
        return ['format: folder %s, this miR&moRe2 %s' % (manifest.get('format'), FORMAT)]
    msgs = []
    for name, run_sum in checksums.items():
        folder_in = manifest.get('inputs', {}).get(name)
        if folder_in is None or folder_in.get('sha256') != run_sum:
            msgs.append('%s: folder built from %s (sha256 %s), run uses a file with sha256 %s' %
                        (name, folder_in['path'] if folder_in else None,
                         (folder_in['sha256'][:12] if folder_in else ''), run_sum[:12]))
    for section in ('parameters', 'tools'):
        folder_vals = manifest.get(section, {})
        run_vals = parameters if section == 'parameters' else tools
        for name, run_val in run_vals.items():
            if folder_vals.get(name) != run_val:
                msgs.append('%s: folder %r, run %r' % (name, folder_vals.get(name), run_val))
    return msgs


def version_note(manifest, version):
    built = manifest.get('version')
    if built != version:
        return 'note: folder built with miR&moRe2 %s, this is %s' % (built, version)
    return None
