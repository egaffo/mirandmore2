'''
Builds a reusable reference folder, for the launcher commands:

  mirandmore build-genome-index OUT=DIR [GENOME=...]
      the Bowtie index of GENOME (use it in a run with BOWTIE_GENOME_INDEX)
  mirandmore build-hairpins OUT=DIR [GENOME=...] [GFF_FILE=...]
                            [EXTENDED_N=...] [CHRM_PREFIX_TO_REMOVE=...] [CPUS=N]
      the miRNA annotation files of the known miRNAs (use it in a run with
      HAIRPINS_DIR)

The launcher sets MNM_COMMAND (the command) and MNM_CALLER_DIR (the
directory it was run in) and runs SCons in OUT (scons -C OUT), so that the
SCons state stays in OUT. The vars.py of MNM_CALLER_DIR, if any, gives the
defaults; relative paths are relative to MNM_CALLER_DIR.

OUT gets the files a run builds (bowtie_index.py, or hairpins.py) and, last,
mirandmore_reference.json, the manifest of the inputs, parameters and tool
versions. If OUT already has a manifest, nothing is built: OUT is up to date
if the manifest matches (missing files are rebuilt), an error otherwise.

OUT must be new, empty or made by mirandmore build-...: a build writes
mirandmore_reference.building.json (the manifest it will write) before it
starts and removes it with the manifest, so that an unfinished build resumes
only with the same inputs. A build locks OUT (.mirandmore_build.lock) until
it ends: one build at a time. OUT must not be inside the mirandmore_dbs,
samples or results folder of a project, which mirandmore -c deletes.
'''

import os

import parameters
import reference

COMMANDS = {
    'build-genome-index': {'kind': 'genome_index',
                           'parameters': ['OUT', 'GENOME'],
                           'compared_tools': [],
                           'recorded_tools': ['bowtie']},
    'build-hairpins': {'kind': 'hairpins',
                       'parameters': ['OUT', 'GENOME', 'GFF_FILE', 'EXTENDED_N',
                                      'CHRM_PREFIX_TO_REMOVE', 'CPUS'],
                       'compared_tools': ['bedtools', 'RNAfold'],
                       'recorded_tools': ['bowtie', 'bedtools', 'RNAfold']},
}

command = os.environ.get('MNM_COMMAND', '')
if command not in COMMANDS:
    print('ERROR: run this through the launcher: mirandmore build-genome-index '\
          'or mirandmore build-hairpins')
    Exit(1)
spec = COMMANDS[command]
caller_dir = os.environ.get('MNM_CALLER_DIR', os.getcwd())
vars_py = os.path.join(caller_dir, 'vars.py')

## every run parameter, so that a project vars.py is accepted as it is
vars = Variables(vars_py)
parameters.add_run_parameters(vars)
vars.Add('OUT', 'The folder to build (required)', '')

if not parameters.check_vars_py(vars_py, vars.keys()):
    Exit(1)

## on the command line, only the command's own parameters
other_args = sorted(k for k in ARGUMENTS.keys() if k not in spec['parameters'])
if other_args:
    print('ERROR: ' + command + ' does not take parameter(s): ' + ', '.join(other_args) +\
          '. It takes: ' + ' '.join(spec['parameters']))
    Exit(1)

env = Environment(ENV = os.environ, variables = vars)

## the input files: set in vars.py or on the command line (the run
## defaults, e.g. hg38.fa, are not meant for these commands)
input_names = ['GENOME', 'GFF_FILE'] if spec['kind'] == 'hairpins' else ['GENOME']
set_names = parameters.vars_py_names(vars_py) | set(ARGUMENTS.keys())

## -h: only the command's own parameters, without the run defaults of the
## input files
class _OwnParameters(object):
    def __init__(self, variables, keys):
        self.variables, self.keys = variables, keys
    def Add(self, key, *args, **kwargs):
        name = key[0] if isinstance(key, tuple) else key
        if name in input_names:
            self.variables.Add(name, args[0] + ' (required: set in vars.py or on the '\
                               'command line)', '')
        elif name in self.keys:
            self.variables.Add(key, *args, **kwargs)
own_vars = Variables(None)
own_vars.Add('OUT', 'The folder to build (required)', '')
parameters.add_run_parameters(_OwnParameters(own_vars, spec['parameters']))
help_env = env.Clone()
for name in input_names:
    if name not in set_names:
        help_env[name] = ''
Help(own_vars.GenerateHelpText(help_env))
if GetOption('help'):
    print('mirandmore ' + command + ' parameters (on the command line, KEY=VALUE; '\
          'the defaults come from vars.py in the current directory, if any):\n')
    print(own_vars.GenerateHelpText(help_env))
    Exit(0)

## -c would delete the files of the folder, or leave empty directories in
## a new one (then refused as not made by mirandmore); -i would write the
## manifest over files whose build failed
if GetOption('clean'):
    print('ERROR: mirandmore ' + command + ' does not take -c: delete OUT to build it again')
    Exit(1)
if GetOption('ignore_errors'):
    print('ERROR: mirandmore ' + command + ' does not take -i (--ignore-errors)')
    Exit(1)
## -n and -q write nothing in OUT (no lock, no stamp)
dry_run = GetOption('no_exec') or GetOption('question')

## Run the commands with bash and 'set -o pipefail', as main.py does
parameters.setup_pipefail(env)

MIRANDMORE_HOME = env['ENV']['MIRANDMORE_HOME']
SCONSCRIPT_HOME = os.path.join(MIRANDMORE_HOME, 'src', 'sconstructs')
env['SCONSCRIPT_HOME'] = SCONSCRIPT_HOME
env['MIRANDMORE_BIN'] = os.path.join(MIRANDMORE_HOME, 'src', 'utils')
VERSION = parameters.read_version(MIRANDMORE_HOME)

def caller_path(path):
    return os.path.normpath(os.path.join(caller_dir, str(path)))

for name in input_names:
    if name not in set_names:
        print('ERROR: ' + name + ' is not set (in vars.py or ' + name + '=...)')
        Exit(1)

out_dir = caller_path(env['OUT'])
inputs = {}
for name in input_names:
    env.Replace(**{name: caller_path(env[name])})
    inputs[name] = env[name]
if spec['kind'] == 'hairpins':
    run_parameters = reference.hairpin_parameters(env)
    env.Replace(CHRM_PREFIX_TO_REMOVE = run_parameters['CHRM_PREFIX_TO_REMOVE'])
else:
    run_parameters = {}

missing = [name + ' = ' + path for name, path in sorted(inputs.items())
           if not os.path.isfile(path)]
if missing:
    print('ERROR: file not found: ' + '; '.join(missing))
    Exit(1)

## OUT must not be the project folder nor hold an input: the index symlinks
## the genome into OUT, and SCons would see a dependency cycle
real_out = os.path.realpath(out_dir)
input_dirs = set()
for path in inputs.values():
    input_dirs.add(os.path.realpath(os.path.dirname(path)))
    input_dirs.add(os.path.dirname(os.path.realpath(path)))
if real_out == os.path.realpath(caller_dir) or real_out in input_dirs:
    print('ERROR: OUT must be a separate folder, not the project folder or the folder of ' +\
          ' or '.join(input_names) + ': ' + out_dir)
    Exit(1)

## OUT must not be inside a folder that mirandmore -c deletes: of this
## project, or of another project (the folder's parent has a vars.py or a
## meta.csv). Its later runs would rewrite or delete the files.
cleaned_dirs = ['mirandmore_dbs', 'samples', 'results']
cleaned = reference.cleaned_folder(out_dir, caller_dir, cleaned_dirs) or \
          reference.project_cleaned_ancestor(out_dir, cleaned_dirs)
if cleaned:
    print('ERROR: OUT ' + out_dir + ' is inside ' + cleaned + ', which mirandmore -c deletes: '\
          'choose another folder')
    Exit(1)

def vars_line(index):
    if spec['kind'] == 'genome_index':
        return "BOWTIE_GENOME_INDEX = '" + os.path.join(out_dir, index) + "'"
    return "HAIRPINS_DIR = '" + out_dir + "'"

## 1. OUT: new or empty, or made by this command (a manifest, or the stamp
## of an unfinished build); one build at a time
def read_state():
    return (reference.read_manifest('.'),
            reference.read_manifest('.', reference.STAMP_NAME))

def refuse_foreign(existing, stamp):
    ## (ignoring the lock and the SCons state that a dry run, -n, leaves)
    if existing is None and stamp is None and \
       [entry for entry in os.listdir('.')
        if entry not in (reference.LOCK_NAME, '.sconsign.dblite')]:
        print('ERROR: OUT is not empty and was not made by mirandmore ' + command + ': ' +\
              out_dir + '. Choose an empty or new folder.')
        Exit(1)

## the sha256 of the inputs (computed once)
_checksums = {}
def checksums():
    if not _checksums:
        _checksums.update((name, reference.sha256_file(path)) for name, path in inputs.items())
    return _checksums

def differences(manifest):
    return reference.compare(manifest, spec['kind'], checksums(), run_parameters,
                             reference.tool_versions(spec['compared_tools']))

def check_state(final):
    '''Stop if OUT is up to date or refused; otherwise return its manifest
    (None if it has none). `final`: print the notes (the last check).'''
    snapshot = reference.folder_snapshot('.')
    existing, stamp = read_state()
    refuse_foreign(existing, stamp)
    ## a folder with a manifest is not built again: up to date, or
    ## refused; its missing files (if any) are rebuilt
    if existing is not None:
        found = differences(existing)
        if found:
            print('ERROR: OUT was built from other inputs:')
            for message in found:
                print('  ' + message)
            print('Choose another OUT, or delete ' + out_dir + ' to build it again.')
            Exit(1)
        if spec['kind'] == 'genome_index':
            expected = reference.genome_index_files(existing.get('index', ''))
        else:
            expected = reference.HAIRPIN_FOLDER_FILES
        missing = reference.missing_files('.', expected)
        note = reference.version_note(existing, VERSION)
        if not missing:
            ## (unless a build started while the inputs were hashed: then
            ## the locked check decides)
            if not reference.folder_unchanged(snapshot, reference.folder_snapshot('.')):
                return existing
            if note:
                print(note)
            print('OUT is up to date. Set in vars.py:')
            print(vars_line(existing.get('index', '')))
            Exit(0)
        ## the same genome under another name: the build would make an
        ## index of the new name next to the old one
        if spec['kind'] == 'genome_index' and existing.get('index') != genome_index_name:
            recorded = existing.get('inputs', {}).get('GENOME', {}).get('path', '')
            print("ERROR: OUT's index is " + str(existing.get('index')) + ', built from a genome '\
                  'now named differently; run with GENOME set to a file named ' +\
                  os.path.basename(str(recorded)) + ', or delete the folder')
            Exit(1)
        if final:
            if note:
                print(note)
            print('OUT is missing file(s), rebuilding them: ' + ', '.join(missing))
    ## an unfinished build resumes only with the same inputs, parameters and
    ## tools (files of an older bedtools must not get a manifest of the new one)
    elif stamp is not None:
        found = differences(stamp)
        if found:
            print('ERROR: OUT holds an unfinished build from other inputs:')
            for message in found:
                print('  ' + message)
            print('Delete it or choose another OUT.')
            Exit(1)
    return existing

def refuse_unwritable():
    print('ERROR: OUT is not writable: ' + out_dir)
    Exit(1)

## the index name bowtie_index.py gives (${SOURCE.filebase})
genome_index_name = os.path.splitext(os.path.basename(env['GENOME']))[0]

## Checked first without writing anything (an up-to-date folder may be
## read-only, e.g. shared); then, if the build will write, again under the
## lock, held until the process ends: one build at a time
existing = check_state(final = dry_run)
if not dry_run:
    if not os.access('.', os.W_OK):
        refuse_unwritable()
    locked = reference.lock_folder('.')
    if locked == 'busy':
        print('ERROR: another mirandmore build is running in ' + out_dir)
        Exit(1)
    if locked == 'unwritable':
        refuse_unwritable()
    if locked == 'unsupported':
        print('warning: cannot lock ' + os.path.join(out_dir, reference.LOCK_NAME) +\
              ': make sure that no other mirandmore build runs in OUT')
    existing = check_state(final = True)

## 2. Build, as a run does
if spec['kind'] == 'genome_index':
    env_bowtie_index = env.Clone()
    env_bowtie_index['FASTA_TO_INDEX'] = File(env['GENOME'])
    built = SConscript('bowtie_index.py',
                       variant_dir = '.',
                       src_dir = SCONSCRIPT_HOME,
                       duplicate = 0,
                       exports = '''env_bowtie_index''')
    index = os.path.basename(built[0].path)[:-len('.1.ebwt')]
    ## the genome FASTA symlink that bowtie_index.py makes next to the index
    built = Flatten([built, File(os.path.basename(env['GENOME']))])
else:
    if env['CHRM_PREFIX_TO_REMOVE']:
        fixed_gff = reference.fix_chrom_names(env, env['GFF_FILE'],
                                              env['CHRM_PREFIX_TO_REMOVE'],
                                              'annotation_files')
        env.Replace(GFF_FILE = fixed_gff)
    env.Replace(PRECURSORS_FASTA = None)
    env_hairpins = env.Clone()
    hairpin_files = SConscript('hairpins.py',
                               variant_dir = '.',
                               src_dir = SCONSCRIPT_HOME,
                               duplicate = 0,
                               exports = '''env_hairpins''')
    ## and the extended precursor FASTA symlink next to their index
    ext_fasta_link = os.path.join(os.path.dirname(hairpin_files['EXT_PRE_BWT_IDX']),
                                  hairpin_files['EXT_HAIRPINS_FASTA'][0].name)
    built = Flatten([hairpin_files['PRECURSORS_FASTA'], hairpin_files['ALL'],
                     File(ext_fasta_link)])
    index = None

## 3. The stamp of the build, before anything is built (not with -n or -q);
## with a manifest (missing files), the stamp replaces it until the build ends
if not dry_run:
    reference.write_manifest('.', reference.make_manifest(
                                      spec['kind'], inputs, run_parameters,
                                      reference.tool_versions(spec['recorded_tools']),
                                      VERSION, index = index, checksums = checksums()),
                             reference.STAMP_NAME)
    if existing is not None:
        os.remove(reference.MANIFEST_NAME)

## 4. The manifest, last; then the stamp is removed
def write_reference_manifest(target, source, env):
    folder = os.path.dirname(target[0].abspath)
    manifest = reference.make_manifest(spec['kind'], inputs, run_parameters,
                                       reference.tool_versions(spec['recorded_tools']),
                                       VERSION, index = index)
    reference.write_manifest(folder, manifest)
    if os.path.exists(os.path.join(folder, reference.STAMP_NAME)):
        os.remove(os.path.join(folder, reference.STAMP_NAME))
    print('Built ' + out_dir + '. Set in vars.py:')
    print(vars_line(index))
    return None

manifest_node = env.Command(reference.MANIFEST_NAME, built,
                            Action(write_reference_manifest, None))
Default(manifest_node)
