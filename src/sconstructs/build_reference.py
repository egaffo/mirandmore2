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
if the manifest matches, an error otherwise.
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

unknown_vars = parameters.unknown_vars_py_names(vars_py, vars.keys())
if unknown_vars:
    print('ERROR: unknown parameter(s) in ' + vars_py + ': ' + ', '.join(unknown_vars) +\
          '. Check the parameter names in the README.')
    Exit(1)

## on the command line, only the command's own parameters
other_args = sorted(k for k in ARGUMENTS.keys() if k not in spec['parameters'])
if other_args:
    print('ERROR: ' + command + ' does not take parameter(s): ' + ', '.join(other_args) +\
          '. It takes: ' + ' '.join(spec['parameters']))
    Exit(1)

env = Environment(ENV = os.environ, variables = vars)

## -h: only the command's own parameters
class _OwnParameters(object):
    def __init__(self, variables, keys):
        self.variables, self.keys = variables, keys
    def Add(self, key, *args, **kwargs):
        if (key[0] if isinstance(key, tuple) else key) in self.keys:
            self.variables.Add(key, *args, **kwargs)
own_vars = Variables(None)
own_vars.Add('OUT', 'The folder to build (required)', '')
parameters.add_run_parameters(_OwnParameters(own_vars, spec['parameters']))
Help(own_vars.GenerateHelpText(env))
if GetOption('help'):
    print('mirandmore ' + command + ' parameters (on the command line, KEY=VALUE; '\
          'the defaults come from vars.py in the current directory, if any):\n')
    print(own_vars.GenerateHelpText(env))
    Exit(0)

## Run the commands with bash and 'set -o pipefail', as main.py does
env['SHELL'] = '/bin/bash'
_default_spawn = env['SPAWN']
def _pipefail_spawn(sh, escape, cmd, args, spawn_env):
    return _default_spawn(sh, escape, cmd, ['set -o pipefail;'] + list(args), spawn_env)
env['SPAWN'] = _pipefail_spawn

MIRANDMORE_HOME = env['ENV']['MIRANDMORE_HOME']
SCONSCRIPT_HOME = os.path.join(MIRANDMORE_HOME, 'src', 'sconstructs')
env['SCONSCRIPT_HOME'] = SCONSCRIPT_HOME
env['MIRANDMORE_BIN'] = os.path.join(MIRANDMORE_HOME, 'src', 'utils')
try:
    with open(os.path.join(MIRANDMORE_HOME, 'VERSION')) as version_file:
        VERSION = version_file.read().strip()
except OSError:
    VERSION = 'unknown'

def caller_path(path):
    return os.path.normpath(os.path.join(caller_dir, str(path)))

## the input files: set in vars.py or on the command line (the run
## defaults, e.g. hg38.fa, are not meant for these commands)
input_names = ['GENOME', 'GFF_FILE'] if spec['kind'] == 'hairpins' else ['GENOME']
set_names = parameters.vars_py_names(vars_py) | set(ARGUMENTS.keys())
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

def vars_line(index):
    if spec['kind'] == 'genome_index':
        return "BOWTIE_GENOME_INDEX = '" + os.path.join(out_dir, index) + "'"
    return "HAIRPINS_DIR = '" + out_dir + "'"

## 1. A folder with a manifest is not built again: up to date, or refused
existing = reference.read_manifest('.')
if existing is not None:
    checksums = dict((name, reference.sha256_file(path)) for name, path in inputs.items())
    differences = reference.compare(existing, spec['kind'], checksums, run_parameters,
                                    reference.tool_versions(spec['compared_tools']))
    if differences:
        print('ERROR: OUT was built from other inputs:')
        for message in differences:
            print('  ' + message)
        print('Choose another OUT, or delete ' + out_dir + ' to build it again.')
        Exit(1)
    note = reference.version_note(existing, VERSION)
    if note:
        print(note)
    print('OUT is up to date. Set in vars.py:')
    print(vars_line(existing.get('index', '')))
    Exit(0)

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

## 3. The manifest, last
def write_reference_manifest(target, source, env):
    manifest = reference.make_manifest(spec['kind'], inputs, run_parameters,
                                       reference.tool_versions(spec['recorded_tools']),
                                       VERSION, index = index)
    reference.write_manifest(os.path.dirname(target[0].abspath), manifest)
    print('Built ' + out_dir + '. Set in vars.py:')
    print(vars_line(index))
    return None

manifest_node = env.Command(reference.MANIFEST_NAME, built,
                            Action(write_reference_manifest, None))
Default(manifest_node)
