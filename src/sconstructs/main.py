import os, csv, re, itertools, collections, shutil
from collections import defaultdict

def get_matching_nodes(nodelist, rexpression):
    files = []
    for node in Flatten(nodelist):
        if re.match(rexpression, node.path):
            files.append(node)
    return files


import parameters
import reference

vars = Variables('vars.py')
parameters.add_run_parameters(vars)

## SCons silently ignores the variables of vars.py that are not declared,
## e.g. misspelled parameter names: stop with an error instead
if not parameters.check_vars_py('vars.py', vars.keys()):
    Exit(1)

env = Environment(ENV = os.environ,
                  variables = vars)

## (UnknownVariables() is not used: recent SCons versions also list there
## any helper variable or module of vars.py)
unknown_args = sorted(k for k in ARGUMENTS.keys() if k not in vars.keys())
if unknown_args:
    print('ERROR: unknown parameter(s) in the command line: ' + ', '.join(unknown_args))
    Exit(1)

## The parameters of the run as set (the default, vars.py or the command
## line), before main.py changes some of them (e.g. relative paths made
## absolute, the ADAPTER name replaced by its sequence): for the run-info
## file results/mirandmore_run.json (see the end of this file)
run_parameters = {name: env[name] for name in vars.keys()}
run_parameter_sources = parameters.parameter_sources(vars.keys(), 'vars.py', ARGUMENTS)

Help(vars.GenerateHelpText(env))
## mirandmore -h: print the parameters and stop here, before reading the
## project files (meta.csv, the genome), so that it works in any directory
if GetOption('help'):
    print('miR&moRe2 parameters (set them in vars.py):\n')
    print(vars.GenerateHelpText(env))
    Exit(0)

## Run the commands with bash and 'set -o pipefail' (see parameters.py)
parameters.setup_pipefail(env)

SCONSCRIPT_HOME = os.path.join(env['ENV']['MIRANDMORE_HOME'],'src','sconstructs')
env['SCONSCRIPT_HOME'] = SCONSCRIPT_HOME
## the pipeline scripts (the launcher puts this directory on the PATH)
env['MIRANDMORE_BIN'] = os.path.join(env['ENV']['MIRANDMORE_HOME'],'src','utils')

env.SetDefault(NON_MIRNAS = False)

env.Replace(GENOME =  File(env['GENOME']).abspath)
if env['GENE_ANNOTATION'] != '':
    env.Replace(GENE_ANNOTATION = File(env['GENE_ANNOTATION']).abspath)
env.Replace(META = File(env['META']).abspath)

## format read encoding and adapter parameters

if env['ADAPTER'] == "classic":
    primer = "TCGTATGCCGTCTTCTGCTTG"
elif env['ADAPTER'] == "truseq":
    primer = "TGGAATTCTCGGGTGCCAAGG"
elif env['ADAPTER'] == "bmr":
    primer = "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCAG"
elif env['ADAPTER'] == "vigneault":
    primer  = "AACGGGCTAATATTTATCGGTGGC"
else:
    primer = env['ADAPTER']

env.Replace(ADAPTER = primer)


# directory to store miR&moRe configuration/setting files
mirandmore_dbs_dir = 'mirandmore_dbs'
mirandmore_annotation_dir = os.path.join(mirandmore_dbs_dir, 'annotation_files')

env.Replace(GFF_FILE = File(env['GFF_FILE']).abspath)
## both '' and "''" (the default) mean that chromosome names are not changed
env.Replace(CHRM_PREFIX_TO_REMOVE = reference.chrm_prefix(env['CHRM_PREFIX_TO_REMOVE']))

samples_dir = 'samples'
results_dir = 'results'

## REUSABLE REFERENCE FOLDERS (mirandmore build-hairpins, build-genome-index):
## checked here, before anything is built (also with mirandmore -n)
VERSION = parameters.read_version(env['ENV']['MIRANDMORE_HOME'])

_checksums = {}
def input_checksum(name):
    '''sha256 of the GENOME or GFF_FILE of the run (computed once)'''
    if name not in _checksums:
        if not os.path.isfile(env[name]):
            print('ERROR: file not found: ' + name + ' = ' + env[name])
            Exit(1)
        _checksums[name] = reference.sha256_file(env[name])
    return _checksums[name]

def refuse_cleaned_folder(name, folder):
    '''mirandmore -c deletes these project folders, with anything inside'''
    cleaned = reference.cleaned_folder(folder, Dir('#').abspath,
                                       [mirandmore_dbs_dir, samples_dir, results_dir])
    if cleaned:
        print('ERROR: ' + name + ' ' + folder + ' is inside ' + cleaned +\
              ', which mirandmore -c deletes: move it to another folder')
        Exit(1)

## mirandmore -c only checks that it would not delete a folder: a folder
## that a run would refuse (e.g. after a tool update) must not stop the
## cleaning of the project
cleaning = GetOption('clean')

hairpins_dir = ''
if env['HAIRPINS_DIR'] != '':
    hairpins_dir = os.path.normpath(os.path.join(Dir('#').abspath, env['HAIRPINS_DIR']))
    if env['PREDICT_NOVEL_PREMIRS'] and not cleaning:
        print('ERROR: HAIRPINS_DIR cannot be used with PREDICT_NOVEL_PREMIRS = True: '\
              'the annotation includes the novel precursors of this project')
        Exit(1)
    refuse_cleaned_folder('HAIRPINS_DIR', hairpins_dir)
if hairpins_dir and not cleaning:
    hairpins_manifest = reference.read_manifest(hairpins_dir)
    if not os.path.isdir(hairpins_dir):
        differences = ['the folder does not exist']
    else:
        ## a missing or unreadable manifest, another kind or format
        differences = reference.compare(hairpins_manifest, 'hairpins', {}, {}, {})
    if not differences:
        ## the checksums of the original GENOME and GFF_FILE (not of the GFF
        ## with fixed chromosome names), as build-hairpins records them
        differences = reference.compare(hairpins_manifest, 'hairpins',
                                        {'GENOME': input_checksum('GENOME'),
                                         'GFF_FILE': input_checksum('GFF_FILE')},
                                        reference.hairpin_parameters(env),
                                        reference.tool_versions(['bedtools', 'RNAfold']))
        missing = [f for f in reference.HAIRPIN_FOLDER_FILES
                   if not os.path.isfile(os.path.join(hairpins_dir, f))]
        if missing:
            differences.append('missing file(s): ' + ', '.join(missing))
    if differences:
        print('ERROR: HAIRPINS_DIR ' + hairpins_dir + ' cannot be used:')
        for message in differences:
            print('  ' + message)
        print('Rebuild it with mirandmore build-hairpins.')
        Exit(1)
    note = reference.version_note(hairpins_manifest, VERSION)
    if note:
        print(note)

## with HAIRPINS_DIR, the folder has the GFF with fixed chromosome names
if env['CHRM_PREFIX_TO_REMOVE'] and not hairpins_dir:
    fix_annotation_chrom_names = reference.fix_chrom_names(env, env['GFF_FILE'],
                                                           env['CHRM_PREFIX_TO_REMOVE'],
                                                           mirandmore_annotation_dir)
    env.Replace(GFF_FILE = fix_annotation_chrom_names)

bowtie_indexes = []
if env['BOWTIE_GENOME_INDEX'] == '':
    genome_index_dir = os.path.join(mirandmore_dbs_dir, 'bwt_genome_index')
    env_bowtie_index = env.Clone()
    env_bowtie_index['FASTA_TO_INDEX'] = File(env['GENOME'])  
    genome_bowtie_index = SConscript(os.path.join(genome_index_dir, 'bowtie_index.py'),
                                     variant_dir = genome_index_dir,
                                     src_dir = SCONSCRIPT_HOME,
                                     duplicate = 0,
                                     exports = '''env_bowtie_index''')
    
    env.Replace(BOWTIE_GENOME_INDEX = genome_bowtie_index[0].abspath[:-7])
else:
    ## just use the first index file as mock
    env.Replace(BOWTIE_GENOME_INDEX = File(env['BOWTIE_GENOME_INDEX'] + ".1.ebwt").abspath[:-7])
    genome_bowtie_index = [File(env['BOWTIE_GENOME_INDEX'] + '.1.ebwt')]
    ## an index built by mirandmore build-genome-index: check its genome
    ## (an index without a manifest of its own is used unchecked)
    index_dir, index_name = os.path.split(env['BOWTIE_GENOME_INDEX'])
    index_manifest = reference.read_manifest(index_dir)
    if index_manifest is not None and '_error' in index_manifest:
        if not cleaning:
            print('warning: BOWTIE_GENOME_INDEX not checked: ' +\
                  os.path.join(index_dir, reference.MANIFEST_NAME) + ' is unreadable: ' +\
                  index_manifest['_error'])
    elif index_manifest is not None and index_manifest.get('kind') == 'genome_index' and \
         index_manifest.get('index') == index_name:
        refuse_cleaned_folder('BOWTIE_GENOME_INDEX', index_dir)
        header = 'cannot be used:'
        ## another manifest format
        differences = [] if cleaning else \
                      reference.compare(index_manifest, 'genome_index', {}, {}, {})
        if not cleaning and not differences:
            header = 'was built from another genome:'
            differences = reference.compare(index_manifest, 'genome_index',
                                            {'GENOME': input_checksum('GENOME')}, {}, {})
        if differences:
            print('ERROR: BOWTIE_GENOME_INDEX ' + env['BOWTIE_GENOME_INDEX'] + ' ' + header)
            for message in differences:
                print('  ' + message)
            Exit(1)


bowtie_indexes.append(genome_bowtie_index)


samples = defaultdict(str)

with open(env['META']) as csvfile:
    reader = csv.DictReader(csvfile,delimiter=";")
    for row in reader:
        samples[row['sample']]=(os.path.abspath(row['file'])) 

#runs = []

## For each sample map unique reads to genome to predict novel precursors and miRNAs
mirandmore_quality                 = 'read_quality_stats.py'
if env['TRIMMER'] == 'fastxtoolkit':
    ## fastx_toolkit is not a dependency of miR&moRe2 any more (no recent
    ## builds, none for macOS arm64): it must be installed separately
    if not env['NOADAPTER'] and shutil.which('fastx_clipper', path = env['ENV'].get('PATH')) is None:
        print("ERROR: TRIMMER = 'fastxtoolkit' needs fastx_clipper (FASTX-Toolkit), "\
              "which is not installed. Install it (e.g. conda install bioconda::fastx_toolkit) "\
              "or use TRIMMER = 'cutadapt', the default.")
        Exit(1)
    mirandmore_trim                = 'trim.py'
else:
    if env['TRIMMER'] != 'cutadapt':
        print('Trimmer', env['TRIMMER'], 'not available. Will use cutadapt.')
    mirandmore_trim                = 'cutadapt.py'
mirandmore_filter                  = 'filter.py'
mirandmore_collapse                = 'collapse.py'
mirandmore_align_uniques           = 'align_uniques.py'
mirandmore_serialize_uniques_align = 'serialize_uniques_align.py'

results          = {} ## dict (of dicts) to store results of each sample analysis 

## A unique 3-character prefix for each sample's collapsed read names
## (PREFIX_N_xCOUNT, the miRDeep2 format). The reads of all the samples are
## pooled for the novel precursor prediction and miRDeep2 identifies reads
## by name: the former prefix (last 3 characters of the sample name, e.g.
## 'ep1' for both 'ctrl_rep1' and 'trt_rep1') produced colliding names.
def base36(n, width = 3):
    digits = '0123456789abcdefghijklmnopqrstuvwxyz'
    code = ''
    for i in range(width):
        n, r = divmod(n, 36)
        code = digits[r] + code
    return code

if len(samples) > 36**3:
    print('ERROR: too many samples (max ' + str(36**3) + ')')
    Exit(1)
read_id_prefixes = dict((s, base36(i)) for i, s in enumerate(sorted(samples.keys())))
new_matures_gffs = [] ## list of new mature annotation files (one per sample)

for sample in sorted(samples.keys()):

    readset = File(samples[sample])
    sample_dir = os.path.join(samples_dir,sample)

    results[sample] = {} ## set key to sample name and then populate with analysis step results

    ## READ QUALITY STATISTICS
    sample_quality_dir = os.path.join(sample_dir, 'read_quality_stats')    
    env_read_qual_stat = env.Clone()
    env_read_qual_stat['READS'] = readset
    quality = SConscript(os.path.join(sample_quality_dir, mirandmore_quality),
                       variant_dir = sample_quality_dir, src_dir = SCONSCRIPT_HOME, 
                       duplicate = 0, exports = 'env_read_qual_stat')

    results[sample]['quality'] = quality ## save quality results for the sample
    Clean('.', sample_quality_dir)
    
    ## TRIM READ ADAPTERS (IF NEEDED)
    trim_dir = os.path.join(sample_dir, "trimmed_reads")
    if not env['NOADAPTER']:
        env_trim = env.Clone()
        env_trim['READS'] = readset
        env_trim['SAMPLE'] = sample
        env_trim['MIN_LEN'] = env['MIN_LEN_FILTER']
        offset2enc = {'phred':33, 'solexa':64}
        env_trim.Replace(QUALITY_ENCODING = offset2enc[env['QUALITY_ENCODING']])

        if env['TRIMMER'] == 'fastxtoolkit':
            trimmed = SConscript(os.path.join(trim_dir, mirandmore_trim),
                                 variant_dir = trim_dir, 
                                 src_dir = SCONSCRIPT_HOME,
                                 duplicate = 0, 
                                 exports = 'env_trim')
        else:
            env_cutadapt = env_trim
            trimmed = SConscript(os.path.join(trim_dir, mirandmore_trim),
                                 variant_dir = trim_dir, 
                                 src_dir = SCONSCRIPT_HOME,
                                 duplicate = 0, 
                                 exports = 'env_cutadapt')

    else:
        trimmed = [readset]
    
    results[sample]['trimmed'] = trimmed
    Clean('.', trim_dir)
    
    ## APPLY QUALITY AND LENGTH FILTERS TO INPUT READS
    filter_dir = os.path.join(sample_dir, 'filtered_reads')
    env_filter = env.Clone()
    env_filter['READS'] = trimmed[0]
    env_filter['SAMPLE'] = sample
    env_filter['LONG_READS_FILE'] = ''
    if env['TRIMMER'] == 'fastxtoolkit' or env['NOADAPTER']:
        ## no trimmer saved the too long reads: let the filter save them
        env_filter['LONG_READS_FILE'] = sample + "_length_discarded_reads.fq.gz" 
    filtered = SConscript(os.path.join(filter_dir, mirandmore_filter),
                          variant_dir = filter_dir, 
                          src_dir = SCONSCRIPT_HOME,
                          duplicate = 0, 
                          exports = 'env_filter')
    
    results[sample]['filtered'] = filtered
    Clean('.', filter_dir)
    
    if env['TRIMMER'] == 'fastxtoolkit' or env['NOADAPTER']:
        ## filtered[0] are the reads that passed the filters
        results[sample]['length_discarded'] = filtered[2]
    else:
        results[sample]['length_discarded'] = trimmed[2]
    
    ## COLLAPSE READS INTO UNIQUE SEQUENCES
    aligned_uniques_dir = os.path.join(sample_dir, "genomic_alignments")
    
    env_collapse = env.Clone()
    env_collapse['READS2COLLAPSE'] = filtered[0]
    env_collapse['SAMPLE'] = sample
    env_collapse['READ_ID_PREFIX'] = read_id_prefixes[sample]
    collapsed = SConscript(os.path.join(aligned_uniques_dir, mirandmore_collapse),
                           variant_dir = aligned_uniques_dir, 
			   src_dir = SCONSCRIPT_HOME,
                           duplicate = 0, 
			   exports = 'env_collapse')
    
    results[sample]['collapsed'] = collapsed
    
    ## ALIGN UNIQUE SEQUENCES TO THE WHOLE REFERENCE GENOME
    env_aligned_uniques = env.Clone()
    #env_aligned_uniques['CPUS']  = CPUS
    env_aligned_uniques['SAMPLE'] = sample
    env_aligned_uniques['GENOME_BWT_INDEX'] = str(genome_bowtie_index[0]).replace('.1.ebwt','')
    env_aligned_uniques['UNIQUE_READS'] = collapsed
    aligned_uniques = env.SConscript(os.path.join(aligned_uniques_dir, 
                                                  mirandmore_align_uniques),
                                     src_dir = SCONSCRIPT_HOME,
                                     variant_dir = aligned_uniques_dir, duplicate = 0,
                                     exports = '''env_aligned_uniques ''')
    Depends(aligned_uniques, bowtie_indexes)
    results[sample]['aligned_uniques'] = aligned_uniques

    ## PREPARE SERIALIZED OBJECT (BLOB) OF UNIQUE SEQUENCE GENOMIC ALIGNMENTS
    ## FOR LATER USE
    env_serialize_uniques_align = env.Clone()
    env_serialize_uniques_align['GENOMIC_HITS'] = aligned_uniques[0]
    env_serialize_uniques_align['SAMPLE'] = sample
    genomic_hits_blob = SConscript(os.path.join(aligned_uniques_dir, 
                                                mirandmore_serialize_uniques_align),
                                   variant_dir = aligned_uniques_dir, 
                                   src_dir = SCONSCRIPT_HOME,
                                   duplicate = 0, 
                                   exports = 'env_serialize_uniques_align')
    
    results[sample]['genomic_hits_blob'] = genomic_hits_blob
    Clean('.', aligned_uniques_dir)
    
    Clean('.', sample_dir)

Clean('.', mirandmore_dbs_dir)


## Precursor predictions
env['NEW_PREMIRS_MIRS_GFF'] = None
if env['PREDICT_NOVEL_PREMIRS']:
    novel_premirs_dir = os.path.join(mirandmore_dbs_dir, 'novel_premirs')
    env_predict_novel_precursors = env.Clone()
    env_predict_novel_precursors['PREPROCESSING_FILES'] = results
    novel_premirs = SConscript(os.path.join(novel_premirs_dir, 
                                            'predict_novel_precursors.py'), 
                                   variant_dir = novel_premirs_dir, 
                                   src_dir = SCONSCRIPT_HOME,
                                   duplicate = 0,
                                   exports = '''env_predict_novel_precursors ''')

    env.Replace(PRECURSORS_FASTA = novel_premirs['PRECURSORS_FASTA'])
    env.Replace(GFF_FILE = novel_premirs['GFF_FILE'])
    env.Replace(NEW_PREMIRS_MIRS_GFF = novel_premirs['NEW_PREMIRS_MIRS_GFF'])
else:
    ## USE ONLY KNOWN MIRS: hairpins.py builds hairpins.fa from the genome
    env.Replace(PRECURSORS_FASTA = None)

## Prepare MiR&moRe annotation files and indexes (hairpins.fa,
## annotation_files/, bwt_ext_hairpins_index/ in mirandmore_dbs), or use
## those of HAIRPINS_DIR (nodes without builders: -c does not delete them)
if hairpins_dir:
    hairpin_files = reference.hairpin_files(hairpins_dir, env)
else:
    env_hairpins = env.Clone()
    hairpin_files = SConscript(os.path.join(mirandmore_dbs_dir, 'hairpins.py'),
                               variant_dir = mirandmore_dbs_dir,
                               src_dir = SCONSCRIPT_HOME,
                               duplicate = 0,
                               exports = '''env_hairpins ''')

env.Replace(PRECURSORS_FASTA = hairpin_files['PRECURSORS_FASTA'])
env['MATURE_TABLE'] = hairpin_files['MATURE_TABLE']
env['HAIRPIN_EXTENDED_TO_FOLD'] = hairpin_files['HAIRPIN_EXTENDED_TO_FOLD']
env['HAIRPIN_ANNOTATION_BLOB'] = hairpin_files['HAIRPIN_ANNOTATION_BLOB']
env['EXT_HAIRPINS_FASTA'] = hairpin_files['EXT_HAIRPINS_FASTA']
env['EXT_PRE_BWT_IDX'] = hairpin_files['EXT_PRE_BWT_IDX']

bowtie_indexes.append(genome_bowtie_index)

## Gene annotation for the non-miRNA reads, sorted as the alignments are
## sorted in non_mirnas.py (bedtools coverage -sorted fails on the usual
## GTF chromosome order chr1, chr2, ..., chr10)
sorted_gene_annotation = env['GENE_ANNOTATION']
if env['NON_MIRNAS'] and env['GENE_ANNOTATION'] != '':
    sorted_gene_annotation = env.Command(os.path.join(mirandmore_dbs_dir,
                                                      'gene_annotation.sorted.gtf'),
                                         env['GENE_ANNOTATION'],
                                         "grep -v '^#' $SOURCE | "\
                                         "LC_ALL=C sort -k1,1 -k4,4n > $TARGET")[0]

## QUANTIFY MIRNA EXPRESSION FOR EACH SAMPLE
## Table of all the small RNAs (known miRs, moRs, loops, new sister miRs)
## found in any sample: each sample's reads are assigned to this common
## table. Its builder is defined below, after the samples' discovery step.
merged_mature_table = File(os.path.join(mirandmore_dbs_dir, 'srna_elements',
                                        'mature-table-with-new.txt'))
env['MERGED_MATURE_TABLE'] = merged_mature_table

quantify_results = {}
for sample in sorted(samples.keys()):

    sample_dir = os.path.join(samples_dir,sample)
    
    env_quantify = env.Clone()
    
    env_quantify['SAMPLE'] = sample
    env_quantify['FILTERED_READS']  = results[sample]['filtered'][0]
    env_quantify['GENOMIC_HITS_BLOB'] = results[sample]['genomic_hits_blob']
    env_quantify['UNIQUE_READS'] = results[sample]['collapsed']

    quantify_sample = SConscript(os.path.join(sample_dir,'quantify.py'),
                           src_dir = SCONSCRIPT_HOME,
                           variant_dir = sample_dir, 
                           duplicate = 0,
                           exports = '''env_quantify ''')
    
    ## Must set explicit dependencies since the code in 'rna.py' library may hide dependencies
    Depends(quantify_sample[0], hairpin_files['ALL'])
    
    quantify_results[sample] = quantify_sample[1]
    results[sample]['quantify'] = quantify_sample[0]
    
    if env['NON_MIRNAS']:
        ## CHARACTERIZE THE READS DISCARDED FOR EXCESSIVE LENGTH AND NOT
        ## ALIGNED TO MIRNA PRECURSORS:
        ## 1. align to the whole genome; 
        ## 2. intersect with the given annotation (if any)
        env_non_mirna = env.Clone()
        env_non_mirna['READS'] = [results[sample]['length_discarded'], 
                                  quantify_results[sample]['PRE_UNMAPPED']]
        env_non_mirna['SCONSCRIPT_HOME'] = SCONSCRIPT_HOME
        env_non_mirna['SAMPLE'] = sample
        env_non_mirna['ANNOTATION'] = sorted_gene_annotation
        env_non_mirna['BOWTIE_EXTRA_PARAMS'] = env['NM_BOWTIE_PARAMS'].split()
        non_mirna_dir = os.path.join(sample_dir, 'non_mirnas')
        non_mirna = SConscript(os.path.join(non_mirna_dir, 
                                            'non_mirnas.py'),
                              variant_dir = non_mirna_dir, 
                              src_dir = SCONSCRIPT_HOME,
                              duplicate = 0, exports = 'env_non_mirna')
        results[sample]['non_mirna'] = non_mirna
        Clean('.', non_mirna_dir)

collect_gene_counts = []
if env['NON_MIRNAS']:
    ## MERGE SAMPLES' NON-MIRNA COUNTS
    sample_file_str = []
    gene_count_files = []
    for sample in list(samples.keys()):
        count_file = results[sample]['non_mirna']['GENE_COUNTS']
        if count_file:
            count_file = count_file[0]
            sample_file_str.append("'" + sample + "' = '" + count_file.abspath + "'")
            gene_count_files.append(count_file)       
        else:
            sample_file_str.append("'" + sample + "' = 'None'")
    
    if len(gene_count_files) > 0:
        gene_count_vector = "files <- c(" + ','.join(sample_file_str) + ")"
        
        collect_gene_counts_cmd = '''Rscript -e " ''' + gene_count_vector +\
                '''; merged.gtf.counts.file <- '${TARGETS[0]}'; '''\
                '''count.matrix.file <- '${TARGETS[1]}'; '''\
                '''source(file.path('$MIRANDMORE_BIN', 'collect_gene_counts.R')) " '''
        
        collect_gene_counts_targets = [os.path.join(results_dir, f) for f in 
                                          ['non_mirna_gene_counts.gtf.csv',
                                           'non_mirna_gene_counts.csv']]
        collect_gene_counts = env.Command(collect_gene_counts_targets,
                                             gene_count_files,
                                             collect_gene_counts_cmd)


#read_quality_stats_dir = 'read_quality_stats'
### COLLECT TRIMMING STATISTICS
#env_summarize_depth = env.Clone()
#trim_results = [results[s]['trimmed'] for s in samples.keys()]
#env_summarize_depth['TRIMMING_REPORT_FILES'] = get_matching_nodes(trim_results, ".*_trimming_report\.txt")
#
#trimming_reports = SConscript(os.path.join(read_quality_stats_dir, 'mirandmore_summarize_depth'),
#                              src_dir = SCONSCRIPT_HOME,
#                              variant_dir = read_quality_stats_dir, 
#                              duplicate = 0,
#                              exports  = 'env_summarize_depth')
#
### COLLECT FILTERING STATISTICS
#filter_stats_files = []
#for sample in sorted(samples.keys()):
#	filter_stats_files.append(results[sample]['filtered'][1])
#
#collect_filter_stats_cmd = '''grep -H . ${SOURCES} > ${TARGET}'''
#collect_filter_stats = env.Command(os.path.join(read_quality_stats_dir, "filter_reports.txt"), 
#				   [filter_stats_files], 
#				   collect_filter_stats_cmd)
#
### COLLECT QUALITY READS STATISTICS RESULTS
#env_read_quality_stats = env.Clone()
#env_read_quality_stats['SAMPLES'] = samples.keys()
#
#read_quality_stats_nodes = [results[n]['quality'] for n in results.keys()]
#env_read_quality_stats['FASTQC_HTMLS'] = get_matching_nodes(read_quality_stats_nodes, '.*_fastqc\.html')
#
#read_quality_stats = SConscript(os.path.join(read_quality_stats_dir, 'mirandmore_quality_collect'),
#                                src_dir = SCONSCRIPT_HOME,
#                                variant_dir = read_quality_stats_dir, 
#                                duplicate = 0,
#                                exports = 'env_read_quality_stats')
#
#Clean('.', read_quality_stats_dir)


## MERGE THE SMALL RNAS FOUND IN THE SAMPLES INTO A SINGLE TABLE
merged_mature_table_cmd = 'pre_summary_to_mature_table.py -m ${SOURCES[0]} '\
                          '-o ${TARGET} -p ${SOURCES[1:]}'
env.Command(merged_mature_table,
            [env['MATURE_TABLE']] + [quantify_results[s]['TABLES'][1]
                                     for s in sorted(samples.keys())],
            merged_mature_table_cmd)

env['MIR_TABLES'] = [items['TABLES'][0] for items in list(quantify_results.values())]

## COLLECT SAMPLES' MIRNA RESULTS
env_summarize_tables = env.Clone()

env_summarize_tables['UNFILTERED_VARIANT_TABLES'] = [items['UNFILTERED_VARIANTS'] \
                                                     for items in list(quantify_results.values())]

summary_tables = SConscript(os.path.join(results_dir, 'summarize_tables.py'),
                            src_dir = SCONSCRIPT_HOME,
                            variant_dir = results_dir, 
                            duplicate = 0,
                            exports = '''env_summarize_tables ''')

#env['NORMALIZED_DATA'] = summary_tables[1]

## COMPUTE AND SAVE SRNA GENOMIC COORDINATES,
## INCLUDING NOVEL ONES
results_gff_sources = [summary_tables[1],  
                       hairpin_files['EXTENDED_GFF']] 
#'raw_variants.txt','hairpin.extended.gff3'

results_gff_cmd = '''tail -n +2 ${SOURCES[0]} | '''\
                  '''cut -f1,2,4,5 | '''\
                  '''squish_srnas.py -i - | '''\
                  '''gff2maturetable.py -r -g ${SOURCES[1]} -m - | '''\
                  '''sort | uniq | sort -k1,1 -k4,4n > ${TARGETS[0]}'''
results_gff = env.Command(os.path.join(results_dir, 'mnm2_sRNA.gff3'),
                          results_gff_sources,
                          results_gff_cmd)


## RETRIEVE SRNA SEQUENCES
get_sequences_cmd = '''gff32bed.py ${SOURCES[0]} | '''\
                    '''bedtools getfasta -fi $GENOME '''\
                    '''-bed - -s -name+ -tab | '''\
                    '''sed "s_()__" > ${TARGET}'''
get_sequences = env.Command(os.path.join(results_dir, 'mnm2_sRNA.sequences'),
                            results_gff[0],
                            get_sequences_cmd)


## COLLECT NOVEL PREDICTIONS
#env_new_stuff = env.Clone()
#new_stuff = SConscript(os.path.join(results_dir,'new_stuff.py'),
#                       src_dir = SCONSCRIPT_HOME,
#                       variant_dir = results_dir, duplicate = 0,
#                       exports = '''env_new_stuff ''')

### generate HTML with miRNA and miRNA-like expression report
#report_summary_cmd = '''Rscript -e 'results.dir <- dirname("$TARGET.abspath"); '''\
#		'''meta.file <- "${SOURCES[0].abspath}"; '''\
#		'''normalized.data.file <- "${SOURCES[1].abspath}"; '''\
#		'''normalized_variants.file <- "${SOURCES[2].abspath}"; '''\
#		'''new.srna.table.with.seq.file <- "${SOURCES[3].abspath}"; '''\
#		'''rmarkdown::render(input = "$MIRANDMORE_BIN/results_report.Rmd",'''\
#		'''output_file = "$TARGET.abspath", '''\
#		'''intermediates_dir = dirname("$TARGET.abspath") )' '''
#
#normalized_data_file = summary_tables[1] #normalized_data.txt
#normalized_variants_file = summary_tables[3] #normalized_variants.txt
#new_srna_table_with_seq_file = new_stuff[4][0] #new-srna-table-with-seq.txt
#
#report_summary = env.Command(os.path.join(results_dir, 'results_report.html'), 
#			     [env['META'],  
#			      normalized_data_file, 
#                              normalized_variants_file, 
#			      new_srna_table_with_seq_file], 
#			     report_summary_cmd)

## COLLECT PROCESSING STATISTICS
env_processing_stats = env.Clone()
env_processing_stats['RESULTS'] = results
env_processing_stats['QUANTIFY_RESULTS'] = quantify_results
processing_stats = SConscript(os.path.join(results_dir, 'processing_stats.py'),
                              src_dir = SCONSCRIPT_HOME,
                              variant_dir = results_dir, 
                              duplicate = 0,
                              exports = '''env_processing_stats get_matching_nodes''')

Clean('.', results_dir)
Clean('.', samples_dir)

## RUN-INFO FILE: results/mirandmore_run.json records the miR&moRe2
## version, the parameters with where each was set and the versions of
## the tools, so that it describes the run that built the current results.
## It is a target of the result files: written when a run rebuilds any of
## them (after they are built), and only then. A run that rebuilds no result
## file (results up to date, e.g. with another miR&moRe2 version or other
## tools) leaves it as it is; if it is missing, such a run does not write it
## and prints a note (the results come from an earlier run). A run that
## stops with an error before the results are rebuilt leaves it as it is.
## Not written by mirandmore -n, -q or -h; -c deletes it with results/.
import SCons.Node

def result_rebuilt(dependency, target, prev_ni, repo_node = None):
    """Decider of the run-info file: a result file is changed if this run
    rebuilt it (not compared with the previous run: with the default
    decider, a missing run-info file or a change of this code would write
    it for results built by an earlier run)"""
    return dependency.get_state() == SCons.Node.executed

def write_run_info(target, source, env):
    path = target[0].abspath
    if not any(node.get_state() == SCons.Node.executed for node in source):
        if not os.path.exists(path):
            print('NOTE: ' + str(target[0]) + ' not written: this run rebuilt no result file, '
                  'the results come from an earlier run (mirandmore -c, then mirandmore, '
                  'rebuilds them and writes it)')
        return 0
    print('Writing ' + str(target[0]))
    info = parameters.make_run_info(run_parameters, run_parameter_sources,
                                    reference.tool_versions(parameters.run_tools(env)),
                                    VERSION)
    reference.write_manifest(os.path.dirname(path), info, os.path.basename(path))
    return 0

result_files = [node for node in Flatten([summary_tables, results_gff, get_sequences,
                                          processing_stats, collect_gene_counts])
                if isinstance(node, SCons.Node.FS.Base)]   # (Command targets are Entry nodes)
env_run_info = env.Clone()
env_run_info.Decider(result_rebuilt)
run_info = env_run_info.Command(os.path.join(results_dir, parameters.RUN_INFO_NAME),
                                result_files, Action(write_run_info, None))
## kept when the action does not rewrite it
Precious(run_info)
