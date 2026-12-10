'''
Builds the miRNA annotation (hairpin) files that the run uses to quantify
the reads, in the directory it is called with as variant dir (a run's
mirandmore_dbs, or a reusable hairpins folder):
 * hairpins.fa: the known precursor sequences (only if PRECURSORS_FASTA is
   None), extracted from GENOME with the GFF_FILE coordinates
 * annotation_files/: the processed annotation and extended annotation
   (annotations.py)
 * bwt_ext_hairpins_index/: the Bowtie index of the extended precursors

Imports env_hairpins, an environment with:
 * GENOME: the genome FASTA (path)
 * GFF_FILE: the miRNA annotation (node or path), chromosome names already
   fixed (see reference.fix_chrom_names)
 * PRECURSORS_FASTA: the precursor sequences (node), or None to build
   hairpins.fa from GENOME and GFF_FILE
 * EXTENDED_N, CHRM_PREFIX_TO_REMOVE, SCONSCRIPT_HOME and the run's other
   variables

Returns hairpin_files, a dict with:
 * MATURE_TABLE, HAIRPIN_EXTENDED_TO_FOLD, HAIRPIN_ANNOTATION_BLOB,
   EXT_HAIRPINS_FASTA: the nodes of the extended annotation the run's steps
   read through these environment variables
 * EXT_PRE_BWT_IDX: the basename (string) of the extended precursor index
 * EXTENDED_GFF: the extended precursor GFF node
 * PRECURSORS_FASTA: the precursor sequences used (the node given, or
   hairpins.fa)
 * ALL: every node built here that the quantification must depend on
'''

import os

Import('*')

env = env_hairpins.Clone()

SCONSCRIPT_HOME = env['SCONSCRIPT_HOME']

if env['PRECURSORS_FASTA'] is None:
    ## USE ONLY KNOWN MIRS
    precursors_fasta_cmd = '''grep miRNA_primary_transcript ${SOURCES[1]}| '''\
                           '''sed "s/miRNA_primary_transcript\\(.\\+\\)'''\
                           '''Name=\\(.\\+\\)/\\2\\1Name=\\2/" '''\
                           '''| bedtools getfasta -s -name -fi '''\
                           '''${SOURCES[0]} -bed - |'''\
                           '''sed -E 's/^>([^:(]+).*/>\\1/' - >${TARGET}'''

    precursors_fasta_sources = [File(env['GENOME']), env['GFF_FILE']]
    precursors_fasta = env.Command('hairpins.fa',
                                   precursors_fasta_sources,
                                   precursors_fasta_cmd)

    env.Replace(PRECURSORS_FASTA = precursors_fasta)

## Prepare MiR&moRe annotation files and indexes
annotation_dir = 'annotation_files'
env_annotation = env.Clone()
env_annotation['GENOME_FASTA'] = File(env['GENOME'])

mirandmore_annotation = SConscript(os.path.join(annotation_dir,
                                                'annotations.py'),
                                   variant_dir = annotation_dir,
                                   src_dir = SCONSCRIPT_HOME,
                                   duplicate = 0,
                                   exports = '''env_annotation ''')

annotation_results = mirandmore_annotation[0]
extended_precursors = mirandmore_annotation[1]

## BUILD EXTENDED HAIRPINS SEQUENCE INDEX FOR BOWTIE
ext_hairpins_index_dir = 'bwt_ext_hairpins_index'

env_bowtie_index = env.Clone()
env_bowtie_index['FASTA_TO_INDEX'] = extended_precursors[1]
ext_hairpins_bowtie_index = SConscript(os.path.join(ext_hairpins_index_dir,
                                                    'bowtie_index.py'),
                                       variant_dir = ext_hairpins_index_dir,
                                       src_dir = SCONSCRIPT_HOME,
                                       duplicate = 0,
                                       exports = '''env_bowtie_index ''')

Clean('#', [Dir(annotation_dir), Dir(ext_hairpins_index_dir)])

hairpin_files = {
    'MATURE_TABLE': annotation_results['extended_annotation'][0][0],
    'HAIRPIN_EXTENDED_TO_FOLD': annotation_results['extended_annotation'][1][0],
    'HAIRPIN_ANNOTATION_BLOB': annotation_results['extended_annotation'][2][0],
    'EXT_HAIRPINS_FASTA': extended_precursors[1],
    ## path from the top directory, as str() gives at the top level
    'EXT_PRE_BWT_IDX': ext_hairpins_bowtie_index[0].path.replace('.1.ebwt', ''),
    'EXTENDED_GFF': extended_precursors[0][0],
    'PRECURSORS_FASTA': env['PRECURSORS_FASTA'],
    ## in the order main.py passed them to Depends
    'ALL': Flatten([ext_hairpins_bowtie_index] +
                   [annotation_results[f] for f in list(annotation_results.keys())] +
                   [extended_precursors]),
}

Return('hairpin_files')
