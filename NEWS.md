# miR&moRe2 news

## v0.5.0 (2026-12-16)

The counts are the same as with v0.4.0, and `vars.py` files of v0.4.0 work
unchanged.

- A run that builds the results writes the run-info file
  `results/mirandmore_run.json`: the miR&moRe2 version, the value of every
  parameter with where it was set (`vars.py`, command line or default) and
  the versions of the tools the run uses (bowtie, samtools, bedtools,
  RNAfold, R, the trimmer, miRDeep2). It describes the run that built the
  current results: written when a run rebuilds any result file, left as it
  is by a run that rebuilds none (e.g. up-to-date results rerun with another
  version or tools). See README.md.
- A git checkout or Docker image of an unreleased commit reports its
  `git describe` as version (e.g. `0.4.0-3-geea6a83`), in the run-info file,
  the reference folder manifests and `mirandmore --version`; a release
  reports its version (e.g. `0.4.0`). Docker images record it in the file
  `GIT_DESCRIBE`.
- Dependencies: GNU `grep` and `coreutils` are now listed (the pipeline uses
  `grep -P` and `sort --parallel`, missing in minimal systems such as busybox
  containers), and ViennaRNA must be 2.7 or later (conda could choose a 2018
  build). The other tools of the Docker image have the same versions as in
  v0.4.0.

## v0.4.0 (2026-12-10)

Results are the same as with v0.3.0, and `vars.py` files of v0.3.0 work
unchanged.

### Reusable reference folders

- `mirandmore build-genome-index OUT=DIR` builds the Bowtie genome index and
  `mirandmore build-hairpins OUT=DIR` builds the miRNA annotation files
  (extended hairpins, mature tables, foldings, blobs, Bowtie index of the
  extended hairpins) in a folder outside any project. They print the line to
  put in `vars.py`. A rerun on the same inputs is "up to date", a different
  input is refused, an interrupted build resumes. See README.md.
- New parameter `HAIRPINS_DIR`: a run uses the folder instead of building the
  annotation. `BOWTIE_GENOME_INDEX` is unchanged.
- Each folder has a manifest (`mirandmore_reference.json`) with the input
  checksums, parameters and tool versions. A run refuses a hairpins folder
  built from a different genome, GFF, `EXTENDED_N`, `CHRM_PREFIX_TO_REMOVE`,
  bedtools or RNAfold version, and checks a genome index against the genome
  when its folder has a manifest.
- `HAIRPINS_DIR` cannot be used with `PREDICT_NOVEL_PREMIRS = True`.
- `mirandmore -c` never deletes the files of a reference folder; a reference
  folder inside the project's `mirandmore_dbs/`, `samples/` or `results/` is
  refused, and the build commands refuse an `OUT` there (in any project).
- The build commands refuse a non-empty `OUT` that they did not make (e.g. a
  downloaded index), resume an interrupted build only with the same inputs,
  parameters and tool versions, rebuild the missing files of a folder, and
  allow one build at a time in an `OUT`. A complete folder is up to date
  also when it is read-only.

## v0.3.0 (2026-12-09)

This release fixes bugs that kept miR&moRe2 from working with current
versions of its dependencies (NumPy, bedtools, Python) and bugs that changed
the reported counts. **Results differ from v0.2.3**: read "Changes to the
results" before comparing with earlier runs. Some `vars.py` files that
v0.2.3 accepted now stop the run with an error (see "Configuration").

### Installation

- Install with conda: a bioconda package `mirandmore2` (recipe in
  `conda/recipe`, to be submitted to bioconda after this release), or, from a
  git checkout, `conda env create -f environment.yml` (see README.md). The
  Docker image is built from the same `environment.yml`.
- miRDeep2 comes from the bioconda `mirdeep2` package (2.0.1.3, miRDeep2
  v0.1.3); the four scripts the pipeline uses are identical to v0.1.2.
- `install_mnm2` is deprecated and will be removed: it installs old tool
  versions that are not tested with this release. It now warns and asks
  for confirmation.
- FASTX-Toolkit is no longer a dependency. `TRIMMER = 'fastxtoolkit'`
  still works if it is installed separately, and otherwise stops with an
  error; cutadapt is the default.

### Launcher

- All the arguments are passed to SCons: `mirandmore -j 4` passed only the
  first one. The v0.2 form `mirandmore "-j 2"` still works.
- `mirandmore -h` lists the parameters in any directory (it failed without
  a `meta.csv`), and `mirandmore --version` prints the version (new
  `VERSION` file).
- The pipeline scripts are run from `src/utils`: the links in `bin/` are
  no longer needed. `bin/` and `tools/R_libs` made by `install_mnm2` are
  still used, but only for the tools and R packages not found in the
  environment (they came first), and `R_LIBS` set by the user is kept (it
  was overwritten).
- The launcher works in paths with spaces.

### Changes to the results

- All samples are quantified on the same small RNAs: the moRNAs, loops and
  new sister miRNAs found in any sample. Each sample used to be quantified
  only on the small RNAs found in that sample, so a small RNA not called in
  a sample (e.g. because of different read lengths) got 0 reads there, and
  the same name could have different coordinates in different samples. This
  could produce spurious presence/absence and differential expression of
  moRNAs, loops and sister miRNAs.
- moRNAs of exactly `MIN_MORNA_LEN` nt (default 18) are called, as the
  README states: the shortest moRNA accepted was 19 nt.
- Loops of precursors whose only annotated mature is on the 5' arm are
  reported. They were always dropped; miRBase v22 has 477 such human
  precursors.
- When a read pack could not be assigned to a precursor element, the packs
  of the same precursor still waiting to be assigned (e.g. moRNAs) were
  lost. They are now assigned, and the log counts the unassigned packs.
- Novel miRNAs on the minus strand (`PREDICT_NOVEL_PREMIRS`) were placed on
  the opposite arm of the precursor, with the wrong -5p/-3p suffix.
- Novel precursor prediction: samples whose names end with the same three
  characters (e.g. `ctrl_rep1` and `trt_rep1`) gave the same names to
  different collapsed reads, which miRDeep2 merged or overwrote. Reads are
  now named with a prefix per sample (`000`, `001`, ... in sample order).
- Names of new sister miRNAs: only the "mir" of the precursor name is
  capitalized. Every "r" was: `rno-mir-21` gave `Rno-miR-21-3p`, novel
  precursors gave `putative_new-miR-chR2_27-3p` and `hsa-mir-548ar` gave
  `hsa-miR-548aR-3p`. The other human names do not change.
- `results/mnm2_sRNA.gff3` and `results/mnm2_sRNA.sequences` report every
  locus of a miRNA annotated in several precursors, not just one (miRBase
  v22 human: 2875 of 2883 loci, instead of 2652).
- Samples without any read assigned to small RNAs are in
  `results/raw_data.txt` and `results/raw_variants.txt` with 0 counts; they
  were missing. If no read is assigned in any sample, the two tables are
  written with the header only, instead of the run failing.
- `QUALITY_ENCODING = 'solexa'` (phred+64) is applied by the read quality
  filters, which always decoded qualities as phred+33 and so let low quality
  reads through.
- `NON_MIRNAS` (experimental): with `NOADAPTER = True` the non-miRNA
  analysis used the reads that passed the filters (miRNA reads included)
  instead of the too long reads; gene annotations sorted as chr1, chr2, ...,
  chr10 made `bedtools coverage` fail; features with identical coordinates
  (e.g. exons shared by transcripts) were counted as the number of
  duplicated rows instead of reads.

### Configuration

- Unknown parameters stop the run with an error: upper-case names in
  `vars.py` (lower-case helper variables are allowed) and variables on the
  command line. They were silently ignored, e.g. `NO_ADAPTER`, which the
  README suggested instead of `NOADAPTER`: adapters were then trimmed from
  already trimmed reads, and most reads were lost.
- `NOADAPTER`, `PREDICT_NOVEL_PREMIRS` and `NON_MIRNAS` accept True/False,
  'True'/'False', yes/no and 1/0, and reject other values. The Python
  booleans True and False were ignored, and the string 'False' enabled the
  option.
- New parameter `MIN_LEN_FILTER` (default 15, as before): the minimum read
  length after adapter trimming. It also applies with `NOADAPTER = True`,
  where no minimum length was applied and empty reads stopped the run.
- `EXTENDED_N`, `CPUS` and `MRD_SCORE_THRESHOLD` can be given as numbers,
  and `CHRM_PREFIX_TO_REMOVE = ''` is accepted; all of these stopped the
  run.
- A command that fails in the middle of a pipe stops the run. The run went
  on with empty files and failed later with an unrelated error, or not at
  all. Commands are run with bash.

### Compatibility

- NumPy >= 2: the mean quality filter overflowed and, with the default
  `MEAN_QUAL_FILTER`, discarded every read of 9 nt or more, so new
  installations reported nothing.
- bedtools 2.26 and >= 2.29.1: precursor names did not match the
  annotation and the results were empty, without errors.
- Python >= 3.10: the launcher looked for the Python packages installed by
  `install_mnm2` in `lib/python3.1/site-packages`.
- Python 3.14: the read filter failed with `NameError`.
- Biopython: the deprecated `Bio.pairwise2` module is no longer imported.

### Output files

- `mirandmore_dbs/srna_elements/mature-table-with-new.txt`, the table of
  the small RNAs of all samples, replaces
  `samples/<sample>/tables/mature-table-with-new.txt`. Files that v0.2.3
  wrote and v0.3.0 does not are not removed when a project is run again.
- With `NOADAPTER = True` the too long reads are saved in
  `samples/<sample>/filtered_reads/<sample>_length_discarded_reads.fq.gz`.
- With `NON_MIRNAS = True` the sorted gene annotation is saved in
  `mirandmore_dbs/gene_annotation.sorted.gtf`.
- The read filter report says "2 or more bases had quality < ..." (it said
  "> 2", but reads with 2 such bases were discarded) and counts the empty
  or short reads. The "kept" lines of `filters_stats.txt` used the
  comparators of the "discarded" lines.

### Other fixes

- Precursors annotated without mature miRNAs stopped the run
  (`KeyError: 'chrom'`) when they had reads; they are skipped with a
  warning.
- Samples whose FASTQ files have the same name in different directories
  stopped the build when one sample name ends with the other (e.g. `S1` and
  `XS1`).
- `install_mnm2` reinstalled the R packages at every run.
- Python 3.12 and later printed `SyntaxWarning: invalid escape sequence`
  for several pipeline scripts. The strings are unchanged.

### Removed

- The serial code path of `process_algn.py` and `dump_exact_blob.py` (option
  `-L`/`--legacy`), which the pipeline never used and which was not maintained
  (in `process_algn.py` it failed as soon as it started), together with
  `lib/pipeline.py` and `lib/coroutines.py`, which only that path used.

### License

- `LICENSE` contains the full text of the GNU General Public License version
  3, which it lacked. The copyright and license notice (version 3 or any later
  version, as before) is in the "License" section of `README.md`.

### Tests

- `tests/run_tests.sh` runs unit tests and end-to-end runs of the pipeline
  on synthetic data with known read counts; see `tests/README.md`.

Changes before v0.3.0 are in the git history (tags v0.1 to v0.2.3).
