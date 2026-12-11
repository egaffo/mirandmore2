# miR&moRe2 tests

```
tests/run_tests.sh                    # unit tests, then end-to-end tests
tests/run_tests.sh --unit             # unit tests only
tests/run_tests.sh default nomature   # unit tests and the given end-to-end cases
pytest tests/                         # unit tests only, with pytest
```

The unit tests need Python only (`test_filter_trimmed` also needs HTSeq and
`test_run_parameters` SCons: they are skipped without them). The end-to-end tests run the whole pipeline through
the `mirandmore` launcher, so they need all the dependencies (the conda
environment, see the main README); `run_tests.sh` first checks that the tools, HTSeq,
Biopython and the R packages are available. The 13 end-to-end cases take a few minutes.

Each end-to-end case builds a project in a new temporary directory, deleted
when every test passes. Set `MNM_TEST_DIR` to build them elsewhere (never
deleted) or `KEEP=1` to keep the temporary directory. `run_tests.sh` exits
with status 0 if every test passed, 1 if any failed, 2 if requirements are
missing.

## Unit tests (`test_units.py`)

Small RNA assignment in a precursor (`lib/rna.py`), on a synthetic 140-nt
extended precursor with given read packs:

- loop and sister miRNA of precursors with a single known mature, on either
  arm, also without reads on the sister arm
- a read pack that cannot be assigned does not drop the other packs, and the
  assignment errors are returned, not raised
- `MIN_MORNA_LEN` is the minimum moRNA length (an 18-nt moRNA is kept with
  the default 18)
- precursors without known matures do not stop the assignment
- names of new sister miRNAs (`hsa-`, `rno-`, `dre-`, `let-`, `putative_new`)

Utilities (`src/utils`):

- `pre_summary_to_mature_table.py` merges the small RNAs of all samples into
  one table, using the coordinates supported by more reads
- `parse_mrd_to_gff.py` places the mature of minus-strand novel precursors
  correctly
- `gff2maturetable.py -r` reports every locus of paralogous miRNAs
- `filter_trimmed.py` read filters: mean quality (no integer overflow with
  NumPy >= 2), empty and short reads, long reads, parallel jobs

Packaging:

- `environment.yml` and the conda recipe (`conda/recipe/meta.yaml`) list the
  same dependencies, and the recipe has the version in `VERSION` (skipped in
  an installed package, which has neither file)

Reference folders (`lib/reference.py`, `lib/parameters.py`, `src/sconstructs/main.py`):

- the manifest (`mirandmore_reference.json`): written and read back, differences in checksums, parameters and tools are reported, damaged manifests are refused, tool version parsing, the note for another miR&moRe2 version
- the run parameters (`HAIRPINS_DIR` follows `BOWTIE_GENOME_INDEX`), the files a hairpins folder provides to a run, and the detection of a folder inside a project folder that `mirandmore -c` deletes (`mirandmore_dbs/`, `samples/`, `results/`), also under another name of it (as on case-insensitive file systems), and inside such a folder of another project
- the helpers shared by `main.py` and `build_reference.py` (vars.py check, `set -o pipefail`, version), which load without SCons; the build stamp, the files of a genome index folder, and the lock that allows one build per folder, and the check that no build started while a folder was found up to date

Run-info file (`results/mirandmore_run.json`, `lib/parameters.py`):

- where each parameter comes from (command line over `vars.py` over the
  default), the values of every run parameter as `main.py` records them
  (with SCons), the keys and values of the file, the tools a run uses, and
  the versions read from the output of each tool (empty if not installed);
  the reported miR&moRe2 version: the release, or the `git describe` of an
  unreleased commit (from git, or from the `GIT_DESCRIBE` file of an image)

There are 34 unit tests.

## End-to-end tests

`make_synthetic.py` builds a small project: a genome of two random 60-kb
chromosomes with designed hairpins, a miRBase-like GFF3 annotation, two
samples of reads with the 3' adapter, `meta.csv` and `vars.py`, and
`truth.tsv` with the inserted small RNAs. `check_results.py` compares
`results/raw_data.txt` with the designed read counts (the same in both
samples) and reports any missing, wrong or unexpected small RNA:

| precursor | annotation | expected small RNAs (reads per sample) |
|---|---|---|
| hsa-mir-A | 5p and 3p matures | miR-A-5p 200, miR-A-3p 100, loop-A 25, moR-A-3p 30 |
| hsa-mir-B | 5p mature only | miR-B-5p 150, miR-B-3p 30, loop-B 40, moR-B-3p 25 |
| hsa-mir-C | 3p mature only | miR-C-3p 120, miR-C-5p 30, loop-C 30, moR-C-5p 20 |
| hsa-mir-D-1, hsa-mir-D-2 | identical paralogs, same mature | miR-D-5p 60 |
| hsa-mir-E | minus strand, 5p and 3p matures | miR-E-5p 80, miR-E-3p 50, moR-E-5p 15 |

The reads of moR-A-3p are 20 nt long in the first sample and 18 nt long in
the second one: both samples must report them as the same small RNA.

| case | what it checks |
|---|---|
| `default` | the counts above; the run-info file (`results/mirandmore_run.json`): parameters from `vars.py` and defaults, tool versions; untouched by `-n` and by a rerun that rebuilds nothing (`MIN_COUNT=10` on the command line); not written (with a note) when missing and nothing is rebuilt; rewritten when the results are rebuilt (`MIN_COUNT=100000`) |
| `common_srna_table` | with `MIN_MORNA_LEN = 19`, moR-A-3p is found in the first sample only: the second sample must be quantified on it too |
| `novel_colliding` | novel precursor prediction with miRDeep2 (`PREDICT_NOVEL_PREMIRS = True`): an unannotated minus-strand hairpin must be reported with the mature on its 5p arm (chr2:40053-40074) and the sister miRNA. The sample names end with the same characters (`ctrl_rep1`, `trt_rep1`): the collapsed read names given to miRDeep2 must differ between samples. The run-info file has the miRDeep2 version |
| `noadapter_nonmirnas` | reads without adapter (`NOADAPTER = True`), including too long, too short and empty reads, and the non-miRNA gene counts (`NON_MIRNAS = True`) with a GTF not sorted by chromosome that has an exon in two transcripts; no trimmer in the run-info file |
| `nomature` | a precursor annotated without mature miRNAs, with reads |
| `same_fastq_names` | samples `S1` and `XS1` with FASTQ files of the same name in different directories: the FastQC reports must be collected for their own sample |
| `no_assigned_reads` | no small RNA passes `MIN_COUNT`: the pipeline ends without errors, with empty result tables listing both samples |
| `failing_tool` | every read is filtered out, so bowtie fails: the pipeline must stop with an error, without a run-info file |
| `unknown_parameter` | a misspelled parameter in `vars.py` stops the pipeline |
| `reference_build` | `build-genome-index` and `build-hairpins`: folders, manifests and the `vars.py` lines printed; a rerun is "up to date" and rebuilds nothing; other parameters, run parameters on the command line, an unsafe or missing `OUT`, an `OUT` inside `mirandmore_dbs/` or another project's `results/`, a non-empty folder not made by mirandmore, a folder without manifest and stamp, an unfinished build of other inputs, a locked folder (one build at a time), `-c`, `-i`, SCons options that move the build (`-C`, `-f`, `-u`, `-D`, `-Y` ..., also clustered as `-kC`; `-kj2` works), the repair of an index whose genome was renamed, a build that must write in a read-only folder, the subcommand after an option and an unset `GENOME` are refused; a read-only or locked complete folder is up to date; `-q` changes nothing; a missing `bwt.log` does not rebuild the index; `-h` shows no run defaults for the inputs; an unfinished build resumes; a build after a dry run runs; missing files are rebuilt and a run accepts the folder |
| `reference_reuse` | a run with `BOWTIE_GENOME_INDEX` and `HAIRPINS_DIR` (relative paths) builds nothing in the project and gives the same result tables as a run that builds everything; `mirandmore -c` leaves the folders intact |
| `reference_refused` | a run refuses a hairpins folder of another `EXTENDED_N`, GFF, RNAfold version, kind, or without manifest, one inside `mirandmore_dbs/`, `PREDICT_NOVEL_PREMIRS = True` with `HAIRPINS_DIR`, and a genome index of another genome or format; nothing is built by a refused run |
| `reference_chrm_prefix` | `CHRM_PREFIX_TO_REMOVE` with a hairpins folder (inside the project): same counts, folder intact after `-c` |

To inspect a case by hand:

```
python tests/make_synthetic.py /tmp/synth --novel --vars "PREDICT_NOVEL_PREMIRS = True"
cd /tmp/synth && /path/to/mirandmore2/mirandmore
python /path/to/mirandmore2/tests/check_results.py /tmp/synth --novel
```

`python tests/make_synthetic.py -h` lists the options.
