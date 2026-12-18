miR&moRe2
=========

A bioinformatics software pipeline to characterize microRNA and microRNA-offset RNAs from RNA-seq data

Installation
============

miR&moRe2 runs on Linux (x86-64). All its dependencies (Python 3, R, Perl, Java, Bowtie, ViennaRNA, miRDeep2, ...) are installed with [conda][conda_link] (or mamba/micromamba) from the conda-forge and bioconda channels. Nothing needs to be compiled.

From bioconda
-------------

Once the `mirandmore2` recipe is accepted on bioconda (until then, install from the git repository as below):

    conda create -n mnm2 -c conda-forge -c bioconda --strict-channel-priority mirandmore2
    conda activate mnm2
    mirandmore --version

From the git repository
-----------------------

Clone the repository and create the conda environment with the dependencies:

    git clone https://github.com/egaffo/mirandmore2.git
    cd mirandmore2
    conda env create -f environment.yml
    conda activate mnm2

Then run `/path/to/mirandmore2/mirandmore` (see below) with the `mnm2` environment active. To check the installation, run the regression tests (about a minute): `tests/run_tests.sh`.

`install_mnm2`, which downloaded and compiled the dependencies, is deprecated: it installs old tool versions that are not tested with this release, and will be removed.

Docker and Apptainer/Singularity
--------------------------------

A container image with miR&moRe2 and all its dependencies is on Docker Hub ([egaffo/mirandmore2](https://hub.docker.com/r/egaffo/mirandmore2)):

    docker pull egaffo/mirandmore2:v0.5.0
    apptainer build mirandmore2_v0.5.0.sif docker://egaffo/mirandmore2:v0.5.0    # or with Apptainer/Singularity

It can also be built from this repository. See [docker/README.md](docker/README.md) for how to run it with Docker or Apptainer/Singularity, and how to build it.

How to use
==========

Prepare your project directory and files by downloading:

  - [miRBase][mirbase_link] annotation in GFF3 format.
  - reference genome in FASTA

Specify the samples to analyze
------------------------------

A semicolon separated values file must be created to declare the sample names and the relative FASTQ read files. It must contain 2 columns named 'sample' and 'file'. An optional column 'condition' can be included. Write one row for each sample.  
Example 'meta.csv':

    sample;file;condition  
    MM_115;data/MM_115_small.fastq;A  
    MM_115_replica1;data/MM_115_smallx2.fastq;B  
    MM_115_replica2;data/MM_115_smallx2.fastq;B  

Specify and save project parameters
-----------------------------------

Write a 'vars.py' file, which must be located in the project directory (i.e. the directory in which you will run miR&moRe2). In it you have to declare parameters of non default values, as Python variables.
Example 'vars.py': 

    CPUS = '8'  
    GFF_FILE = 'path/to/mirbase_hsa.gff3'  
    GENOME = 'path/to/hg38.fa'  
    ADAPTER = 'TCGTATGCCGTCTTCTGCTTGT'  
    META = 'meta.csv'  
    
Run the analysis
----------------

In your project directory then you'll have two files:
    
    vars.py
    meta.csv

Enter your project directory and execute miR&moRe2 (`mirandmore` if installed from bioconda)

    cd myprj
    /path/to/mirandmore2/mirandmore

`mirandmore -h` lists the parameters and `mirandmore --version` prints the version.


Speed up your analysis
======================

Use a precompiled genome index
------------------------------

miR&moRe2 automatically builds the genome index for Bowtie when only the FASTA genome is given. Building the index will take hours, but you can skip this step by providing a previously built index: set the BOWTIE_GENOME_INDEX parameter in the vars.py file to the path and name of the index (the index files without their `.1.ebwt`, `.2.ebwt`, ... endings). For instance:

    BOWTIE_GENOME_INDEX = '/refs/indexes/GCA_000001405.15_GRCh38_no_alt_analysis_set'

The index must be in Bowtie 1 format (`.ebwt` files), as built by `bowtie-build` or by `mirandmore build-genome-index` (see below). Indexes in Bowtie 2 format (`.bt2` files), such as those now offered on the Bowtie website, are not supported.

N.B: set the reference genome parameter with the FASTA sequence used to build the genome index.      

Reuse the genome index and the miRNA annotation
-----------------------------------------------

Every project builds, in its own `mirandmore_dbs/`, the Bowtie genome index (hours for a human genome) and the miRNA annotation files (extended hairpins, their sequences, mature tables, RNAfold foldings, annotation objects and the Bowtie index of the extended hairpins; minutes). They depend on the reference data and a few parameters, not on the samples, so you can build them once in a folder of your choice and reuse them in many projects.

Two commands build the folders (run them in any directory; if it has a vars.py, its values are the defaults, and the command line wins):

    mirandmore build-genome-index OUT=/refs/hg38_index GENOME=/refs/hg38.fa
    mirandmore build-hairpins OUT=/refs/hg38_hairpins GENOME=/refs/hg38.fa GFF_FILE=/refs/hsa.gff3 EXTENDED_N=30

  - `build-genome-index` builds the Bowtie index of `GENOME` (a single `bowtie-build` process).
  - `build-hairpins` builds the miRNA annotation files from `GENOME` and `GFF_FILE`; it also accepts `EXTENDED_N`, `CHRM_PREFIX_TO_REMOVE` and `CPUS`.
  - `GENOME` (and, for `build-hairpins`, `GFF_FILE`) must be set, in vars.py or on the command line: the run defaults (`hg38.fa`, `hsa.gff3`) are not used.
  - On the command line only the command's own parameters are accepted (`mirandmore build-hairpins -h` lists them). In vars.py any run parameter is accepted and only the command's own are used.
  - `OUT` is relative to the current directory. Its full path (after adding the current directory) may contain only letters, digits and `. _ / + -`. It must be a separate folder: not the project folder, not the folder of `GENOME` or `GFF_FILE`, and not inside the `mirandmore_dbs/`, `samples/` or `results/` folder of a project (this one or another), which `mirandmore -c` deletes.
  - `OUT` must be a new or empty folder, or one made by the same command: a folder with other files (e.g. a downloaded index) is refused and left untouched.
  - Only one build at a time can run in an `OUT` (a build that writes in it locks the file `.mirandmore_build.lock`); a second one stops with an error. The lock belongs to the `mirandmore` (SCons) process: if you kill only that process, make sure that its `bowtie-build` or `RNAfold` processes are gone too before you run the command again.
  - The build commands do not take `-c` (delete the folder instead), `-i`, nor the SCons options that change the folder or the build script (`-C`, `-f`, `-u`, `-U`, `-D`, `-Y` and their long forms, also in a cluster of short options such as `-kC`: pass options separately). `-n` and `-q` write nothing in `OUT`.
  - A complete folder is "up to date" also if you cannot write in it (e.g. a folder shared by another user); a build that must write in a folder you cannot write stops with "OUT is not writable".

At the end each command prints the line to put in the vars.py of your projects:

    BOWTIE_GENOME_INDEX = '/refs/hg38_index/hg38'
    HAIRPINS_DIR = '/refs/hg38_hairpins'

Each folder has a manifest, `mirandmore_reference.json`, written when the build is complete. It records the miR&moRe2 version, the inputs (size and SHA-256 checksum: moving or copying the genome does not matter, editing it does), the parameters and the versions of the tools used. Running a build command again on the same folder prints "is up to date" and builds nothing; if files of the folder are missing, it rebuilds them (for the genome index, its four `.ebwt` files; a genome index is not rebuilt under a new name: if the genome was renamed, use a file with the old name or delete the folder). With different inputs, parameters or (for `build-hairpins`) bedtools or RNAfold versions it stops with an error and changes nothing: choose another `OUT` or delete the folder. While a build runs, the folder holds `mirandmore_reference.building.json` (what the manifest will record): an interrupted build resumes when you run the command again with the same inputs, parameters and tool versions, and is refused otherwise. A folder whose manifest was deleted, without that file, is refused: delete it and build again.

What a run checks:

  - `HAIRPINS_DIR` is refused, with an error naming both values, if the folder was built from a `GENOME` or `GFF_FILE` with different content, or with a different `EXTENDED_N`, `CHRM_PREFIX_TO_REMOVE`, bedtools version or RNAfold (ViennaRNA) version than the run's, if it is another kind of folder or format, or if it has no manifest (e.g. a failed build). A different miR&moRe2 version only prints a note.
  - `BOWTIE_GENOME_INDEX` keeps its meaning (the path and name of the index, as printed by `build-genome-index`). If the index folder has a genome index manifest for that index, the run checks that the genome has the same checksum; any other index (e.g. downloaded from the Bowtie website) is used without checks, as before. If the manifest of the index folder is unreadable, the run prints a warning and uses the index without checks.
  - `HAIRPINS_DIR` cannot be used with `PREDICT_NOVEL_PREMIRS = True`: the annotation then includes the novel precursors of the project and cannot be reused. The genome index can still be reused.
  - `mirandmore -c` never deletes files of these folders and skips the checks, so that a project can be cleaned after a tool update. A reference folder inside the project's `mirandmore_dbs/`, `samples/` or `results/` is refused, because `-c` deletes those.

Runs only read the folders: several users can share them if the files are readable. Results are the same as when the project builds everything itself.

Already adapter trimmed input reads
-----------------------------------

You can skip the adapter trimming step by setting the 

    NOADAPTER = True
    
in the vars.py file.  

Parallel tasks execution
------------------------

To speed up your analysis, you can tell miR&moRe2 to run multiple tasks in parallel by setting the '-j N\_JOBS' parameter when launching mirandmore. _N\_JOBS_ is the number of parallel jobs to execute.  Example:

    /path/to/mirandmore2/mirandmore -j 2
    
__Caveat:__ many tasks of miR&moRe2 use multiprocess computing. When setting the parallel task option you may have these tasks running at the same time and you'll have to balance the CPUS parameter and the -j option in order not to overload your machine. For instance, if you want each parallel task to use 8 cores, then you'll set CPUS = '8' in the vars.py file, and if you want 4 tasks to run in parallel you'll set '-j 4' when _calling mirandmore_. In this case you'll need 32 cores in your machine as it may happen that all 4 tasks using 8 cores each will run in parallel.

Output
==================

The 'results' directory will be generated after running miR&moRe2. In it you'll find:

  - _raw\_data.txt_ table with mature small RNA read count (rows) in each sample (columns)  
  - _raw_variants.txt_  table with small RNA isoform read count (rows) in each sample (columns), with sequence, position in the extended precursor and type of isoform
  - _mnm2\_sRNA.gff3_  genome annotation of the detected small RNAs
  - _mnm2\_sRNA.sequences_  sequences of the detected small RNAs in tabular format
  - _read\_quality_stats/depth.csv_  table with the input raw read amount and number of reads passing adapter and min length filter
  - _read\_quality_stats/filter\_reports.txt_  report of other read filters
  - _read\_quality_stats/samplename\_fastqc.html_  HTML file to inspect each sample input read quality as obtained with [FASTQC][fastqc_link]  
  - _mirandmore\_run.json_  the run-info file: the miR&moRe2 version, every parameter with its value and where it was set, and the versions of the tools the run used (see below)

### The run-info file

A run that builds the results writes `results/mirandmore_run.json`, for example:

```json
{
  "created": "2026-12-11",
  "format": 1,
  "kind": "run",
  "mirandmore_version": "0.4.0-3-geea6a83",
  "parameter_sources": {"ADAPTER": "vars.py", "CPUS": "command line", "MIN_COUNT": "default", "...": "..."},
  "parameters": {"ADAPTER": "TGGAATTCTCGGGTGCCAAGG", "CPUS": "4", "MIN_COUNT": "10", "...": "..."},
  "tools": {"R": "4.5.3", "RNAfold": "2.8.0", "bedtools": "2.31.1", "bowtie": "1.3.1", "cutadapt": "5.2", "samtools": "1.24"}
}
```

  - `parameters` lists every parameter of the "Parameters" section, as set (text, e.g. `"False"`; relative paths as written in `vars.py`; the default `CHRM_PREFIX_TO_REMOVE` is `"''"`).
  - `parameter_sources` tells where each value comes from: `"command line"` (e.g. `mirandmore CPUS=4`, which wins over vars.py), `"vars.py"` or `"default"`.
  - `tools` has the versions of bowtie, samtools, bedtools, RNAfold and R, of the trimmer (cutadapt, or fastx_clipper with `TRIMMER = 'fastxtoolkit'`; none with `NOADAPTER = True`) and of miRDeep2 with `PREDICT_NOVEL_PREMIRS = True`; `""` if a version cannot be read.

  - `mirandmore_version` is the release (e.g. `"0.4.0"`) for a release, or the `git describe` of the code for a git checkout or Docker image of an unreleased commit (e.g. `"0.4.0-3-geea6a83"`: 3 commits after v0.4.0; `-dirty` with uncommitted changes). `mirandmore --version` prints the same.

The file describes the run that built the current results: it is written, after the result files, by a run that rebuilds any of them, and only then. A run that rebuilds no result file, for example a rerun with another miR&moRe2 version or other tool versions whose results are up to date, leaves it as it is; if the file is missing, such a run does not write it and prints a note (the results come from an earlier run: `mirandmore -c` and then `mirandmore` rebuild them and write it). A run that stops with an error before rebuilding the results also leaves it as it is. `mirandmore -n` (dry run) and `mirandmore -h` do not write it; `mirandmore -c` deletes it with the results.

The R package [mnm2tools](https://github.com/egaffo/mnm2tools) reads a project's results into SummarizedExperiment objects and puts the run-info file in their `metadata()`. Install it with `BiocManager::install("egaffo/mnm2tools")`.

Parameters
================

Set the parameters in the vars.py file of the project (e.g. `CPUS = '8'`) or on the command line (e.g. `mirandmore CPUS=8`, which wins over vars.py). `mirandmore -h` lists them with their defaults. Boolean parameters (NOADAPTER, PREDICT_NOVEL_PREMIRS, NON_MIRNAS) accept True/False, 'True'/'False', 'yes'/'no' or 1/0. A name that is not a parameter (e.g. a misspelled one) stops the run with an error.

### Input and reference files

| Parameter | Default | Description |
|---|---|---|
| META | `meta.csv` | The metadata table file where you specify the project samples, conditions, etc. (see "Specify the samples to analyze") |
| GENOME | `hg38.fa` | Genome in FASTA |
| GFF_FILE | `hsa.gff3` | The miRNA annotation file in GFF3 (miRBase) |
| CHRM_PREFIX_TO_REMOVE | `''` | Pattern string to remove from annotation chromosomes. Needed if annotation and genome chromosome names differ (e.g. set 'chr' with Ensembl genomes). Set '' (or leave unset) if no changes needed |
| BOWTIE_GENOME_INDEX | (empty) | The path and name of an already computed Bowtie genome index, in Bowtie 1 format (`.ebwt` files). Setting this parameter will skip the (long) generation of the index |
| HAIRPINS_DIR | (empty) | A folder made by `mirandmore build-hairpins`, to use instead of building the miRNA annotation files in the project. Not with PREDICT_NOVEL_PREMIRS |
| EXTENDED_N | `30` | Number of positions for extended hairpins at each end |

### Resources

| Parameter | Default | Description |
|---|---|---|
| CPUS | `1` | The number of cores to be used by multithreaded tools (see "Parallel tasks execution") |

### Read trimming and filtering

| Parameter | Default | Description |
|---|---|---|
| ADAPTER | `truseq` | Read adapter to trim: the adapter sequence itself, or one of the names "classic" (TCGTATGCCGTCTTCTGCTTG), "truseq" (TGGAATTCTCGGGTGCCAAGG), "bmr" (TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACCAG) or "vigneault" (AACGGGCTAATATTTATCGGTGGC). Only reads bearing the adapter will be kept to search the small RNAs |
| NOADAPTER | `False` | Set True if adapters were already trimmed in input reads. This will skip the adapter trimming step |
| TRIMMER | `cutadapt` | The tool to use for trimming read adapter: cutadapt, or fastxtoolkit (FASTX-Toolkit, which must be installed separately: it is not a dependency of miR&moRe2) |
| CUTADAPT_EXTRA_PARAMS | (empty) | Additional parameters to be passed to Cutadapt. For instance use '-u 3' for SMARTer small RNA-seq libraries |
| QUALITY_ENCODING | `phred` | Quality encoding of the FASTQ files: `phred` (Phred+33, as in current Illumina files) or `solexa` (Phred+64, old Solexa/Illumina files) |
| MIN_LEN_FILTER | `15` | Minimum length allowed for reads (after adapter trimming, if any). Shorter and empty reads are discarded, also when NOADAPTER is set |
| MAX_LEN_FILTER | `30` | Maximum length allowed for reads |
| MEAN_QUAL_FILTER | `30` | Minimum mean Phred read quality (mean across all base qualities of the read) |

### Alignment and small RNA assignment

| Parameter | Default | Description |
|---|---|---|
| MULTIPLE_GENOMIC_HITS_THRESHOLD | `5` | Multiple genomic hits threshold |
| MIN_COUNT | `10` | Minimum number of unique reads |
| ALLOWED_OVERHANG | `3` | The number of bases allowed to overhang the small RNA coordinates, either at 3' and 5'. This parameter controls the isoform length assigned to each small RNA. For instance, if miR-xx-3p starts at base 10 and ends at base 30 on its precursor, reads aligned from base 7 and/or aligned up to base 33 will be accounted, by default, as miR-xx-3p isomiRs. Conversely, reads aligned before base 7 and/or after base 33 will not increase miR-xx-3p read count |
| MIN_MORNA_LEN | `18` | Minimum length for moRNAs (moRNAs of exactly this length are kept) |
| MORFILTER | `conservative` | Whether to account (permissive) or not (conservative) sequences that align also to miRNAs to estimate moRNA expression. Default is to account sequences aligned only to moRNAs to prevent miRNA sequences to increase moRNA read count |
| NEW_RNA_OBJECT_THRESHOLD | `4` | Reads aligned to a precursor are grouped into candidate small RNAs: a read that starts more than this many positions from the start of the current group, and ends more than this many positions after its end, starts a new group |
| SISTER_MATCHES_THRESHOLD | `14` | A small RNA not in the annotation is named as the sister miRNA (the other arm) of an annotated mature miRNA when at least this many of its positions pair with the mature miRNA in the RNAfold structure of the precursor |

### Novel precursor prediction

| Parameter | Default | Description |
|---|---|---|
| PREDICT_NOVEL_PREMIRS | `False` | Whether to enable novel precursor prediction with miRDeep2 |
| MRD_SCORE_THRESHOLD | `50` | Score threshold for miRDeep2 precursors |

### Reads not aligned to miRNA precursors (experimental)

| Parameter | Default | Description |
|---|---|---|
| NON_MIRNAS | `False` | (Experimental) Enable characterization of reads not aligned to miRNA precursors |
| GENE_ANNOTATION | (empty) | (Experimental) Gene annotation GTF file to characterize non-miRNA reads. Leave empty to only map length discarded reads |
| NM_BOWTIE_PARAMS | `-n 0 -l 26 -e 70 --best --strata -k 5 -m 5 --mm` | (Experimental) Parameters to be passed to Bowtie to align non-miRNA reads |

### Parameters with no effect

These are accepted (and listed by `mirandmore -h` and in the run-info file) but do not change the results: leave them unset.

| Parameter | Default | Why |
|---|---|---|
| SPECIES | `hsa` | Not used by the analysis (the species is given by GFF_FILE and GENOME) |
| PRECURSORS_FASTA | `hairpins.fa.gz` | Not used: the precursor sequences are extracted from GENOME with the GFF_FILE coordinates (with PREDICT_NOVEL_PREMIRS, the novel precursors are added) |
| ALLOWED_OVERHANG_MORNA | `3` | Not used |
| SISTER_OVERHANG_LEN | `3` | Not used in the sister miRNA decision (see SISTER_MATCHES_THRESHOLD) |
| EXACT, SHORTER_OR_LONGER, MIS_1, MIS_2, FIVE_PRIME, THREE_PRIME | `0`, `1`, `2`, `3`, `5`, `6` | Internal codes of the alignment types; the code uses its own fixed values |

Citation
========

If you use miR&moRe2, please cite:

Gaffo E, Bortolomeazzi M, Bisognin A, Di Battista P, Lovisa F, Mussolin L, Bortoluzzi S. MiR&moRe2: A Bioinformatics Tool to Characterize microRNAs and microRNA-Offset RNAs from Small RNA-Seq Data. *Int J Mol Sci* 2020; 21(5):1754. [doi:10.3390/ijms21051754](https://doi.org/10.3390/ijms21051754)

License
=======

Copyright (C) 2020, 2026  Enrico Gaffo

miR&moRe2 is free software: you can redistribute it and/or modify it under the
terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later
version.

miR&moRe2 is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with
miR&moRe2, in the [LICENSE](LICENSE) file. If not, see
<https://www.gnu.org/licenses/>.

Contact: Enrico Gaffo <enrico.gaffo@unipd.it>, <https://compgen.bio.unipd.it>

[conda_link]: https://docs.conda.io/
[mirbase_link]: https://mirbase.org/download/
[fastqc_link]: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
