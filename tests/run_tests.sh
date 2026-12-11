#!/bin/bash
## Regression tests of miR&moRe2: the unit tests, then end-to-end runs of
## the pipeline on small synthetic projects with known read counts.
##
## usage: tests/run_tests.sh [--unit] [CASE ...]
##
##   --unit   only the unit tests (they need Python only)
##   CASE     run only these end-to-end cases (default: all, see below)
##
## The end-to-end cases need all the dependencies (the conda environment,
## see README.md).
## Environment:
##   MNM_TEST_DIR  where to build the test projects (default: a new
##                 temporary directory, deleted if every test passes)
##   KEEP=1        do not delete the test projects
## Exit status: 0 if every test passed, 1 if any failed, 2 if requirements
## are missing.

set -u
TESTS_DIR=$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")
MIRANDMORE_HOME=$(dirname "$TESTS_DIR")

CASES="default common_srna_table novel_colliding noadapter_nonmirnas nomature same_fastq_names no_assigned_reads failing_tool unknown_parameter reference_build reference_reuse reference_refused reference_chrm_prefix"

UNIT_ONLY=0
SELECTED=""
for arg in "$@"; do
    case "$arg" in
        --unit) UNIT_ONLY=1 ;;
        -h|--help) sed -n '2,/^$/s/^## \{0,1\}//p' "${BASH_SOURCE[0]}"
                   echo "End-to-end cases: $CASES"; exit 0 ;;
        *) if [[ " $CASES " == *" $arg "* ]]; then SELECTED="$SELECTED $arg"
           else echo "Unknown test case: $arg (cases: $CASES)" >&2; exit 2; fi ;;
    esac
done
SELECTED=${SELECTED:-$CASES}

PYTHON_VERSION=$(python -c 'import sys; print("%d.%d" % sys.version_info[:2])') ||
    { echo "python not found" >&2; exit 2; }
## run a command in the environment the mirandmore launcher sets (the
## pipeline runs get it from the launcher itself, which is tested too)
launcher_env() {
    local path=$MIRANDMORE_HOME/src/utils:$PATH
    local pythonpath=$MIRANDMORE_HOME/lib${PYTHONPATH:+:$PYTHONPATH}
    local r_libs=${R_LIBS:-}
    [ -d "$MIRANDMORE_HOME/bin" ] && path=$path:$MIRANDMORE_HOME/bin
    [ -d "$MIRANDMORE_HOME/lib/python$PYTHON_VERSION/site-packages" ] &&
        pythonpath=$pythonpath:$MIRANDMORE_HOME/lib/python$PYTHON_VERSION/site-packages
    [ -d "$MIRANDMORE_HOME/tools/R_libs" ] && r_libs=${r_libs:+$r_libs:}$MIRANDMORE_HOME/tools/R_libs
    ( [ -n "$r_libs" ] && export R_LIBS=$r_libs
      PYTHONPATH=$pythonpath PATH=$path "$@" )
}

FAILED=0
report() {  ## report PASS|FAIL NAME DETAILS
    local indent='                             '
    printf '%-5s %-22s %s\n' "$1" "$2" "${3//$'\n'/$'\n'$indent}"
    [ "$1" == "FAIL" ] && FAILED=$((FAILED + 1))
    return 0
}

echo "## unit tests (Python $PYTHON_VERSION)"
launcher_env python "$TESTS_DIR/test_units.py" || FAILED=$((FAILED + 1))
[ $UNIT_ONLY == 1 ] && exit $((FAILED > 0))

## ---------- end-to-end ----------

missing=$(launcher_env bash -c 'for tool; do command -v "$tool" > /dev/null || printf " %s" "$tool"; done' _ \
              scons Rscript perl bowtie bowtie-build samtools bedtools RNAfold cutadapt fastqc \
              miRDeep2_core_algorithm.pl parse_mappings.pl \
              excise_precursors_iterative_final.pl convert_bowtie_output.pl)
launcher_env python -c 'import HTSeq' 2> /dev/null || missing="$missing HTSeq(Python)"
launcher_env python -c 'import Bio' 2> /dev/null || missing="$missing Biopython(Python)"
launcher_env Rscript -e 'for (p in c("data.table", "getopt", "optparse"))
                             if (!requireNamespace(p, quietly = TRUE)) quit(status = 1)' \
    > /dev/null 2>&1 || missing="$missing R-packages(data.table,getopt,optparse)"
if [ -n "$missing" ]; then
    echo "Cannot run the end-to-end tests, missing:$missing" >&2
    echo "Create the conda environment (see README.md), or run only the unit tests with --unit" >&2
    exit 2
fi

WORK=${MNM_TEST_DIR:-$(mktemp -d "${TMPDIR:-/tmp}/mnm2_tests.XXXXXX")}
mkdir -p "$WORK" || exit 2
echo "## end-to-end tests (in $WORK)"

synth() { python "$TESTS_DIR/make_synthetic.py" "$@"; }
## run the pipeline in a project, with an optional SCons argument (e.g. -n)
run_pipeline() { (cd "$1" && "$MIRANDMORE_HOME/mirandmore" ${2:-} > run.log 2>&1); }
pipeline_failed() { echo "the pipeline failed, see $1/run.log"; return 1; }
## compare the results of $P with the designed read counts: print the
## summary if they match, every difference otherwise
check() {
    python "$TESTS_DIR/check_results.py" "$P" "$@" > "$P/check.txt"
    local status=$?
    if [ $status == 0 ]; then tail -n 1 "$P/check.txt"; else cat "$P/check.txt"; fi
    return $status
}

## check results/mirandmore_run.json of $P (the run-info file): the
## version, every run parameter with a source, and the CHECKS (Python
## expressions on the parsed file `r`) true; prints the failures
check_run_info() {
    launcher_env python - "$P/results/mirandmore_run.json" "$MIRANDMORE_HOME" "$@" <<'PYEOF'
import json, sys, parameters
from SCons.Variables import Variables
path, home, checks = sys.argv[1], sys.argv[2], sys.argv[3:]
try:
    r = json.load(open(path))
except (OSError, ValueError) as e:
    sys.exit('cannot read %s: %s' % (path, e))
v = Variables(None)
parameters.add_run_parameters(v)
checks = ["r['format'] == 1", "r['kind'] == 'run'",
          "r['mirandmore_version'] == %r" % parameters.read_version(home),
          "set(r['parameters']) == set(r['parameter_sources']) == %r" % set(v.keys()),
          "set(r['parameter_sources'].values()) <= {'vars.py', 'command line', 'default'}",
          "all(r['tools'][t] for t in ('bowtie', 'samtools', 'bedtools', 'RNAfold', 'R'))"] + checks
failed = []
for check in checks:
    try:
        ok = eval(check)
    except Exception as e:
        ok = False
    if not ok:
        failed.append(check)
if failed:
    sys.exit('results/mirandmore_run.json: not ' + '; not '.join(failed))
PYEOF
}

## Each case builds a project in $P, runs the pipeline and prints what it
## found; it returns 0 if the outcome is the expected one.

case_default() {
    ## 2 samples; precursors with one or two annotated matures, paralogs,
    ## minus strand; a 3' moR sequenced 2 nt shorter in one sample
    synth "$P" || return
    run_pipeline "$P" || pipeline_failed "$P" || return
    local summary
    summary=$(check) || { echo "$summary"; return 1; }
    ## the run-info file: parameters from vars.py and defaults
    check_run_info "r['parameters']['CPUS'] == '2'" "r['parameter_sources']['CPUS'] == 'vars.py'" \
                   "r['parameters']['MIN_COUNT'] == '10'" "r['parameter_sources']['MIN_COUNT'] == 'default'" \
                   "r['parameters']['CHRM_PREFIX_TO_REMOVE'] == \"''\"" \
                   "r['tools']['cutadapt'] != ''" "'miRDeep2' not in r['tools']" || return
    ## untouched by a dry run and by a run that rebuilds nothing (here with
    ## a parameter on the command line, at its default value)
    cp "$P/results/mirandmore_run.json" "$P/run_info.copy"
    run_pipeline "$P" "-n MIN_COUNT=10" || pipeline_failed "$P" || return
    cmp -s "$P/results/mirandmore_run.json" "$P/run_info.copy" ||
        { echo "mirandmore -n rewrote results/mirandmore_run.json"; return 1; }
    run_pipeline "$P" "MIN_COUNT=10" || pipeline_failed "$P" || return
    grep -q 'is up to date' "$P/run.log" || { echo "the rerun was not up to date, see $P/run.log"; return 1; }
    cmp -s "$P/results/mirandmore_run.json" "$P/run_info.copy" ||
        { echo "a run that rebuilt nothing rewrote results/mirandmore_run.json"; return 1; }
    ## missing, and the results up to date: not written, with a note
    rm "$P/results/mirandmore_run.json"
    run_pipeline "$P" || pipeline_failed "$P" || return
    [ ! -e "$P/results/mirandmore_run.json" ] && grep -q '^NOTE: results/mirandmore_run.json not written' "$P/run.log" ||
        { echo "results/mirandmore_run.json written for up-to-date results, see $P/run.log"; return 1; }
    ## results rebuilt (another MIN_COUNT): written, with the new value
    run_pipeline "$P" "MIN_COUNT=100000" || pipeline_failed "$P" || return
    check_run_info "r['parameters']['MIN_COUNT'] == '100000'" \
                   "r['parameter_sources']['MIN_COUNT'] == 'command line'" \
                   "r['parameter_sources']['CPUS'] == 'vars.py'" || return
    echo "$summary; results/mirandmore_run.json as expected"
}

case_common_srna_table() {
    ## with MIN_MORNA_LEN = 19 the 3' moR of hsa-mir-A is found only in the
    ## first sample (18-nt reads in the second one): every sample must still
    ## be quantified on the small RNAs found in any sample
    synth "$P" --vars "MIN_MORNA_LEN = 19" || return
    run_pipeline "$P" || pipeline_failed "$P" || return
    check
}

case_novel_colliding() {
    ## novel precursor prediction with miRDeep2, with sample names that
    ## end with the same characters
    synth "$P" --novel --names ctrl_rep1,trt_rep1 \
          --vars "PREDICT_NOVEL_PREMIRS = True" || return
    run_pipeline "$P" || pipeline_failed "$P" || return
    check --novel --samples ctrl_rep1,trt_rep1 || return
    ## miRDeep2 pools the collapsed reads of all samples and keys them by
    ## name: no read name may be used in more than one sample
    local sample collapsed shared
    for sample in ctrl_rep1 trt_rep1; do
        collapsed=$P/samples/$sample/genomic_alignments/${sample}_uniques.fa
        [ -s "$collapsed" ] || { echo "missing $collapsed"; return 1; }
    done
    shared=$(grep -h '^>' "$P"/samples/*/genomic_alignments/*_uniques.fa | sort | uniq -d | head -n 3)
    [ -z "$shared" ] || { echo "collapsed read names used in both samples:" $shared; return 1; }
    ## the novel mature is on the 5p arm of a minus-strand precursor
    awk -F '\t' '$3 == "miRNA" && $4 == 40053 && $5 == 40074 && $7 == "-" &&
                 $9 ~ /Name=putative_new-miR-chr2_[0-9]+-5p;/ {found = 1}
                 END {exit !found}' "$P/results/mnm2_sRNA.gff3" ||
        { echo "novel mature not at chr2:40053-40074(-) in results/mnm2_sRNA.gff3"; return 1; }
    check_run_info "r['parameters']['PREDICT_NOVEL_PREMIRS'] == 'True'" "r['tools']['miRDeep2'] != ''"
}

case_noadapter_nonmirnas() {
    ## NOADAPTER = True with too long, too short and empty reads, and the
    ## non-miRNA gene counts with a GTF not sorted by chromosome that has an
    ## exon in two transcripts
    synth "$P" --trimmed --novel --gtf \
          --vars "NOADAPTER = True;NON_MIRNAS = True;GENE_ANNOTATION = 'genes.gtf'" || return
    run_pipeline "$P" || pipeline_failed "$P" || return
    local summary
    summary=$(check) || { echo "$summary"; return 1; }
    local filter_report=$P/samples/sampleA/filtered_reads/sampleA_raw_filter_report.txt
    grep -q '^5 reads were > 30 nt long' "$filter_report" &&
    grep -q '^4 reads discarded because empty or < 15 nt long' "$filter_report" ||
        { echo "unexpected $filter_report"; return 1; }
    ## without novel precursor prediction the 360 reads of the hairpin in
    ## gene NOV1 are non-miRNA reads. Alignments are counted, and the 300
    ## reads of its 5p arm also align (reversed) to its 3p arm: 2 x 300 + 60
    awk -F ',' '$1 == "\"NOV1\"" {n++; if ($7 != 660 || $8 != 660) bad = 1}
                END {exit !(n == 1 && !bad)}' "$P/results/non_mirna_gene_counts.csv" ||
        { echo "NOV1 not counted 660 times per sample in results/non_mirna_gene_counts.csv"; return 1; }
    ## no adapter trimming: no trimmer in the run-info file
    check_run_info "r['parameters']['NOADAPTER'] == 'True'" "'cutadapt' not in r['tools']" || return
    echo "$summary; filter report and NOV1 gene counts as expected"
}

case_nomature() {
    ## a precursor annotated without mature miRNAs, with reads
    synth "$P" --nomature || return
    run_pipeline "$P" || pipeline_failed "$P" || return
    check
}

case_same_fastq_names() {
    ## samples S1 and XS1 (a sample name inside the other) with FASTQ files
    ## of the same name in different directories: each FastQC report must
    ## be collected for its own sample
    synth "$P" --names S1,XS1 --same-file-names || return
    run_pipeline "$P" || pipeline_failed "$P" || return
    local summary sample
    summary=$(check --samples S1,XS1) || { echo "$summary"; return 1; }
    for sample in S1 XS1; do
        [ -s "$P/results/read_quality_stats/${sample}_reads_fastqc.html" ] ||
            { echo "missing results/read_quality_stats/${sample}_reads_fastqc.html"; return 1; }
    done
    echo "$summary; FastQC reports collected"
}

case_no_assigned_reads() {
    ## no small RNA reaches MIN_COUNT: the pipeline must end without errors,
    ## with empty result tables that list every sample
    synth "$P" --vars "MIN_COUNT = 100000" || return
    run_pipeline "$P" || pipeline_failed "$P" || return
    local raw_data=$P/results/raw_data.txt
    [ "$(cat "$raw_data")" == "$(printf 'name\tsampleA\tsampleB')" ] ||
        { echo "unexpected $raw_data"; return 1; }
    echo "empty result tables with both samples"
}

case_failing_tool() {
    ## MIN_LEN_FILTER = 40 discards every read, so bowtie fails on empty read
    ## files: the error in the middle of a pipe must stop the pipeline
    synth "$P" --vars "MIN_LEN_FILTER = 40" || return
    run_pipeline "$P" && { echo "the pipeline did not stop with an error"; return 1; }
    grep -q 'scons: \*\*\* .*hairpin_alignments.* Error' "$P/run.log" ||
        { echo "the pipeline failed, but not on the alignments, see $P/run.log"; return 1; }
    ## no results were built: no run-info file
    [ ! -e "$P/results/mirandmore_run.json" ] || { echo "results/mirandmore_run.json written by a failed run"; return 1; }
    echo "stopped with an error, as expected; no run-info file"
}

case_unknown_parameter() {
    ## a misspelled parameter in vars.py (NO_ADAPTER instead of NOADAPTER)
    ## must stop the pipeline before any command runs (dry run)
    synth "$P" --vars "NO_ADAPTER = True" || return
    run_pipeline "$P" -n && { echo "the misspelled parameter was not detected"; return 1; }
    grep -m 1 'unknown parameter' "$P/run.log" ||
        { echo "the pipeline failed for another reason, see $P/run.log"; return 1; }
}

case_reference_build() {
    ## the reference folders, built from inside the project with relative
    ## paths: build, rerun (no-op), refusals, interrupted build, missing
    ## files, one build at a time
    synth "$P" || return
    local mnm=$MIRANDMORE_HOME/mirandmore out
    local blob=refs/hp/annotation_files/extended_annotation/hairpin.species.annotations.blob
    out=$(cd "$P" && "$mnm" build-hairpins OUT=refs/hp 2>&1) ||
        { echo "build-hairpins failed:"; echo "$out" | tail -n 20; return 1; }
    grep -q '"kind": "hairpins"' "$P/refs/hp/mirandmore_reference.json" ||
        { echo "no hairpins manifest in refs/hp"; return 1; }
    [ "$(echo "$out" | tail -n 1)" == "HAIRPINS_DIR = '$P/refs/hp'" ] ||
        { echo "build-hairpins did not end with the HAIRPINS_DIR line:"; echo "$out" | tail -n 3; return 1; }
    [ -s "$P/$blob" ] || { echo "missing $blob"; return 1; }
    ## the files a run uses (reference.HAIRPIN_FOLDER_FILES) are all the
    ## files of the folder, except the manifest, the SCons state, the
    ## chromosome lengths extend_hairpins.py uses and the extended hairpin
    ## FASTA symlink that bowtie_index.py puts next to the index
    local listed found
    listed=$(launcher_env python -c 'import reference; print("\n".join(reference.HAIRPIN_FOLDER_FILES))' | sort)
    found=$(cd "$P/refs/hp" && find . \( -type f -o -type l \) | sed 's#^\./##' |
            grep -vxF -e mirandmore_reference.json -e .sconsign.dblite \
                      -e annotation_files/extended_annotation/chrlen.genome -e .mirandmore_build.lock \
                      -e bwt_ext_hairpins_index/hairpin.extended.fa | sort)
    [ "$found" == "$listed" ] ||
        { echo "refs/hp files differ from reference.HAIRPIN_FOLDER_FILES:"; diff <(echo "$listed") <(echo "$found"); return 1; }
    out=$(cd "$P" && "$mnm" build-genome-index OUT=refs/g 2>&1) ||
        { echo "build-genome-index failed:"; echo "$out" | tail -n 20; return 1; }
    [ -s "$P/refs/g/genome.1.ebwt" ] || { echo "missing refs/g/genome.1.ebwt"; return 1; }
    grep -qxF "BOWTIE_GENOME_INDEX = '$P/refs/g/genome'" <<< "$out" ||
        { echo "build-genome-index did not print the BOWTIE_GENOME_INDEX line"; return 1; }
    grep -q '"kind": "genome_index"' "$P/refs/g/mirandmore_reference.json" &&
    grep -q '"index": "genome"' "$P/refs/g/mirandmore_reference.json" ||
        { echo "unexpected refs/g/mirandmore_reference.json"; return 1; }
    out=$(cd "$P" && "$mnm" build-genome-index OUT=refs/g 2>&1) ||
        { echo "rerun of build-genome-index failed:"; echo "$out" | tail -n 20; return 1; }
    grep -q 'is up to date' <<< "$out" &&
    grep -qxF "BOWTIE_GENOME_INDEX = '$P/refs/g/genome'" <<< "$out" ||
        { echo "rerun of build-genome-index not up to date:"; echo "$out" | tail -n 5; return 1; }
    ## rerun: up to date, nothing rebuilt
    local mtime
    touch -d '2 minutes ago' "$P/$blob"; mtime=$(stat -c %Y "$P/$blob")
    out=$(cd "$P" && "$mnm" build-hairpins OUT=refs/hp 2>&1) ||
        { echo "rerun of build-hairpins failed:"; echo "$out" | tail -n 20; return 1; }
    grep -q 'is up to date' <<< "$out" || { echo "rerun not up to date:"; echo "$out" | tail -n 5; return 1; }
    [ "$(stat -c %Y "$P/$blob")" == "$mtime" ] || { echo "rerun rebuilt $blob"; return 1; }
    ## other parameters: refused, manifest unchanged
    cp "$P/refs/hp/mirandmore_reference.json" "$P/manifest.copy"
    out=$(cd "$P" && "$mnm" build-hairpins OUT=refs/hp EXTENDED_N=25 2>&1) &&
        { echo "build-hairpins with EXTENDED_N=25 into refs/hp did not fail"; return 1; }
    grep -qF "EXTENDED_N: folder '30', run '25'" <<< "$out" ||
        { echo "no EXTENDED_N difference reported:"; echo "$out" | tail -n 5; return 1; }
    cmp -s "$P/manifest.copy" "$P/refs/hp/mirandmore_reference.json" ||
        { echo "the refused build changed the manifest"; return 1; }
    ## run parameters are not taken on the command line
    out=$(cd "$P" && "$mnm" build-hairpins OUT=refs/x META=meta.csv 2>&1) &&
        { echo "build-hairpins took META"; return 1; }
    grep -qF 'does not take parameter(s): META' <<< "$out" ||
        { echo "META not refused:"; echo "$out" | tail -n 5; return 1; }
    [ ! -e "$P/refs/x" ] || { echo "the refused build left refs/x"; return 1; }
    ## OUT with a space
    out=$(cd "$P" && "$mnm" build-hairpins 'OUT=refs/a b' 2>&1) &&
        { echo "build-hairpins took an OUT with a space"; return 1; }
    grep -qF 'must not contain spaces' <<< "$out" ||
        { echo "OUT with a space not refused:"; echo "$out" | tail -n 5; return 1; }
    [ ! -e "$P/refs/a b" ] || { echo "refs/a b was created"; return 1; }
    ## OUT with a shell-special character
    out=$(cd "$P" && "$mnm" build-hairpins 'OUT=refs/o;q' 2>&1) &&
        { echo "build-hairpins took an OUT with a ';'"; return 1; }
    grep -qF 'OUT must contain only letters, digits and . _ / + -' <<< "$out" ||
        { echo "OUT with a ';' not refused:"; echo "$out" | tail -n 5; return 1; }
    [ ! -e "$P/refs/o;q" ] && [ ! -e "$P/refs/o" ] || { echo "refs/o;q or refs/o was created"; return 1; }
    ## no OUT; OUT the project folder (also the folder of GENOME)
    out=$(cd "$P" && "$mnm" build-hairpins 2>&1) && { echo "build-hairpins ran without OUT"; return 1; }
    grep -qF 'OUT=DIR is required' <<< "$out" || { echo "missing OUT not refused:"; echo "$out" | tail -n 5; return 1; }
    out=$(cd "$P" && "$mnm" build-genome-index OUT=. 2>&1) && { echo "build-genome-index took OUT=."; return 1; }
    grep -qF 'OUT must be a separate folder' <<< "$out" ||
        { echo "OUT=. not refused:"; echo "$out" | tail -n 5; return 1; }
    [ ! -e "$P/.sconsign.dblite" ] || { echo "OUT=. left .sconsign.dblite in the project"; return 1; }
    ## GENOME neither in vars.py (none in refs/) nor on the command line
    out=$(cd "$P/refs" && "$mnm" build-genome-index OUT=x 2>&1) && { echo "build-genome-index ran without GENOME"; return 1; }
    grep -qF 'ERROR: GENOME is not set (in vars.py or GENOME=...)' <<< "$out" ||
        { echo "unset GENOME not reported:"; echo "$out" | tail -n 5; return 1; }
    [ ! -e "$P/refs/x" ] || { echo "the refused build left refs/x"; return 1; }
    ## -h: GENOME and GFF_FILE without the run defaults
    out=$(cd "$P/refs" && "$mnm" build-hairpins -h 2>&1) || { echo "build-hairpins -h failed:"; echo "$out" | tail -n 5; return 1; }
    grep -qF 'GENOME: genome in fasta (required: set in vars.py or on the command line)' <<< "$out" &&
    ! grep -qE 'hg38.fa|hsa.gff3' <<< "$out" || { echo "build-hairpins -h shows the run defaults:"; echo "$out"; return 1; }
    ## the subcommand after an option
    out=$(cd "$P" && "$mnm" -Q build-hairpins OUT=refs/x 2>&1) && { echo "mirandmore -Q build-hairpins ran"; return 1; }
    grep -qxF 'ERROR: put the subcommand first: mirandmore build-hairpins [options]' <<< "$out" ||
        { echo "subcommand after an option not refused:"; echo "$out" | tail -n 5; return 1; }
    [ ! -e "$P/refs/x" ] || { echo "the refused build left refs/x"; return 1; }
    ## OUT inside a folder that mirandmore -c deletes, in this project or
    ## in another one
    out=$(cd "$P" && "$mnm" build-hairpins OUT=mirandmore_dbs/hp 2>&1) &&
        { echo "build-hairpins took OUT=mirandmore_dbs/hp"; return 1; }
    grep -qF "ERROR: OUT $P/mirandmore_dbs/hp is inside mirandmore_dbs, which mirandmore -c deletes" <<< "$out" ||
        { echo "OUT=mirandmore_dbs/hp not refused:"; echo "$out" | tail -n 5; return 1; }
    [ ! -e "$P/mirandmore_dbs" ] || { echo "the refused build left mirandmore_dbs"; return 1; }
    synth "$P.other" || return
    mkdir "$P.other/results"
    out=$(cd "$P" && "$mnm" build-genome-index OUT="$P.other/results/g" 2>&1) &&
        { echo "build-genome-index took OUT in the results of another project"; return 1; }
    grep -qF "ERROR: OUT $P.other/results/g is inside $P.other/results, which mirandmore -c deletes" <<< "$out" ||
        { echo "OUT in another project's results not refused:"; echo "$out" | tail -n 5; return 1; }
    [ -z "$(ls -A "$P.other/results")" ] || { echo "the refused build wrote in $P.other/results"; return 1; }
    ## a folder that was not made by mirandmore (e.g. a downloaded index):
    ## refused and untouched
    local before
    mkdir "$P/refs/dl"; cp "$P/genome.fa" "$P/refs/dl/genome.fa"; echo x > "$P/refs/dl/genome.1.ebwt"
    before=$(cd "$P/refs/dl" && ls -A && folder_sums .)
    out=$(cd "$P" && "$mnm" build-genome-index OUT=refs/dl 2>&1) &&
        { echo "build-genome-index took a folder not made by mirandmore"; return 1; }
    grep -qxF "ERROR: OUT is not empty and was not made by mirandmore build-genome-index: $P/refs/dl. Choose an empty or new folder." <<< "$out" ||
        { echo "foreign folder not refused:"; echo "$out" | tail -n 5; return 1; }
    [ "$(cd "$P/refs/dl" && ls -A && folder_sums .)" == "$before" ] || { echo "the refused build changed refs/dl"; return 1; }
    ## also a complete folder whose manifest was removed (no build stamp)
    local manifest=$P/refs/hp/mirandmore_reference.json stamp=$P/refs/hp/mirandmore_reference.building.json
    mv "$manifest" "$P/manifest.copy"
    out=$(cd "$P" && "$mnm" build-hairpins OUT=refs/hp 2>&1) &&
        { echo "build-hairpins took refs/hp without manifest and stamp"; return 1; }
    grep -qF 'ERROR: OUT is not empty and was not made by mirandmore build-hairpins' <<< "$out" ||
        { echo "refs/hp without manifest and stamp not refused:"; echo "$out" | tail -n 5; return 1; }
    ## an unfinished build of other inputs (its stamp): refused, unchanged
    sed 's/"EXTENDED_N": "30"/"EXTENDED_N": "25"/' "$P/manifest.copy" > "$stamp"
    before=$(cd "$P/refs/hp" && folder_sums .)
    out=$(cd "$P" && "$mnm" build-hairpins OUT=refs/hp 2>&1) &&
        { echo "build-hairpins resumed an unfinished build of other inputs"; return 1; }
    grep -qxF 'ERROR: OUT holds an unfinished build from other inputs:' <<< "$out" &&
    grep -qF "EXTENDED_N: folder '25', run '30'" <<< "$out" ||
        { echo "stamp of other inputs not refused:"; echo "$out" | tail -n 5; return 1; }
    [ "$(cd "$P/refs/hp" && folder_sums .)" == "$before" ] || { echo "the refused build changed refs/hp"; return 1; }
    ## an interrupted build (its stamp, no manifest): resumes, writes the
    ## manifest and removes the stamp
    cp "$P/manifest.copy" "$stamp"
    out=$(cd "$P" && "$mnm" build-hairpins OUT=refs/hp 2>&1) ||
        { echo "the interrupted build-hairpins did not resume:"; echo "$out" | tail -n 20; return 1; }
    [ -s "$manifest" ] && [ ! -e "$stamp" ] || { echo "manifest not recreated or stamp left"; return 1; }
    ## a dry run on a new folder builds nothing and leaves no stamp; the
    ## build then runs
    out=$(cd "$P" && "$mnm" build-genome-index OUT=refs/dry -n 2>&1) ||
        { echo "dry run of build-genome-index failed:"; echo "$out" | tail -n 20; return 1; }
    [ ! -e "$P/refs/dry/genome.1.ebwt" ] && [ ! -e "$P/refs/dry/mirandmore_reference.building.json" ] ||
        { echo "the dry run built files or left a stamp"; return 1; }
    out=$(cd "$P" && "$mnm" build-genome-index OUT=refs/dry 2>&1) && [ -s "$P/refs/dry/genome.1.ebwt" ] ||
        { echo "build-genome-index after a dry run failed:"; echo "$out" | tail -n 20; return 1; }
    ## -c is refused, the folder unchanged
    before=$(cd "$P/refs/dry" && ls -A && folder_sums .)
    out=$(cd "$P" && "$mnm" build-genome-index OUT=refs/dry -c 2>&1) && { echo "build-genome-index took -c"; return 1; }
    grep -qF 'does not take -c' <<< "$out" || { echo "-c not refused:"; echo "$out" | tail -n 5; return 1; }
    [ "$(cd "$P/refs/dry" && ls -A && folder_sums .)" == "$before" ] || { echo "-c changed refs/dry"; return 1; }
    ## -i (ignore errors) is refused; SCons options that move the build
    ## are refused by the launcher
    out=$(cd "$P" && "$mnm" build-genome-index OUT=refs/dry -i 2>&1) && { echo "build-genome-index took -i"; return 1; }
    grep -qF 'does not take -i' <<< "$out" || { echo "-i not refused:"; echo "$out" | tail -n 5; return 1; }
    local opt
    for opt in "-C /tmp" "--directory=/tmp" "-f x.py" "--sconstruct=x.py" "-u" "-D" "-Y /tmp"; do
        out=$(cd "$P" && "$mnm" build-hairpins OUT=refs/hp $opt 2>&1) && { echo "build-hairpins took $opt"; return 1; }
        grep -qxF "ERROR: option ${opt%%[ =]*} is not allowed with mirandmore build-hairpins" <<< "$out" ||
            { echo "$opt not refused:"; echo "$out" | tail -n 5; return 1; }
    done
    ## also clustered with other short options; clusters without them work
    out=$(cd "$P" && "$mnm" build-hairpins OUT=refs/hp "-kC$P/kc" 2>&1) && { echo "build-hairpins took -kC"; return 1; }
    grep -qxF "ERROR: option -kC$P/kc is not allowed with mirandmore build-hairpins (it holds -C, -f, -u, -U, -D or -Y: pass options separately)" <<< "$out" ||
        { echo "-kC not refused:"; echo "$out" | tail -n 5; return 1; }
    [ ! -e "$P/kc" ] || { echo "the refused build made $P/kc"; return 1; }
    out=$(cd "$P" && "$mnm" build-hairpins OUT=refs/hp -kj2 2>&1) && grep -q 'is up to date' <<< "$out" ||
        { echo "build-hairpins -kj2 failed:"; echo "$out" | tail -n 5; return 1; }
    ## a missing log file of the genome index does not trigger a rebuild
    mv "$P/refs/g/bwt.log" "$P/bwt.log.copy"
    out=$(cd "$P" && "$mnm" build-genome-index OUT=refs/g 2>&1) && grep -q 'is up to date' <<< "$out" ||
        { echo "build-genome-index without bwt.log not up to date:"; echo "$out" | tail -n 5; return 1; }
    mv "$P/bwt.log.copy" "$P/refs/g/bwt.log"
    ## missing files are rebuilt (not "up to date"); a run then accepts
    ## the folder. -q (question), like -n, changes nothing.
    rm "$P/$blob" "$P/refs/g/genome.rev.2.ebwt"
    ## (except the SCons state, .sconsign.dblite, that -q updates)
    before=$(cd "$P/refs/hp" && ls -A && folder_sums . | grep -v '\.sconsign\.dblite$')
    (cd "$P" && "$mnm" build-hairpins OUT=refs/hp -q > /dev/null 2>&1)
    [ "$(cd "$P/refs/hp" && ls -A && folder_sums . | grep -v '\.sconsign\.dblite$')" == "$before" ] ||
        { echo "-q changed refs/hp"; return 1; }
    ## the index of a genome now named differently is not rebuilt under
    ## the new name
    mkdir "$P/renamed"; cp "$P/genome.fa" "$P/renamed/g2.fa"
    out=$(cd "$P" && "$mnm" build-genome-index OUT=refs/g GENOME=renamed/g2.fa 2>&1) &&
        { echo "build-genome-index repaired the index of a renamed genome"; return 1; }
    grep -qF "ERROR: OUT's index is genome, built from a genome now named differently" <<< "$out" ||
        { echo "renamed genome not refused:"; echo "$out" | tail -n 5; return 1; }
    [ ! -e "$P/refs/g/g2.1.ebwt" ] && [ -s "$P/refs/g/mirandmore_reference.json" ] ||
        { echo "the refused repair changed refs/g"; return 1; }
    out=$(cd "$P" && "$mnm" build-hairpins OUT=refs/hp 2>&1) ||
        { echo "build-hairpins with a missing file failed:"; echo "$out" | tail -n 20; return 1; }
    grep -qF 'OUT is missing file(s), rebuilding them' <<< "$out" ||
        { echo "missing file not reported:"; echo "$out" | tail -n 5; return 1; }
    [ -s "$P/$blob" ] && [ -s "$manifest" ] && [ ! -e "$stamp" ] ||
        { echo "missing file not rebuilt, manifest missing or stamp left"; return 1; }
    out=$(cd "$P" && "$mnm" build-genome-index OUT=refs/g 2>&1) ||
        { echo "build-genome-index with a missing file failed:"; echo "$out" | tail -n 20; return 1; }
    grep -qF 'OUT is missing file(s), rebuilding them: genome.rev.2.ebwt' <<< "$out" &&
    [ -s "$P/refs/g/genome.rev.2.ebwt" ] && [ -s "$P/refs/g/mirandmore_reference.json" ] ||
        { echo "missing index file not rebuilt:"; echo "$out" | tail -n 5; return 1; }
    cp "$P/vars.py" "$P/vars.base"
    echo "HAIRPINS_DIR = 'refs/hp'" >> "$P/vars.py"
    run_pipeline "$P" -n || { echo "dry run with the repaired folder failed, see $P/run.log"; return 1; }
    mv "$P/vars.base" "$P/vars.py"
    ## one build at a time per folder (here the lock held by flock): a
    ## build that would write is refused; a complete folder is up to date
    rm "$P/$blob"
    out=$(cd "$P" && flock refs/hp/.mirandmore_build.lock "$mnm" build-hairpins OUT=refs/hp 2>&1) &&
        { echo "build-hairpins ran while the folder was locked"; return 1; }
    grep -qxF "ERROR: another mirandmore build is running in $P/refs/hp" <<< "$out" ||
        { echo "locked folder not refused:"; echo "$out" | tail -n 5; return 1; }
    out=$(cd "$P" && "$mnm" build-hairpins OUT=refs/hp 2>&1) && [ -s "$P/$blob" ] ||
        { echo "build-hairpins did not rebuild $blob:"; echo "$out" | tail -n 20; return 1; }
    out=$(cd "$P" && flock refs/hp/.mirandmore_build.lock "$mnm" build-hairpins OUT=refs/hp 2>&1) &&
    grep -q 'is up to date' <<< "$out" || { echo "locked complete folder not up to date:"; echo "$out" | tail -n 5; return 1; }
    ## a folder the user cannot write: up to date if complete, an error if
    ## a file must be rebuilt
    local status status2 out2
    rm "$P/refs/dry/genome.2.ebwt"
    chmod -R a-w "$P/refs/hp" "$P/refs/dry"
    out=$(cd "$P" && "$mnm" build-hairpins OUT=refs/hp 2>&1); status=$?
    out2=$(cd "$P" && "$mnm" build-genome-index OUT=refs/dry 2>&1); status2=$?
    chmod -R u+w "$P/refs/hp" "$P/refs/dry"
    [ $status == 0 ] && grep -q 'is up to date' <<< "$out" ||
        { echo "read-only complete folder not up to date (exit $status):"; echo "$out" | tail -n 5; return 1; }
    ## (root can write in a read-only folder: the build then just runs)
    local note=""
    if [ "$(id -u)" == 0 ]; then
        [ $status2 == 0 ] && [ -s "$P/refs/dry/genome.2.ebwt" ] ||
            { echo "as root, build-genome-index in a read-only folder failed (exit $status2):"; echo "$out2" | tail -n 5; return 1; }
        note=" (not-writable check skipped as root)"
    else
        echo "$out2" | grep -qxF "ERROR: OUT is not writable: $P/refs/dry" && [ $status2 == 1 ] ||
            { echo "read-only folder with a missing file not refused (exit $status2):"; echo "$out2" | tail -n 5; return 1; }
    fi
    echo "built and checked reference folders$note"
}

## the sha256 of every file of the folders $@ (to check that they are unchanged)
folder_sums() { find "$@" \( -type f -o -type l \) -exec sha256sum {} + | sort -k 2; }

case_reference_reuse() {
    ## a project that reuses both reference folders, built outside it and
    ## set with relative paths: the results are those of a project that
    ## builds everything, and mirandmore -c leaves the folders intact
    synth "$P" || return
    local mnm=$MIRANDMORE_HOME/mirandmore refs=../refs_reference_reuse out file
    out=$(cd "$P" && "$mnm" build-genome-index OUT=$refs/g 2>&1) ||
        { echo "build-genome-index failed:"; echo "$out" | tail -n 20; return 1; }
    out=$(cd "$P" && "$mnm" build-hairpins OUT=$refs/hp 2>&1) ||
        { echo "build-hairpins failed:"; echo "$out" | tail -n 20; return 1; }
    ## (HAIRPINS_DIR with a trailing slash)
    printf "BOWTIE_GENOME_INDEX = '%s/g/genome'\nHAIRPINS_DIR = '%s/hp/'\n" "$refs" "$refs" >> "$P/vars.py"
    run_pipeline "$P" || pipeline_failed "$P" || return
    local summary
    summary=$(check) || { echo "$summary"; return 1; }
    for file in mirandmore_dbs/annotation_files mirandmore_dbs/bwt_ext_hairpins_index \
                mirandmore_dbs/bwt_genome_index mirandmore_dbs/hairpins.fa; do
        [ ! -e "$P/$file" ] || { echo "the run built $file"; return 1; }
    done
    ## the same project, building everything
    synth "$P.plain" || return
    run_pipeline "$P.plain" || pipeline_failed "$P.plain" || return
    for file in results/raw_data.txt results/raw_variants.txt results/mnm2_sRNA.gff3; do
        [ -s "$P/$file" ] || { echo "missing $file"; return 1; }
        diff -q "$P/$file" "$P.plain/$file" > /dev/null ||
            { echo "$file differs from the run that builds everything"; return 1; }
    done
    ## mirandmore -c removes the results, not the folders
    local before
    before=$(cd "$P/$refs" && folder_sums g hp)
    (cd "$P" && "$mnm" -c > clean.log 2>&1) || { echo "mirandmore -c failed, see $P/clean.log"; return 1; }
    [ ! -e "$P/results/raw_data.txt" ] && [ ! -e "$P/results/mirandmore_run.json" ] ||
        { echo "mirandmore -c did not remove the results"; return 1; }
    [ "$(cd "$P/$refs" && folder_sums g hp)" == "$before" ] ||
        { echo "mirandmore -c changed the reference folders, see $P/clean.log"; return 1; }
    echo "$summary; results identical to the run that builds everything; folders intact after -c ($(wc -l <<< "$before") files)"
}

case_reference_refused() {
    ## a run must not use a folder of other inputs, parameters or tools:
    ## each dry run stops with the expected error
    synth "$P" || return
    local mnm=$MIRANDMORE_HOME/mirandmore out n=0
    out=$(cd "$P" && "$mnm" build-hairpins OUT=refs/hp 2>&1 && "$mnm" build-genome-index OUT=refs/g 2>&1) ||
        { echo "build failed:"; echo "$out" | tail -n 20; return 1; }
    cp "$P/vars.py" "$P/vars.base"
    ## refused MESSAGE LINE...: with the LINEs added to vars.py, the dry run
    ## must stop with MESSAGE
    refused() {
        local message=$1; shift
        { cat "$P/vars.base"; printf '%s\n' "$@"; } > "$P/vars.py"
        run_pipeline "$P" -n && { echo "not refused: $*"; return 1; }
        grep -qF "$message" "$P/run.log" ||
            { echo "not refused with '$message': $*"; tail -n 5 "$P/run.log"; return 1; }
        n=$((n + 1))
    }
    local hp="HAIRPINS_DIR = 'refs/hp'"
    ## the matching folders are accepted
    { cat "$P/vars.base"; echo "$hp"; echo "BOWTIE_GENOME_INDEX = 'refs/g/genome'"; } > "$P/vars.py"
    run_pipeline "$P" -n || { echo "dry run with the matching folders failed, see $P/run.log"; return 1; }
    refused "EXTENDED_N: folder '30', run '25'" "$hp" "EXTENDED_N = 25" || return
    grep -qxF "ERROR: HAIRPINS_DIR $P/refs/hp cannot be used:" "$P/run.log" &&
    grep -qxF "Rebuild it with mirandmore build-hairpins." "$P/run.log" ||
        { echo "unexpected error message:"; tail -n 5 "$P/run.log"; return 1; }
    { cat "$P/hsa_test.gff3"; echo '# a comment'; } > "$P/other.gff3"
    refused "GFF_FILE: folder built from" "$hp" "GFF_FILE = 'other.gff3'" || return
    cp -r "$P/refs/hp" "$P/refs/hp_rnafold"
    sed -i 's/"RNAfold": "[^"]*"/"RNAfold": "0.0.1"/' "$P/refs/hp_rnafold/mirandmore_reference.json"
    refused "RNAfold: folder '0.0.1'" "HAIRPINS_DIR = 'refs/hp_rnafold'" || return
    ## mirandmore -c is not stopped by a folder that a run refuses, and
    ## leaves it intact
    local before
    before=$(cd "$P" && folder_sums refs)
    (cd "$P" && "$mnm" -c > clean.log 2>&1) ||
        { echo "mirandmore -c with a refused HAIRPINS_DIR failed, see $P/clean.log"; return 1; }
    [ "$(cd "$P" && folder_sums refs)" == "$before" ] || { echo "mirandmore -c changed refs/"; return 1; }
    refused "cannot be used with PREDICT_NOVEL_PREMIRS" "$hp" "PREDICT_NOVEL_PREMIRS = True" || return
    refused "kind: folder genome_index, expected hairpins" "HAIRPINS_DIR = 'refs/g'" || return
    mkdir "$P/refs/empty"
    refused "no mirandmore_reference.json" "HAIRPINS_DIR = 'refs/empty'" || return
    refused "which mirandmore -c deletes" "HAIRPINS_DIR = 'mirandmore_dbs/hp'" || return
    ## a genome index built from another genome
    synth "$P.seed8" --seed 8 || return
    cmp -s "$P/genome.fa" "$P.seed8/genome.fa" && { echo "--seed 8 made the same genome"; return 1; }
    out=$(cd "$P" && "$mnm" build-genome-index OUT=refs/g8 GENOME="$P.seed8/genome.fa" 2>&1) ||
        { echo "build-genome-index of the --seed 8 genome failed:"; echo "$out" | tail -n 20; return 1; }
    refused "was built from another genome" "BOWTIE_GENOME_INDEX = 'refs/g8/genome'" || return
    grep -qF "ERROR: BOWTIE_GENOME_INDEX $P/refs/g8/genome was built from another genome:" "$P/run.log" ||
        { echo "unexpected error message:"; tail -n 5 "$P/run.log"; return 1; }
    ## a genome index manifest of another format
    cp -r "$P/refs/g" "$P/refs/g_format"
    sed -i 's/"format": 1/"format": 2/' "$P/refs/g_format/mirandmore_reference.json"
    refused "format: folder 2, this miR&moRe2 1" "BOWTIE_GENOME_INDEX = 'refs/g_format/genome'" || return
    grep -qxF "ERROR: BOWTIE_GENOME_INDEX $P/refs/g_format/genome cannot be used:" "$P/run.log" ||
        { echo "unexpected error message:"; tail -n 5 "$P/run.log"; return 1; }
    [ ! -e "$P/mirandmore_dbs" ] && [ ! -e "$P/samples" ] && [ ! -e "$P/results" ] ||
        { echo "a refused dry run built files"; return 1; }
    echo "refused $n mismatched folders"
}

case_reference_chrm_prefix() {
    ## a GFF with a prefix on the chromosome names (CHRM_PREFIX_TO_REMOVE),
    ## and a hairpins folder inside the project, which -c leaves intact
    synth "$P" --gff-prefix xx --vars "CHRM_PREFIX_TO_REMOVE = 'xx'" || return
    grep -q $'^xxchr1\t' "$P/hsa_test.gff3" || { echo "no xx prefix in hsa_test.gff3"; return 1; }
    local mnm=$MIRANDMORE_HOME/mirandmore out
    out=$(cd "$P" && "$mnm" build-hairpins OUT=refs/hp 2>&1) ||
        { echo "build-hairpins failed:"; echo "$out" | tail -n 20; return 1; }
    [ -s "$P/refs/hp/annotation_files/chrmfixed_hsa_test.gff3" ] ||
        { echo "missing refs/hp/annotation_files/chrmfixed_hsa_test.gff3"; return 1; }
    echo "HAIRPINS_DIR = 'refs/hp'" >> "$P/vars.py"
    run_pipeline "$P" || pipeline_failed "$P" || return
    local summary before
    summary=$(check) || { echo "$summary"; return 1; }
    [ ! -e "$P/mirandmore_dbs/annotation_files" ] || { echo "the run built mirandmore_dbs/annotation_files"; return 1; }
    before=$(cd "$P" && folder_sums refs)
    (cd "$P" && "$mnm" -c > clean.log 2>&1) || { echo "mirandmore -c failed, see $P/clean.log"; return 1; }
    [ ! -e "$P/results/raw_data.txt" ] || { echo "mirandmore -c did not remove the results"; return 1; }
    [ "$(cd "$P" && folder_sums refs)" == "$before" ] ||
        { echo "mirandmore -c changed refs/hp, see $P/clean.log"; return 1; }
    echo "$summary; folder in the project intact after -c"
}

for name in $SELECTED; do
    P=$WORK/$name
    ## (cases also use $P.<suffix> and $WORK/refs_<case>)
    for path in "$P" "$P".* "$WORK/refs_$name"; do
        if [ -e "$path" ]; then
            echo "$path exists: remove it or set another MNM_TEST_DIR" >&2; exit 2
        fi
    done
    details=$("case_$name" 2>&1)
    if [ $? == 0 ]; then report PASS "$name" "$details"
    else report FAIL "$name" "$details"; fi
done

if [ $FAILED == 0 ]; then
    echo "All tests passed"
    [ "${KEEP:-0}" == 1 ] || [ -n "${MNM_TEST_DIR:-}" ] || rm -rf "$WORK"
    exit 0
fi
echo "$FAILED test group(s) failed; test projects kept in $WORK"
exit 1
