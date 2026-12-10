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

CASES="default common_srna_table novel_colliding noadapter_nonmirnas nomature same_fastq_names no_assigned_reads failing_tool unknown_parameter reference_build"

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

## Each case builds a project in $P, runs the pipeline and prints what it
## found; it returns 0 if the outcome is the expected one.

case_default() {
    ## 2 samples; precursors with one or two annotated matures, paralogs,
    ## minus strand; a 3' moR sequenced 2 nt shorter in one sample
    synth "$P" || return
    run_pipeline "$P" || pipeline_failed "$P" || return
    check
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
    echo "stopped with an error, as expected"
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
    ## paths: build, rerun (no-op), refusals, interrupted build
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
    ## interrupted build (no manifest): resumes and writes the manifest
    rm "$P/refs/hp/mirandmore_reference.json"
    out=$(cd "$P" && "$mnm" build-hairpins OUT=refs/hp 2>&1) ||
        { echo "build-hairpins after removing the manifest failed:"; echo "$out" | tail -n 20; return 1; }
    [ -s "$P/refs/hp/mirandmore_reference.json" ] || { echo "manifest not recreated"; return 1; }
    echo "built and checked reference folders"
}

for name in $SELECTED; do
    P=$WORK/$name
    if [ -e "$P" ]; then
        echo "$P exists: remove it or set another MNM_TEST_DIR" >&2; exit 2
    fi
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
