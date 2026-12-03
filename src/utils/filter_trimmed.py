#!/usr/bin/env python

"""
Filter FASTQ reads according to quality and length
"""

from __future__ import print_function
import argparse, gzip, HTSeq, sys
import multiprocessing as mp
from collections import Counter

## read classification codes
PASSED, LONG, LOW_BASE_QUAL, LOW_MEAN_QUAL, SHORT = range(5)

def filter_n_split_read(intuple):
    '''Classify one read and return (filter code, FASTQ entry).

    This function runs in the worker processes, so it must not depend on
    any state created in the __main__ block: such state is not available
    to the workers when multiprocessing uses the 'spawn' or 'forkserver'
    start method ('forkserver' is the default on Linux since Python 3.14).
    The counts are computed by the parent process from the returned codes.
    '''

    read, min_base_qual, mean_quality, max_length, min_length = intuple
    seq, name, qualstr, qualscale = read

    ## format FASTQ entry to print
    fastq_entry = ('@' + name, seq, '+', qualstr)

    read_len = len(seq)
    ## empty reads (common in already trimmed FASTQ files) have no mean
    ## quality: discard them, together with reads shorter than min_length
    if read_len == 0 or read_len < min_length:
        return (SHORT, fastq_entry)

    ## qualscale is the quality scale (encoding) given to the FastqReader
    htread = HTSeq.SequenceWithQualities(seq.encode(),
                                         name,
                                         qualstr.encode(),
                                         qualscale)

    ## use NumPy reductions: the builtin sum() over the uint8 quality
    ## array wraps around at 256 with NumPy >= 2, which made the mean
    ## quality of every read fall below the filter threshold
    if int((htread.qual < min_base_qual).sum()) >= 2:
        return (LOW_BASE_QUAL, fastq_entry)

    if float(htread.qual.mean()) < mean_quality:
        return (LOW_MEAN_QUAL, fastq_entry)

    if read_len > max_length:
        ## length-discarded read
        return (LONG, fastq_entry)

    return (PASSED, fastq_entry)


if __name__ == '__main__':

    parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument('-i', '--input',
                        dest = 'fastq_file',
                        required = True)

    parser.add_argument('-o', '--output',
                        dest = 'output',
                        required = False,
                        default = "-")

    parser.add_argument('-l', '--max-length',
                        dest = 'max_length',
                        default = 26,
                        type = int)

    parser.add_argument('-m', '--min-length',
                        dest = 'min_length',
                        default = 0,
                        type = int,
                        help = 'Discard reads shorter than this. Empty '\
                               'reads are always discarded')

    parser.add_argument('-L', '--long-read-file',
                        dest = 'long_read_file',
                        default = "",
                        type = str)

    parser.add_argument('-q', '--mean-quality',
                        dest = 'mean_quality',
                        default = 30,
                        type = int)

    parser.add_argument('-e', '--quality-encoding',
                        dest = 'quality_encoding',
                        default = "phred")

    parser.add_argument('-r', '--report-file',
                        dest = 'report_file',
                        required = False,
                        default = 'filter_report.txt')

    parser.add_argument('-p', '--min_base_qual',
                        dest = 'min_base_qual',
                        default = 20,
                        required = False,
                        type = int)

    parser.add_argument('-j', '--jobs',
                        dest = 'jobs',
                        default = 1,
                        required = False,
                        type = int,
                        help = 'The number of parallel jobs to execute')

    args = parser.parse_args()

    ## handle compressed files
    if args.fastq_file.endswith('.gz'):
        f = gzip.open(args.fastq_file, 'rt')

    elif args.fastq_file == '-':
        f = sys.stdin

    else:
        f = open(args.fastq_file, 'r')

    fastq_file = HTSeq.FastqReader(f,
                                   args.quality_encoding,
                                   raw_iterator = True)

    ## open file to save reads passing the filters
    if args.output == '-':
        outfile = sys.stdout

    elif args.output.endswith('.gz'):
        outfile = gzip.open(args.output, 'wt', compresslevel = 6)

    else:
        outfile = open(args.output, 'w')

    ## if enabled, open the file to save length-discarded reads
    long_read_file = None
    if not args.long_read_file == '':
        ## get file handler
        if args.long_read_file.lower().endswith(".gz"):
            long_read_file = gzip.open(args.long_read_file, 'wt',
                                       compresslevel = 6)

        else:
            long_read_file = open(args.long_read_file, 'w')

    ## count reads by filter outcome (in this process only)
    counts = Counter()

    pool = mp.Pool(processes = args.jobs)

    ## loop input and pass it to multiple processes
    ## while reading results as soon as they are computed
    for res in pool.imap(filter_n_split_read,
                             ((read,
                               args.min_base_qual,
                               args.mean_quality,
                               args.max_length,
                               args.min_length) for read in fastq_file),
                             chunksize = 10000):
        counts[res[0]] += 1

        if res[0] == PASSED:
            outfile.write('\n'.join(res[1]) + '\n')

        elif res[0] == LONG and long_read_file:
            long_read_file.write('\n'.join(res[1]) + '\n')

    pool.close()
    pool.join()

    if long_read_file:
        long_read_file.close()

    outfile.close()

    with open(args.report_file, "w") as report_file:
        print('''{} processed reads'''.format(sum(counts.values())),
              file = report_file)

        print('''{} reads discarded because '''\
              '''{} or more bases had quality < '''\
              '''{}'''.format(counts[LOW_BASE_QUAL],
                              2,
                              args.min_base_qual),
              file = report_file)

        print('''{} reads discarded because mean quality '''\
              '''was < {}'''.format(counts[LOW_MEAN_QUAL],
                                    args.mean_quality),
              file = report_file)

        print('''{} reads were > {} nt long'''.format(counts[LONG],
                                                 args.max_length),
              file = report_file)

        print('''{} reads discarded because empty or '''\
              '''< {} nt long'''.format(counts[SHORT],
                                        args.min_length),
              file = report_file)

