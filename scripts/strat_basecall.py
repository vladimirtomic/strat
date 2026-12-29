import argparse
from datetime import datetime
import gzip
from os import listdir, makedirs, remove
from os.path import exists, isdir, isfile, join
import random
import subprocess
import sys


READS_PER_FILE = 100  # small output files, because STRAT Prepare uses one core per file


def parse_arguments():
    parser = argparse.ArgumentParser(description='STRAT Basecall - Short Tandem Repeat Analysis Tool - basecall a random selection of reads again from POD5 files, with Dorado')

    # Define string parameters
    parser.add_argument('--dataset', type=str, required=True, help='Dataset name, used to name the output (ex. "barcode16")')
    parser.add_argument('--caller', type=str, required=True, help='Name of the new basecaller, used to name the output (ex. "hac6")')
    parser.add_argument('--caller_orig', type=str, required=True, help='Name of the basecaller of the input FASTQ files, used to name the output (ex. "hac")')
    parser.add_argument('--reads', type=int, required=True, help='Number of reads to select (ex. 1000)')
    parser.add_argument('--seed', type=int, required=True, help='Seed of the random selection, the same seed selects the same reads (ex. 1)')
    parser.add_argument('--batchsize', type=int, required=True, help='Dorado batch size, 0 lets Dorado choose, use a small one without a GPU (ex. 4)')
    parser.add_argument('--dorado_path', type=str, required=True, help='Path to Dorado executable (ex. "/opt/dorado/bin/dorado")')
    parser.add_argument('--model_path', type=str, required=True, help='Path to Dorado model directory (ex. "/data/models/dna_r10.4.1_e8.2_400bps_hac@v6.0.0")')
    parser.add_argument('--fastq_path', type=str, required=True, help='Path to directory containing the original FASTQ(.GZ) files of the dataset (ex. "/data/fastq_pass/barcode16")')
    parser.add_argument('--pod5_path', type=str, required=True, help='Path to directory containing POD5 files of the run (ex. "/data/pod5")')
    parser.add_argument('--output_path', type=str, required=True, help='Path to directory to store output files (ex. "/data/outputs/basecall")')

    return parser


def stop(message):
    print(f'STRAT Basecall - {message}', file=sys.stderr)
    sys.exit(1)


def load_fastq(fastq_path):
    # Yields the four lines of each read
    openner = gzip.open if fastq_path.endswith('.gz') else open
    with openner(fastq_path, 'rt') as f:
        for header in f:
            yield [header.rstrip('\n')] + [next(f).rstrip('\n') for _ in range(3)]


def load_fastqs(input_path):
    fastq_paths = sorted(join(input_path, f) for f in listdir(input_path) if 'fastq' in f and isfile(join(input_path, f)))
    for fastq_path in fastq_paths:
        yield from load_fastq(fastq_path)


def get_pod5_id(header):
    # Reads split by the basecaller have a new ID, POD5 files only know the ID of the parent read
    fields = header.split()
    for field in fields[1:]:
        for tag in ['parent_read_id=', 'pi:Z:']:
            if field.startswith(tag):
                return field[len(tag):]
    return fields[0][1:]


def save_fastqs(reads, name, output_path):
    makedirs(output_path)
    for i in range(0, len(reads), READS_PER_FILE):
        with gzip.open(join(output_path, f'{name}_{i // READS_PER_FILE}.fastq.gz'), 'wt') as o:
            for header, seq, opt, qual in reads[i:i+READS_PER_FILE]:
                # Dorado separates header fields with tabs, STRAT Prepare expects spaces
                header = header.replace('\t', ' ')
                o.write(f'{header}\n{seq}\n{opt}\n{qual}\n')


def main():
    # Parse the command-line arguments
    args = parse_arguments().parse_args()

    # Log provided parameters
    for key, value in vars(args).items():
        print(f'{key}: {value}')

    # Names of the output files
    name = f'{args.dataset}.n{args.reads}'
    name_new = f'{name}.{args.caller}'
    name_orig = f'{name}.{args.caller_orig}'
    ids_path = join(args.output_path, f'{name}.reads.txt')
    log_path = join(args.output_path, f'{name_new}.dorado.std.err')
    tmp_path = join(args.output_path, f'{name_new}.tmp')
    new_path = join(args.output_path, name_new)
    orig_path = join(args.output_path, name_orig)

    # Check the parameters before the long basecalling step
    if args.reads < 1:
        stop('--reads must be at least 1')
    if args.caller == args.caller_orig:
        stop('--caller and --caller_orig must differ')
    if not isfile(args.dorado_path):
        stop(f'Dorado not found: {args.dorado_path}')
    for path in [args.model_path, args.fastq_path, args.pod5_path]:
        if not isdir(path):
            stop(f'directory not found: {path}')
    if exists(new_path):
        stop(f'output already exists: {new_path}')

    print(f'{datetime.now()} - STRAT Basecall - Start')

    # Select reads. Sorted first, so that the selection does not depend on the order of files.
    # With the same seed, a smaller selection is always a part of a larger one.
    ids = sorted({get_pod5_id(read[0]) for read in load_fastqs(args.fastq_path)})
    if len(ids) < args.reads:
        stop(f'{args.reads} reads requested, but only {len(ids)} available in {args.fastq_path}')
    print(f'{datetime.now()} - STRAT Basecall - Found {len(ids)} reads')
    random.Random(args.seed).shuffle(ids)
    ids = ids[:args.reads]

    # The selection can be shared by several callers (ex. hac6 and sup), but it has to be the same one
    makedirs(args.output_path, exist_ok=True)
    if exists(ids_path):
        with open(ids_path, 'rt') as f:
            if f.read().split() != ids:
                stop(f'a different selection of reads already exists (other seed or input): {ids_path}')
    else:
        with open(ids_path, 'wt') as o:
            o.write('\n'.join(ids) + '\n')
    print(f'{datetime.now()} - STRAT Basecall - Selected {len(ids)} reads, listed in {ids_path}')

    # Save the same reads as they were basecalled originally
    ids = set(ids)
    if not exists(orig_path):
        reads = [read for read in load_fastqs(args.fastq_path) if get_pod5_id(read[0]) in ids]
        save_fastqs(reads, name_orig, orig_path)
        print(f'{datetime.now()} - STRAT Basecall - Saved {len(reads)} original reads to {orig_path}')

    # Basecall, keeping adapters and barcodes in the reads
    command = [
        args.dorado_path, 'basecaller',
        '--read-ids', ids_path,
        '--batchsize', str(args.batchsize),
        '--no-trim',
        '--emit-fastq',
        args.model_path,
        args.pod5_path,
    ]
    print(f'{datetime.now()} - STRAT Basecall - Running Dorado, progress in {log_path}', flush=True)
    with open(tmp_path, 'wt') as o, open(log_path, 'wt') as e:
        returncode = subprocess.run(command, stdout=o, stderr=e).returncode
    if returncode != 0:
        stop(f'Dorado failed, see {log_path}')

    # Save new reads
    reads = list(load_fastq(tmp_path))
    if len(reads) == 0:
        stop(f'Dorado returned no reads, see {log_path}')
    save_fastqs(reads, name_new, new_path)
    remove(tmp_path)
    print(f'{datetime.now()} - STRAT Basecall - Saved {len(reads)} new reads to {new_path}')

    # Reads split by Dorado have new IDs, and its FASTQ output does not name the parent read
    not_found = ids - {get_pod5_id(read[0]) for read in reads}
    if len(not_found) > 0:
        print(f'{datetime.now()} - STRAT Basecall - {len(not_found)} selected reads are not in the new output under their own ID (split by Dorado into reads with new IDs, or not basecalled)')

    print(f'{datetime.now()} - STRAT Basecall - End')


if __name__ == "__main__":
    main()
