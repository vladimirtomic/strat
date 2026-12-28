import argparse
from datetime import datetime
import gzip
from multiprocessing import Pool
import regex
from os import listdir
from os import sched_getaffinity
from os.path import basename, isfile, join


DIRECTIONS = ['fwd', 'rev']

COMPLEMENT = {
    'A': 'T',
    'C': 'G',
    'G': 'C',
    'T': 'A'
}


def parse_arguments():
    parser = argparse.ArgumentParser(description='STRAT Prepare - Short Tandem Repeat Analysis Tool - prepare on-target reads from input FASTQ(.GZ) files')
    
    # Define string parameters
    parser.add_argument('--prefix', type=str, required=True, help='Prefix flank sequence of the repeat region (ex. "AGAAAGAAATGGTCTGTGATCCCCC")')
    parser.add_argument('--suffix', type=str, required=True, help='Suffix flank sequence of the repeat region (ex. "CATTCCCGGCTACAAGGACCCTTCG")')
    parser.add_argument('--tolerance', type=str, required=True, help='Regex error tolerance configuration (ex. "{e<=5}")')
    parser.add_argument('--cores', type=int, required=True, help='Number of CPU cores to utilize (ex. 2)')
    parser.add_argument('--input_path', type=str, required=True, help='Path to directory containing input FASTQ(.GZ) files (ex. "/data/fastqs")')
    parser.add_argument('--output_path', type=str, required=True, help='Path to directory to store output files (ex. "/data/outputs")')
    
    return parser


def rev_comp(seq, comps):
    return ''.join(comps.get(n, n) for n in reversed(seq))


def chop(string, start, end):
    prefix_flank = string[start-10:start]
    suffix_flank = string[end:end+10]
    ins = string[start:end]
    return prefix_flank, ins, suffix_flank


def parse_max_errors(tolerance):
    # Only the "{e<=N}" format can be pre-checked, other formats return None
    m = regex.fullmatch(r'\{e<=(\d+)\}', tolerance)
    return int(m.group(1)) if m else None


def find_candidate_ends(flank, seq, max_errors):
    # Myers' bit-parallel edit distance: all positions in seq where the flank
    # can end with at most max_errors substitutions, insertions and deletions
    n = len(flank)
    mask = (1 << n) - 1
    last = 1 << (n - 1)

    # For each base, mark the flank positions where it occurs
    positions = {}
    for i, base in enumerate(flank):
        positions[base] = positions.get(base, 0) | (1 << i)

    up, down = mask, 0
    errors = n
    ends = []
    for i, base in enumerate(seq):
        match = positions.get(base, 0)
        d0 = (((match & up) + up) ^ up) | match | down
        h_up = down | (~(d0 | up) & mask)
        h_down = up & d0
        if h_up & last:
            errors += 1
        elif h_down & last:
            errors -= 1
        h_up = (h_up << 1) & mask
        h_down = (h_down << 1) & mask
        up = h_down | (~(d0 | h_up) & mask)
        down = h_up & d0
        if errors <= max_errors:
            ends.append(i + 1)

    return ends


def find_flank(flank, seq, tolerance, max_errors):
    # Returns (start, end) positions in seq for each match of the flank
    if max_errors is None:
        windows = [(0, len(seq))]
    else:
        # Group nearby candidate ends, to run the slow fuzzy search only around them
        regions = []
        for end in find_candidate_ends(flank, seq, max_errors):
            if regions and end - regions[-1][1] <= 2 * (len(flank) + max_errors):
                regions[-1][1] = end
            else:
                regions.append([end, end])
        margin = 2 * max_errors
        windows = [(max(0, first - len(flank) - margin), last + margin) for first, last in regions]

    matches = []
    for offset, stop in windows:
        for m in regex.finditer(f'({flank})' + tolerance, seq[offset:stop], flags=regex.ENHANCEMATCH):
            matches.append((offset + m.start(), offset + m.end()))

    return matches


class ReadProcessor:
    def __init__(
        self,
        prefix,
        suffix,
        tolerance
    ):
        self.prefix = {
            'fwd': prefix,
            'rev': rev_comp(suffix, COMPLEMENT)
        }
        self.suffix = {
            'fwd': suffix,
            'rev': rev_comp(prefix, COMPLEMENT)
        }
        self.tolerance = tolerance
        self.max_errors = parse_max_errors(tolerance)

    def process_read(self, id, seq, opt, qual):
        row = ['offtarget', id, seq, qual]
        ress = []
        for k in DIRECTIONS:
            prefixes = find_flank(self.prefix[k], seq, self.tolerance, self.max_errors)
            suffixes = find_flank(self.suffix[k], seq, self.tolerance, self.max_errors)
            if len(prefixes) == 1 and len(suffixes) == 1:
                start = prefixes[0][1]
                end = suffixes[0][0]
                if end > start:
                    direction = k
                    prefix_flank, ins, suffix_flank = chop(seq, start, end)
                    prefix_flank_q, ins_q, suffix_flank_q = chop(qual, start, end)

                    ress.append([
                        'ontarget',
                        direction,
                        id,
                        prefix_flank, ins, suffix_flank,
                        prefix_flank_q, ins_q, suffix_flank_q
                    ])

        if not ress:
            ress.append(row)

        return ress


def process_fastq(fastq_path, output_path, read_processor):
    print(f'{datetime.now()} - {fastq_path}')
    fastq_name = basename(fastq_path)
    gzipped = fastq_name.endswith('.gz')
    ontarget_output_path = join(output_path, f'{fastq_name}.ontarget.tsv')
    # offtarget_output_path = join(output_path, f'{fastq_name}.offtarget.tsv')
    openner = gzip.open if gzipped else open

    with openner(fastq_path, 'rt') as f, open(ontarget_output_path, 'wt') as o:
        for i, line in enumerate(f):
            line = line.strip()
            if i%4 == 0:
                if line.startswith('@'):
                    id = line.split(' ')[0]
                else:
                    print(f'Error in {fastq_path} line {i} - not an ID line')
                    raise
            elif i%4 == 1:
                seq = line
            elif i%4 == 2:
                if line.startswith('+'):
                    opt = line
                else:
                    print(f'Error in {fastq_path} line {i} - not a + line')
                    raise
            elif i%4 == 3:
                qual = line
                ress = read_processor.process_read(id, seq, opt, qual)
                for res in ress:
                    if res[0] == 'ontarget':
                        o.write('\t'.join(res[1:]) + '\n')
                    else:
                        # g.write('\t'.join(res[1:]) + '\n')
                        pass


def main():
    # Parse the command-line arguments
    args = parse_arguments().parse_args()

    # Access the values of the parameters
    prefix = args.prefix
    suffix = args.suffix
    tolerance = args.tolerance
    cores = args.cores
    input_path = args.input_path
    output_path = args.output_path

    # Log provided parameters
    print(f'prefix: {prefix}')
    print(f'suffix: {suffix}')
    print(f'tolerance: {tolerance}')
    print(f'cores: {cores}')
    print(f'input_path: {input_path}')
    print(f'output_path: {output_path}')

    fastq_paths = sorted(join(input_path, f) for f in listdir(input_path) if 'fastq' in f and isfile(join(input_path, f)))
    # fastq_paths = fastq_paths[:1]
    print([len(fastq_paths), fastq_paths[0], fastq_paths[-1]])


    print(f'{datetime.now()} - STRAT Prepare - Start')

    inputs = [(fastq_path, output_path, ReadProcessor(prefix, suffix, tolerance)) for fastq_path in fastq_paths]

    with Pool(cores) as p:
        p.starmap(process_fastq, inputs)

    print(f'{datetime.now()} - STRAT Prepare - End')

if __name__ == "__main__":
    main()
