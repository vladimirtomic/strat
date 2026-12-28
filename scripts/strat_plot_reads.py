import argparse
from datetime import datetime
import gzip
from os import listdir
from os.path import basename, isfile, join

import pandas as pd

import common


# Sequences are plotted as sequenced, so reverse reads show the reverse complement of the motif
COLORS = {
    '7': '#7777FF',  # lightest blue motif twice (CAGCAG)
    '6': '#6666FF',  # light blue motif (CAG)
    '5': '#4A4AAA',  # dim blue misread motif in forward reads (CAA)
    '4': '#55FF55',  # green interrupt, both orientations (CGG and CCG)
    '3': '#AA4A4A',  # dim red misread motif in reverse reads (CTC)
    '2': '#FF6666',  # light red reverse complement motif (CTG)
    '1': '#FF7777',  # lightest red reverse complement motif twice (CTGCTG)
    '0': '#FFFFFF',  # white
    '_': '#333333',  # dark grey
}

SAMPLE_SIZE = 4000
MAX_LEN_SEQ = 3000


def parse_arguments():
    parser = argparse.ArgumentParser(description='STRAT Plot Reads - Short Tandem Repeat Analysis Tool - waterfall plot of a random sample of all reads, as sequenced')

    # Define string parameters
    parser.add_argument('--motif_prim', type=str, required=True, help="Primary 5' repeat region motif (ex. 'CAG')")
    parser.add_argument('--error_fwd', type=str, required=True, help='Most common misreading of the motif in forward reads, as sequenced (ex. "CAA")')
    parser.add_argument('--error_rev', type=str, required=True, help='Most common misreading of the reverse complement motif in reverse reads, as sequenced (ex. "CTC")')
    parser.add_argument('--interrupt', type=str, required=True, help='Interrupt of the repeat region, in forward orientation (ex. "CGG")')
    parser.add_argument('--input_path', type=str, required=True, help='Path to directory containing input FASTQ(.GZ) files, same as for STRAT Prepare (ex. "/data/fastqs")')
    parser.add_argument('--ontarget_path', type=str, required=True, help='Path to TSV file containing merged output of STRAT Prepare, used to mark the flanks of on-target reads (ex. "/data/workdir/bc3_1.guppy.ontarget.tsv")')
    parser.add_argument('--output_path', type=str, required=True, help='Path to directory to store output files (ex. "/data/outputs")')

    return parser


def load_fastqs(input_path):
    fastq_paths = sorted(join(input_path, f) for f in listdir(input_path) if 'fastq' in f and isfile(join(input_path, f)))
    rows = []
    for fastq_path in fastq_paths:
        openner = gzip.open if fastq_path.endswith('.gz') else open
        with openner(fastq_path, 'rt') as f:
            for i, line in enumerate(f):
                if i%4 == 0:
                    id = line.strip().split(' ')[0]
                elif i%4 == 1:
                    rows.append([line.strip(), id])

    return pd.DataFrame(rows, columns=['seq', 'id'])


def prepare_row_for_waterfall(row, motif, motif_rc, error_fwd, error_rev, interrupt, interrupt_rc):
    plt_seq = row['seq']

    if not pd.isna(row['prefix_flank']):
        plt_seq = plt_seq.replace(row['prefix_flank'], '0000000000')
        plt_seq = plt_seq.replace(row['suffix_flank'], '0000000000')

    plt_seq = plt_seq.replace(2*motif, 2*len(motif)*'7')
    plt_seq = plt_seq.replace(2*motif_rc, 2*len(motif_rc)*'1')
    plt_seq = plt_seq.replace(motif, len(motif)*'6')
    plt_seq = plt_seq.replace(motif_rc, len(motif_rc)*'2')
    plt_seq = plt_seq.replace(error_fwd, len(error_fwd)*'5')
    plt_seq = plt_seq.replace(error_rev, len(error_rev)*'3')
    plt_seq = plt_seq.replace(interrupt, len(interrupt)*'4')
    plt_seq = plt_seq.replace(interrupt_rc, len(interrupt_rc)*'4')

    plt_seq = plt_seq.replace('A', '_')
    plt_seq = plt_seq.replace('T', '_')
    plt_seq = plt_seq.replace('C', '_')
    plt_seq = plt_seq.replace('G', '_')
    plt_seq = plt_seq.replace('N', '_')

    return plt_seq


def prepare_df_for_waterfall(df, motif, error_fwd, error_rev, interrupt):
    motif_rc = common.rev_comp(motif)
    interrupt_rc = common.rev_comp(interrupt)
    df['len_seq'] = df['seq'].str.len()
    cond = df['len_seq'] <= MAX_LEN_SEQ
    plt_df = df[cond].sample(n=min([SAMPLE_SIZE, sum(cond)]), replace=False, random_state=42)
    plt_df['plt_seq'] = [prepare_row_for_waterfall(row, motif, motif_rc, error_fwd, error_rev, interrupt, interrupt_rc) for _, row in plt_df.iterrows()]

    # Off-target reads have no direction, so guess it for all reads:
    # more motifs than reverse complement motifs is forward, counting also the most common misreading of each
    plt_df['fwd'] = plt_df['seq'].str.count(motif) + plt_df['seq'].str.count(error_fwd)
    plt_df['rev'] = plt_df['seq'].str.count(motif_rc) + plt_df['seq'].str.count(error_rev)
    plt_df['dir'] = plt_df['fwd'] - plt_df['rev']

    cond = plt_df['dir'] > 0
    plt_df_fwd = plt_df[cond].sort_values(['len_seq', 'seq'])

    cond = plt_df['dir'] <= 0
    plt_df_rev = plt_df[cond].sort_values(['len_seq', 'seq'], ascending=[False, False])
    plt_df = pd.concat([plt_df_fwd, plt_df_rev])

    return plt_df


def plot_waterfall(df, col_len, col_seq, output_path):
    width = df[col_len].max()
    height = len(df)

    inss = list(df[col_seq])

    image = common.Image.new('RGB', (width, height), 'grey')
    draw = common.ImageDraw.Draw(image)
    for i, seq in enumerate(inss):
        # Left half of the read is aligned to the left edge, right half to the right edge
        half = len(seq) / 2
        left = 0
        right = width - len(seq)
        for j, n in enumerate(seq):
            color = COLORS[n]
            if j < half:
                draw.point([left+j, i], fill=color)
            else:
                draw.point([right+j, i], fill=color)

    image.save(output_path)


def main():
    # Parse the command-line arguments
    args = parse_arguments().parse_args()

    # Access the values of the parameters
    motif_prim = args.motif_prim
    error_fwd = args.error_fwd
    error_rev = args.error_rev
    interrupt = args.interrupt
    input_path = args.input_path
    ontarget_path = args.ontarget_path
    output_path = args.output_path

    # Log provided parameters
    print(f'motif_prim: {motif_prim}')
    print(f'error_fwd: {error_fwd}')
    print(f'error_rev: {error_rev}')
    print(f'interrupt: {interrupt}')
    print(f'input_path: {input_path}')
    print(f'ontarget_path: {ontarget_path}')
    print(f'output_path: {output_path}')

    print(f'{datetime.now()} - STRAT Plot Reads - Start')

    # Load all reads, and add flanks of the on-target ones
    df_fastq = load_fastqs(input_path)
    print(f'{datetime.now()} - STRAT Plot Reads - Loaded {len(df_fastq)} reads')
    df_ontarget = common.load_tsv(ontarget_path, common.COLUMNS_PREPARED)
    print(f'{datetime.now()} - STRAT Plot Reads - Loaded {len(df_ontarget)} on-target inserts')
    # Fusion reads have two on-target inserts, keep one to plot each read once
    df = pd.merge(df_fastq, df_ontarget.drop_duplicates('id'), how='left', on='id')

    # Waterfall
    plt_df = prepare_df_for_waterfall(df, motif_prim, error_fwd, error_rev, interrupt)
    if len(plt_df) > 0:
        name = '.'.join(basename(ontarget_path).split('.')[:-1])
        output_waterfall = join(output_path, f'{name}.reads.wtrf.png')
        plot_waterfall(plt_df, 'len_seq', 'plt_seq', output_waterfall)
        print(f'{datetime.now()} - STRAT Plot Reads - Plotted {len(plt_df)} reads to {output_waterfall}')
    else:
        print(f'{datetime.now()} - STRAT Plot Reads - No reads up to {MAX_LEN_SEQ} bases, nothing to plot')

    print(f'{datetime.now()} - STRAT Plot Reads - End')


if __name__ == "__main__":
    main()
