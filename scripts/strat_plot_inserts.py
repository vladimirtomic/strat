import argparse
from datetime import datetime
from os.path import basename, join

import common


SAMPLE_SIZE = 4000


def parse_arguments():
    parser = argparse.ArgumentParser(description='STRAT Plot Inserts - Short Tandem Repeat Analysis Tool - waterfall plots of processed inserts, compared to a perfect repeat')

    # Define string parameters
    parser.add_argument('--motif_prim', type=str, required=True, help="Primary 5' repeat region motif (ex. 'CAG')")
    parser.add_argument('--input_path', type=str, required=True, help='Path to TSV file containing processed output of STRAT Process (ex. "/data/workdir/bc3_1.guppy.ontarget.processed.tsv")')
    parser.add_argument('--output_path', type=str, required=True, help='Path to directory to store output files (ex. "/data/outputs")')

    return parser


def plot_waterfall_processed(df, motif, col_len, col_seq, stretch, grid, output_path):
    len_motif = len(motif)
    width = min(1500, df[col_len].max())

    cond = df['direction'] == 'fwd'
    fwd = df[cond][[col_seq, col_len]].sort_values([col_len, col_seq], ascending=[True, True]).reset_index()

    cond = df['direction'] == 'rev'
    rev = df[cond][[col_seq, col_len]].sort_values([col_len, col_seq], ascending=[False, False]).reset_index()

    fwd = list(fwd[col_seq])
    rev = list(rev[col_seq])
    inss = fwd + [width*'I'] + rev

    width = (width)*stretch+stretch
    height = len(inss)
    image = common.Image.new('RGB', (width, height), 'grey')
    draw = common.ImageDraw.Draw(image)
    for i, seq in enumerate(inss):
        y = i
        for j, n in enumerate(seq):
            x = j + 1
            N = motif[j%len_motif]
            if n == N:
                color = 'black'
            else:
                color = common.COLORS[n]
            draw.line([(stretch*x, y), (stretch*x, y+1)], width=stretch, fill=color)

    # Grid lines every 1, 10 and 100 motifs
    for i in range(width):
        y = stretch*i+stretch//2
        if i % len_motif == 0:
            draw.line([(y, 0), (y, height)], width=grid, fill='#AAAAAA')

        if i % (10*len_motif) == 0:
            draw.line([(y, 0), (y, height)], width=grid, fill='white')

        if i % (100*len_motif) == 0:
            draw.line([(y, 0), (y, height)], width=grid, fill='black')

    image.save(output_path)


def plot_waterfalls_processed(df, motif, output_path, col_seq='ins_ext_aln'):
    col_len = 'len_' + col_seq

    cond = df[col_len] <= 150
    if len(df[cond]) > 0:
        df_sampled = df[cond].sample(n=min([SAMPLE_SIZE, len(df[cond])]), replace=False, random_state=42)
        output_path_50 = f'{output_path}.wtrf.50.png'
        plot_waterfall_processed(df_sampled, motif, col_len, col_seq, 15, 2, output_path_50)
        print(f'{datetime.now()} - STRAT Plot Inserts - Plotted {len(df_sampled)} inserts to {output_path_50}')

    cond = df[col_len] > 150
    if len(df[cond]) > 0:
        df_sampled = df[cond].sample(n=min([SAMPLE_SIZE, len(df[cond])]), replace=False, random_state=42)
        output_path_51 = f'{output_path}.wtrf.51.png'
        plot_waterfall_processed(df_sampled, motif, col_len, col_seq, 7, 1, output_path_51)
        print(f'{datetime.now()} - STRAT Plot Inserts - Plotted {len(df_sampled)} inserts to {output_path_51}')


def main():
    # Parse the command-line arguments
    args = parse_arguments().parse_args()

    # Access the values of the parameters
    motif_prim = args.motif_prim
    input_path = args.input_path
    output_path = args.output_path

    # Log provided parameters
    print(f'motif_prim: {motif_prim}')
    print(f'input_path: {input_path}')
    print(f'output_path: {output_path}')

    print(f'{datetime.now()} - STRAT Plot Inserts - Start')

    # Load processed inserts
    df = common.load_tsv(input_path)
    print(f'{datetime.now()} - STRAT Plot Inserts - Loaded {len(df)} inserts')

    # Waterfalls
    name = '.'.join(basename(input_path).split('.')[:-1])
    plot_waterfalls_processed(df, motif_prim, join(output_path, name))

    print(f'{datetime.now()} - STRAT Plot Inserts - End')


if __name__ == "__main__":
    main()
