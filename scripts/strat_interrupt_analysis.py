import argparse
from datetime import datetime
from os.path import isfile, join

import matplotlib.pyplot as plt
import matplotlib.ticker as plticker
import pandas as pd
import seaborn as sns

import common


COLORS = {
    '6': '#7777FF',  # light blue
    '5': '#5555FF',  # blue
    '4': '#FF5555',  # red
    '3': '#FF7777',  # light red
    '0': '#FFFFFF',  # white
    '_': '#333333',  # dark grey
}


def parse_arguments():
    parser = argparse.ArgumentParser(description='STRAT Interrupts - Short Tandem Repeat Analysis Tool - interrupt analysis on on-target reads from processed TSV files')
    
    # Define string parameters
    parser.add_argument('--motif', type=str, required=True, help='Repeat region motif (ex. "CAG")')
    parser.add_argument('--interrupt', type=str, required=True, help='Repeat region interrupt (ex. "CGG")')
    parser.add_argument('--threshold', type=float, required=True, help='Proportion threshold (ex. 0.05)')
    parser.add_argument('--input_path', type=str, required=True, help='Path to input on-target processed file (ex. "/data/sample.ontarget.processed.tsv")')
    parser.add_argument('--output_path', type=str, required=True, help='Path to directory to store output files (ex. "/data/outputs/")')
    
    return parser


def load_processed(path):
    return common.load_tsv(path)


def plot_waterfall_processed(df, motif, col_len, col_seq, stretch, grid, output_path):
    width = min(1500, df[col_len].max())
    
    cond = df['direction'] == 'fwd'
    # fwd = df[cond][[col_seq, col_len]].sort_values([col_len, col_seq], ascending=[True, True]).reset_index()
    # fwd = df[cond][[col_seq, col_len]].sort_values([col_seq, col_len], ascending=[True, True]).reset_index()
    fwd = df[cond][[col_seq, col_len, 'abundance']].sort_values(['abundance', col_seq, col_len], ascending=[True, True, True]).reset_index()

    cond = df['direction'] == 'rev'
    # rev = df[cond][[col_seq, col_len]].sort_values([col_len, col_seq], ascending=[False, False]).reset_index()
    # rev = df[cond][[col_seq, col_len]].sort_values([col_seq, col_len], ascending=[False, False]).reset_index()
    rev = df[cond][[col_seq, col_len, 'abundance']].sort_values(['abundance', col_seq, col_len], ascending=[False, False, False]).reset_index()

    fwd = list(fwd[col_seq])
    rev = list(rev[col_seq])
    inss = fwd + [width*'I'] + rev

    width = (width)*stretch+stretch
    height = len(inss)
    image = common.Image.new('RGB', (width, height), 'grey')
    draw = common.ImageDraw.Draw(image)
    bottom = 0
    for i, seq in enumerate(inss):
        y = i
        # for j, n in enumerate(reversed(seq)):
        for j, n in enumerate(seq):
            x = j + 1
            N = motif[j%3]
            if n == N:
                color = 'black'
            else:
                color = common.COLORS[n]
            draw.line([(stretch*x, y), (stretch*x, y+1)], width=stretch, fill=color)

    for i in range(width):
        y = stretch*i+stretch//2
        if i % 3 == 0:
            draw.line([(y, 0), (y, height)], width=grid, fill='#AAAAAA')

        if i % 30 == 0:
            draw.line([(y, 0), (y, height)], width=grid, fill='white')

        if i % 300 == 0:
            draw.line([(y, 0), (y, height)], width=grid, fill='black')

    image.save(output_path)


def plot_waterfalls_processed(df, motif, output_path, col_seq='ins_ext_aln'):
    col_len = 'len_' + col_seq

    cond = df[col_len] <= 150
    if len(df[cond]) > 0:
        df_sampled = df[cond].sample(n=min([4000, len(df[cond])]), replace=False, random_state=42)
        output_path_50 = f'{output_path}.wtrf.50.png'
        plot_waterfall_processed(df_sampled, motif, col_len, col_seq, 15, 2, output_path_50)

    cond = df[col_len] > 150
    if len(df[cond]) > 0:
        df_sampled = df[cond].sample(n=min([4000, len(df[cond])]), replace=False, random_state=42)
        output_path_51 = f'{output_path}.wtrf.51.png'
        plot_waterfall_processed(df_sampled, motif, col_len, col_seq, 7, 1, output_path_51)


def dumbdown(ins, motif, interrupt, limit):
    temp = '-'.join(['|'.join(['-'*(len(el2)//3) for el2 in el1.split(interrupt)]) for el1 in ins.split(motif)])[:limit]
    # len(temp.split('|')[0])
    prefix = len(temp.split('|')[0])
    essence = '|' + '|'.join(temp.split('|')[1:-1]) + '|'
    return pd.Series({
        'prefix': prefix,
        'essence': essence,
    })


def simplify(ins, motif, interrupt):
    temp = '-'.join(['|'.join(['-'*(len(el2)//3) for el2 in el1.split(interrupt)]) for el1 in ins.split(motif)])
    return temp


def polish(ins, first_interrupt):
    displacement = 0
    try:
        displacement = ins.index('|') - first_interrupt
    except Exception as e:
        pass
    if displacement > 0:
        return ins[displacement:]
    elif displacement < 0:
        return ('III' * abs(displacement)) + ins
    return ins


def restore(ins, motif, interrupt, prefix, prefix_max):
    displacement = prefix_max - prefix
    pref = 'III' * displacement
    return (pref + ins).replace('|', interrupt).replace('-', motif)


def main():
    # Parse the command-line arguments
    args = parse_arguments().parse_args()

    # Access the values of the parameters
    motif = args.motif
    interrupt = args.interrupt
    threshold = args.threshold
    input_path = args.input_path
    output_path = args.output_path

    # Log provided parameters
    print(f'motif: {motif}')
    print(f'interrupt: {interrupt}')
    print(f'threshold: {threshold}')
    print(f'input_path: {input_path}')
    print(f'output_path: {output_path}')

    print(f'{datetime.now()} - STRAT Interrupt - Start')

    df_processed = load_processed(input_path)
    df_processed = pd.concat([
        df_processed,
        df_processed.apply(lambda x: dumbdown(x['ins_ext_aln'], motif, interrupt, 50), axis=1)
    ], axis=1)

    # df_processed['prefix_max'] = df_processed.groupby('essence')['prefix'].transform('max')
    df_processed['prefix_max'] = df_processed['prefix'].max()

    df_processed['ins_ext_aln_sim'] = df_processed.apply(lambda x: simplify(x['ins_ext_aln'], motif, interrupt), axis=1)
    df_processed['ins_ext_aln_pol'] = df_processed.apply(lambda x: restore(
        x['ins_ext_aln_sim'],
        motif,
        interrupt,
        x['prefix'],
        x['prefix_max'],
    ), axis=1)
    df_processed['len_ins_ext_aln_pol'] = df_processed.apply(lambda x: len(x['ins_ext_aln_pol']), axis=1)

    df_processed['abundance'] = df_processed.groupby('essence')['essence'].transform('count')
    df_processed['proportion'] = df_processed['abundance'] / len(df_processed)

    output_essence = f'{output_path}.essence.tsv'
    df_processed.groupby([
        'essence', 'abundance', 'proportion'
    ]).count().reset_index()[[
        'essence', 'abundance', 'proportion'
    ]].sort_values('abundance', ascending=False).to_csv(
        output_essence, sep='\t', index=False
    )

    cond = df_processed['proportion'] > threshold
    cond &= df_processed['essence'] != '||'
    # Waterfalls
    plot_waterfalls_processed(df_processed[cond], motif, output_path, col_seq='ins_ext_aln_pol')

    print(f'{datetime.now()} - STRAT Interrupt - End')

if __name__ == "__main__":
    main()
