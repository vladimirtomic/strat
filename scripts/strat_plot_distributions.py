import argparse
from datetime import datetime
from os.path import basename, join

import common


COLORS = {
    'fwd': '#257DE0',  # blue
    'rev': '#F47230',  # orange
}

NAMES = {
    'fwd': 'Forward',
    'rev': 'Reverse',
}

COLOR_TEXT = '#191919'
COLOR_AXIS = '#666666'
COLOR_GRID = '#E7E7E7'

MAX_SHORT = 50  # longest insert in the short plot, in motifs, same split as in STRAT Plot Inserts
BIN_LONG = 10  # bar width in the long plot, in motifs


def parse_arguments():
    parser = argparse.ArgumentParser(description='STRAT Plot Distributions - Short Tandem Repeat Analysis Tool - length distributions of processed inserts, in motifs')

    # Define string parameters
    parser.add_argument('--motif_prim', type=str, required=True, help="Primary 5' repeat region motif (ex. 'CAG')")
    parser.add_argument('--input_path', type=str, required=True, help='Path to TSV file containing processed output of STRAT Process (ex. "/data/workdir/bc3_1.guppy.ontarget.processed.tsv")')
    parser.add_argument('--output_path', type=str, required=True, help='Path to directory to store output files (ex. "/data/outputs")')

    return parser


def plot_distribution(df, col_cnt, bin_size, width, title, xlabel, output_path):
    fig, ax = common.plt.subplots(figsize=(12, 6.5), dpi=150)

    # Forward above the axis, reverse below
    for direction, sign in zip(common.DIRECTIONS, [1, -1]):
        cnts = df[df['direction'] == direction][col_cnt]
        # First motif count of each bar (ex. 51 for 51-60)
        bins = ((cnts - 1) // bin_size * bin_size + 1).value_counts().sort_index()
        xs = bins.index + (bin_size - 1) / 2
        ax.bar(xs, sign * bins.values, width=0.84*bin_size, color=COLORS[direction], label=f'{NAMES[direction]} (n = {len(cnts):,})', zorder=2)

        # Counts are written on the bars only when each bar is a single motif count
        if bin_size == 1:
            for x, n in zip(xs, bins.values):
                ax.annotate(f'{n}', (x, sign * n), xytext=(0, 4 * sign), textcoords='offset points', ha='center', va='bottom' if sign > 0 else 'top', fontsize=8, color=COLOR_TEXT)

    # Same scale above and below the axis
    height = 1.06 * max(abs(y) for y in ax.get_ylim())
    ax.set_ylim(-height, height)
    ax.set_xlim(0, width + bin_size)
    ax.axhline(0, color=COLOR_AXIS, linewidth=1, zorder=3)

    ax.xaxis.set_major_locator(common.plticker.MaxNLocator(nbins=25, steps=[1, 2, 5, 10], integer=True))
    ax.yaxis.set_major_locator(common.plticker.MaxNLocator(nbins=8, integer=True))
    ax.yaxis.set_major_formatter(common.plticker.FuncFormatter(lambda y, _: f'{abs(y):,.0f}'))
    ax.grid(axis='y', color=COLOR_GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(colors=COLOR_AXIS, length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)

    ax.set_title(title, loc='left', color=COLOR_TEXT, fontsize=14, pad=14)
    ax.set_xlabel(xlabel, color=COLOR_AXIS, fontsize=11)
    ax.set_ylabel('Inserts (forward above, reverse below)', color=COLOR_AXIS, fontsize=11)
    ax.legend(loc='upper right', labelcolor=COLOR_AXIS, facecolor='white', edgecolor='none', framealpha=1, fontsize=11)

    fig.tight_layout()
    fig.savefig(output_path)
    common.plt.close(fig)


def plot_distributions(df, motif, name, output_path, col_seq='ins_ext_aln'):
    col_len = 'len_' + col_seq
    col_cnt = 'cnt_' + col_seq
    df[col_cnt] = df[col_len] // len(motif)
    xlabel = f'{motif}s per insert ({col_seq} length / {len(motif)})'

    cond = df[col_cnt] <= MAX_SHORT
    if len(df[cond]) > 0:
        output_path_50 = f'{output_path}.dist.50.png'
        plot_distribution(df[cond], col_cnt, 1, MAX_SHORT, f'{name}: inserts of up to {MAX_SHORT} {motif}s', xlabel, output_path_50)
        print(f'{datetime.now()} - STRAT Plot Distributions - Plotted {len(df[cond])} inserts to {output_path_50}')

    cond = df[col_cnt] > MAX_SHORT
    if len(df[cond]) > 0:
        output_path_51 = f'{output_path}.dist.51.png'
        plot_distribution(df[cond], col_cnt, BIN_LONG, df[cond][col_cnt].max(), f'{name}: inserts of more than {MAX_SHORT} {motif}s', f'{xlabel}, bars of {BIN_LONG} {motif}s', output_path_51)
        print(f'{datetime.now()} - STRAT Plot Distributions - Plotted {len(df[cond])} inserts to {output_path_51}')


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

    print(f'{datetime.now()} - STRAT Plot Distributions - Start')

    # Load processed inserts
    df = common.load_tsv(input_path)
    print(f'{datetime.now()} - STRAT Plot Distributions - Loaded {len(df)} inserts')

    # Distributions
    name = '.'.join(basename(input_path).split('.')[:-1])
    plot_distributions(df, motif_prim, name, join(output_path, name))

    print(f'{datetime.now()} - STRAT Plot Distributions - End')


if __name__ == "__main__":
    main()
