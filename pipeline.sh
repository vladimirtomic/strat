#!/usr/bin/env bash
# STRAT pipeline for one dataset: prepare -> merge -> process -> plot.
# Expects (set by the cases*.sh scripts):
#   Paths:      STRAT_DIR (repo root), FASTQ_DIR (folder with the input FASTQ files), OUT_DIR (output root)
#   Names:      DATASET, CALLER (used to name the output files)
#   Parameters: PREFIX, SUFFIX, TOLERANCE, CORES, MOTIF_PRIM, MOTIF_SCND
#   Plotting:   ERROR_FWD, ERROR_REV (most common misreading of the motif in forward and reverse reads, as sequenced),
#               INTERRUPT (in forward orientation)
#
# Folder paths are given without a trailing "/" (one is tolerated) and joined with "/" here.
#
# Folders used:
#   $STRAT_DIR/scripts                        strat_prepare.py, strat_process.py, strat_plot_*.py
#   $FASTQ_DIR                                input FASTQ(.GZ) files, only read, never written to
#   $OUT_DIR/prepare/$DATASET.$CALLER         per-FASTQ output of strat_prepare.py
#   $OUT_DIR/workdir                          merged TSV, strat_process.py output, logs
#   $OUT_DIR/plots                            plots

# ---------- Preflight ----------

# 1. All required environment variables are set and non-empty
missing=()
for var in STRAT_DIR FASTQ_DIR OUT_DIR DATASET CALLER PREFIX SUFFIX TOLERANCE CORES MOTIF_PRIM MOTIF_SCND ERROR_FWD ERROR_REV INTERRUPT; do
    [ -n "${!var:-}" ] || missing+=("$var")
done
if [ ${#missing[@]} -gt 0 ]; then
    echo "pipeline.sh: missing environment variables: ${missing[*]}" >&2
    exit 1
fi

SCRIPTS_DIR="${STRAT_DIR%/}/scripts"
FASTQ_DIR="${FASTQ_DIR%/}"
PREPARE_DIR="${OUT_DIR%/}/prepare/$DATASET.$CALLER"
WORKDIR="${OUT_DIR%/}/workdir"
PLOTS_DIR="${OUT_DIR%/}/plots"

# 2. Scripts exist
for script in strat_prepare.py strat_process.py strat_plot_reads.py strat_plot_inserts.py strat_plot_distributions.py; do
    if [ ! -f "$SCRIPTS_DIR/$script" ]; then
        echo "pipeline.sh: script not found: $SCRIPTS_DIR/$script" >&2
        exit 1
    fi
done

# 3. Input folder exists and holds FASTQ files (same rule as strat_prepare.py: a file with "fastq" in its name)
if [ ! -d "$FASTQ_DIR" ]; then
    echo "pipeline.sh: $DATASET/$CALLER: input folder not found: $FASTQ_DIR" >&2
    exit 1
fi
if ! find "$FASTQ_DIR" -maxdepth 1 -type f -name '*fastq*' | grep -q .; then
    echo "pipeline.sh: $DATASET/$CALLER: no FASTQ files in $FASTQ_DIR" >&2
    exit 1
fi

# 4. Output folders exist
mkdir -p "$PREPARE_DIR" "$WORKDIR" "$PLOTS_DIR" || exit 1

# 5. Remove prepare output from earlier runs, so the merge step only picks up this run's files
rm -f "$PREPARE_DIR"/*.ontarget.tsv

echo "pipeline.sh: $DATASET/$CALLER: preflight OK"

# ---------- Pipeline ----------

python "$SCRIPTS_DIR/strat_prepare.py" \
--prefix "$PREFIX" \
--suffix "$SUFFIX" \
--tolerance "$TOLERANCE" \
--cores "$CORES" \
--input_path "$FASTQ_DIR" \
--output_path "$PREPARE_DIR" \
1> "$WORKDIR/$DATASET.$CALLER.strat_prepare.std.out" \
2> "$WORKDIR/$DATASET.$CALLER.strat_prepare.std.err"

if [ $? -ne 0 ]; then
    echo "pipeline.sh: $DATASET/$CALLER: strat_prepare.py failed, see $WORKDIR/$DATASET.$CALLER.strat_prepare.std.err" >&2
    exit 1
fi

cat "$PREPARE_DIR"/*.ontarget.tsv 1> "$WORKDIR/$DATASET.$CALLER.ontarget.tsv"

python "$SCRIPTS_DIR/strat_process.py" \
--motif_prim "$MOTIF_PRIM" \
--motif_scnd "$MOTIF_SCND" \
--threshold '1' \
--input_path "$WORKDIR/$DATASET.$CALLER.ontarget.tsv" \
--output_path "$WORKDIR" \
1> "$WORKDIR/$DATASET.$CALLER.strat_process.std.out" \
2> "$WORKDIR/$DATASET.$CALLER.strat_process.std.err"

if [ $? -ne 0 ]; then
    echo "pipeline.sh: $DATASET/$CALLER: strat_process.py failed, see $WORKDIR/$DATASET.$CALLER.strat_process.std.err" >&2
    exit 1
fi

python "$SCRIPTS_DIR/strat_plot_reads.py" \
--motif_prim "$MOTIF_PRIM" \
--error_fwd "$ERROR_FWD" \
--error_rev "$ERROR_REV" \
--interrupt "$INTERRUPT" \
--input_path "$FASTQ_DIR" \
--ontarget_path "$WORKDIR/$DATASET.$CALLER.ontarget.tsv" \
--output_path "$PLOTS_DIR" \
1> "$WORKDIR/$DATASET.$CALLER.strat_plot_reads.std.out" \
2> "$WORKDIR/$DATASET.$CALLER.strat_plot_reads.std.err"

if [ $? -ne 0 ]; then
    echo "pipeline.sh: $DATASET/$CALLER: strat_plot_reads.py failed, see $WORKDIR/$DATASET.$CALLER.strat_plot_reads.std.err" >&2
    exit 1
fi

python "$SCRIPTS_DIR/strat_plot_inserts.py" \
--motif_prim "$MOTIF_PRIM" \
--input_path "$WORKDIR/$DATASET.$CALLER.ontarget.processed.tsv" \
--output_path "$PLOTS_DIR" \
1> "$WORKDIR/$DATASET.$CALLER.strat_plot_inserts.std.out" \
2> "$WORKDIR/$DATASET.$CALLER.strat_plot_inserts.std.err"

if [ $? -ne 0 ]; then
    echo "pipeline.sh: $DATASET/$CALLER: strat_plot_inserts.py failed, see $WORKDIR/$DATASET.$CALLER.strat_plot_inserts.std.err" >&2
    exit 1
fi

python "$SCRIPTS_DIR/strat_plot_distributions.py" \
--motif_prim "$MOTIF_PRIM" \
--input_path "$WORKDIR/$DATASET.$CALLER.ontarget.processed.tsv" \
--output_path "$PLOTS_DIR" \
1> "$WORKDIR/$DATASET.$CALLER.strat_plot_distributions.std.out" \
2> "$WORKDIR/$DATASET.$CALLER.strat_plot_distributions.std.err"

if [ $? -ne 0 ]; then
    echo "pipeline.sh: $DATASET/$CALLER: strat_plot_distributions.py failed, see $WORKDIR/$DATASET.$CALLER.strat_plot_distributions.std.err" >&2
    exit 1
fi

echo "pipeline.sh: $DATASET/$CALLER: done"
