# STRAT

Short tandem repeats analysis tool (STRAT).

## 1. Setup and usage

STRAT runs on Linux only. On Windows, use WSL (Ubuntu).

```
cd ~/repositories
git clone https://github.com/vladimirtomic/strat.git
```

### 1.1 Python environment

STRAT needs Python 3.14 and the libraries in `requirements.txt`. Either install them in an environment of your own:

```
cd ~/repositories/strat
pip install -r requirements.txt
```

or use the docker image, which includes both:

```
cd ~/repositories/strat
docker build -t strat:latest -f dockerfiles/strat/Dockerfile .
```

```
docker run \
--rm \
-it \
-v ~/repositories/strat/:/opt/repositories/strat/ \
-v ~/data/:/opt/data/ \
strat:latest
```

The paths in the examples below are the ones inside this container. Without docker, use your own paths.

### 1.2 Run the pipeline

`pipeline.sh` runs all steps for one dataset (ex. one barcode). All settings are environment variables. Set the ones shared by all datasets first:

```
export STRAT_DIR=/opt/repositories/strat
export OUT_DIR=/opt/data/output/my_run

export CALLER=hac
export TOLERANCE='{e<=5}'
export CORES=6

export PREFIX=AGAAAGAAATGGTCTGTGATCCCCC
export SUFFIX=CATTCCCGGCTACAAGGACCCTTCG
export MOTIF_PRIM=CAG
export MOTIF_SCND=CAG

export ERROR_FWD=CAA
export ERROR_REV=CTC
export INTERRUPT=CGG
```

Then run one dataset:

```
export DATASET=barcode16
export FASTQ_DIR=/opt/data/input/my_run/fastq_pass/$DATASET
bash "$STRAT_DIR/pipeline.sh"
```

or several, one after another:

```
for DATASET in barcode16 barcode17; do
    export DATASET FASTQ_DIR=/opt/data/input/my_run/fastq_pass/$DATASET
    bash "$STRAT_DIR/pipeline.sh"
done
```

| Variable | Meaning | Example (DMPK) |
|---|---|---|
| `STRAT_DIR` | Root folder of this repository | `/opt/repositories/strat` |
| `FASTQ_DIR` | Folder with the FASTQ(.GZ) files of the dataset, only read, never written to | `/opt/data/input/my_run/fastq_pass/barcode16` |
| `OUT_DIR` | Output folder, created if needed | `/opt/data/output/my_run` |
| `DATASET` | Dataset name, used to name the output files | `barcode16` |
| `CALLER` | Basecaller name, used to name the output files | `hac` |
| `PREFIX`, `SUFFIX` | Sequences right before and after the repeat, in forward orientation | see above |
| `TOLERANCE` | Errors allowed in each of them, as a `regex` pattern | `{e<=5}` |
| `CORES` | CPU cores for the prepare step, which uses one core per FASTQ file | `6` |
| `MOTIF_PRIM`, `MOTIF_SCND` | Repeat motifs at the 5' and 3' end of the insert, the same if there is only one | `CAG`, `CAG` |
| `ERROR_FWD`, `ERROR_REV` | Most common misreading of the motif in forward and reverse reads, as sequenced, only for plotting | `CAA`, `CTC` |
| `INTERRUPT` | Interrupt of the repeat, in forward orientation, only for plotting | `CGG` |

- All variables are required. The pipeline checks them, the scripts and the input folder before it starts, and stops if a step fails.
- Running the same `DATASET` and `CALLER` again overwrites their earlier results.
- The older `cases*.sh` scripts do not set all of these variables yet, so they stop at this check.

### 1.3 Steps and output

| Step | Script | Output, in `$OUT_DIR` |
|---|---|---|
| Prepare: find reads with both flanks | `strat_prepare.py` | `prepare/$DATASET.$CALLER/*.ontarget.tsv`, one per FASTQ file |
| Merge | `cat` | `workdir/$DATASET.$CALLER.ontarget.tsv` |
| Process: clean and align the inserts, build consensus | `strat_process.py` | `workdir/$DATASET.$CALLER.ontarget.processed*.tsv` |
| Plot reads | `strat_plot_reads.py` | `plots/$DATASET.$CALLER.ontarget.reads.wtrf.png` |
| Plot inserts | `strat_plot_inserts.py` | `plots/$DATASET.$CALLER.ontarget.processed.wtrf.50.png` and `.51.png` |
| Plot length distributions | `strat_plot_distributions.py` | `plots/$DATASET.$CALLER.ontarget.processed.dist.50.png` and `.51.png` |

- `.50.png` has the inserts of up to 50 motifs, `.51.png` the longer ones. A plot is skipped if it has no inserts.
- Log and error messages of each script are in `workdir/$DATASET.$CALLER.<script>.std.out` and `.std.err`.
- Each script can also be run on its own, `--help` lists its parameters.

Colors in the reads plot (reads as sequenced):

- Motif - light blue in forward reads, light red in reverse reads
- Most common misreading - dim blue in forward reads, dim red in reverse reads
- Interrupt - green
- Flanks of on-target reads - white
- Everything else - dark grey

Colors in the inserts plots (forward orientation). Bases that match the motif are black, the others are:

- A - green
- C - blue
- G - yellow
- T - red
- DEL - white

### 1.4 Basecall a random selection of reads again (optional)

`strat_basecall.py` selects random reads of one dataset, basecalls them again from the POD5 files with another Dorado model, and also saves the original version of the same reads, to compare the two. It needs Dorado and a downloaded model, which are not part of the docker image.

Set up [Dorado](https://github.com/nanoporetech/dorado) once (Linux x64, the download is about 3.5 GB):

```
cd ~
curl -O https://cdn.oxfordnanoportal.com/software/analysis/dorado-2.2.0-linux-x64.tar.gz
tar -xzf dorado-2.2.0-linux-x64.tar.gz
~/dorado-2.2.0-linux-x64/bin/dorado --version
```

Download a model that matches the chemistry of the run, here HAC v6.0.0 for R10.4.1 (`dorado download --list-yaml` lists all of them):

```
mkdir -p ~/dorado_models
~/dorado-2.2.0-linux-x64/bin/dorado download \
--model dna_r10.4.1_e8.2_400bps_hac@v6.0.0 \
--models-directory ~/dorado_models
```

Select the reads and basecall them:

```
python "$STRAT_DIR/scripts/strat_basecall.py" \
--dataset barcode16 \
--caller hac6 \
--caller_orig hac \
--reads 1000 \
--seed 1 \
--batchsize 4 \
--dorado_path ~/dorado-2.2.0-linux-x64/bin/dorado \
--model_path ~/dorado_models/dna_r10.4.1_e8.2_400bps_hac@v6.0.0 \
--fastq_path /opt/data/input/my_run/fastq_pass/barcode16 \
--pod5_path /opt/data/input/my_run/pod5 \
--output_path "$OUT_DIR/basecall"
```

Then run the pipeline on both versions:

```
export DATASET=barcode16.n1000
for CALLER in hac hac6; do
    export CALLER FASTQ_DIR="$OUT_DIR/basecall/$DATASET.$CALLER"
    bash "$STRAT_DIR/pipeline.sh"
done
```

- With a GPU, use `--batchsize 0` to let Dorado choose. Without one, 1,000 reads took about an hour on a laptop with 8 cores.
- The same seed selects the same reads, so several callers can be compared on them.

### 1.5 Notebooks

```
docker run \
--rm \
-it \
-p 8888:8888 \
-v ~/repositories/strat/:/opt/repositories/strat/ \
-v ~/data/:/opt/data/ \
strat:latest
```

```
jupyter notebook --ip 0.0.0.0 --port 8888 --no-browser --allow-root
```

## 2. Read architecture (DMPK)

This section is only for the DMPK (DM1) amplicon, other loci have different left and right sequences. Based on one dataset, 20260723_MD_GC1-2-4_20bc: native barcoding kit SQK-NBD114-24, barcode trimming off. Reads are idealized, lengths are in bases.

The dataset has two amplicons. They share the first primer and differ in the second, so only the right sequence is different: 35 bases in the short amplicon, 140 in the long one. Prefix and suffix are the same, so STRAT runs with the same parameters on both.

### 2.1 Primer pair per barcode

| Pair | Short amplicon (DM101 + DM102) | Long amplicon (DM101 + DMxxx) |
|---|---|---|
| 1 | barcode01 | barcode02 |
| 2 | barcode03 | barcode04 |
| 3 | barcode05 | barcode06 |
| 4 | barcode07 | barcode11 |
| 5 | barcode12 | barcode13 |
| 6 | barcode14 | barcode15 |
| 7 | barcode16 | barcode17 |
| 8 | barcode18 | barcode19 |
| 9 | barcode20 | barcode21 |

- DMxxx is a placeholder name. The lab confirmed its sequence, but not its name yet, possibly DM104 (see 2.4).
- The amplicon of each barcode is worked out from the sequence right after the suffix. In each barcode, over 99% of the reads where it could be recognized agree.
- The pairs are grouped by matching insert lengths, to be confirmed against the sample sheet.
- barcode22 and barcode23 have too few on-target reads to tell.

### 2.2 Short amplicon (DM101 + DM102)

Example with barcode 16 (NB16).

![DMPK read architecture, short amplicon, forward and reverse](docs/dmpk_read_architecture.svg)

#### 2.2.1 Forward read, as sequenced

```
adapter (28) - barcode (40) - left sequence (77) - CAG insert (variable) - right sequence (35) - barcode (40) - adapter (~9)
```

| Element | Length | Sequence |
|---|---|---|
| Adapter | 28 | `CCTGTACTTCGTTCAGTTACGTATTGCT` |
| Barcode NB16 | 40 | `AAGGTTAACGTCAACTGACAGTGGTTCGTACTCAGCACCT` |
| Left sequence, ends with the prefix | 77 | `CTTCCCAGGCCTGCAGTTTGCCCATCCACGTCAGGGCCTCAGCCTGGCCGAAAGAAAGAAATGGTCTGTGATCCCCC` |
| Insert | variable | `(CAG)n` |
| Right sequence, starts with the suffix | 35 | `CATTCCCGGCTACAAGGACCCTTCGAGCCCCGTTC` |
| Barcode NB16, reverse complement | 40 | `AGGTGCTGAGTACGAACCACTGTCAGTTGACGTTAACCTT` |
| Adapter, reverse complement | ~9 of 28 | `AGCAATACGTAACTGAACGAAGTACAGG` |

#### 2.2.2 Reverse read, as sequenced

```
adapter (28) - barcode (40) - right sequence (35) - CTG insert (variable) - left sequence (77) - barcode (40) - adapter (~9)
```

| Element | Length | Sequence |
|---|---|---|
| Adapter | 28 | `CCTGTACTTCGTTCAGTTACGTATTGCT` |
| Barcode NB16 | 40 | `AAGGTTAACGTCAACTGACAGTGGTTCGTACTCAGCACCT` |
| Right sequence, reverse complement | 35 | `GAACGGGGCTCGAAGGGTCCTTGTAGCCGGGAATG` |
| Insert | variable | `(CTG)n` |
| Left sequence, reverse complement | 77 | `GGGGGATCACAGACCATTTCTTTCTTTCGGCCAGGCTGAGGCCCTGACGTGGATGGGCAAACTGCAGGCCTGGGAAG` |
| Barcode NB16, reverse complement | 40 | `AGGTGCTGAGTACGAACCACTGTCAGTTGACGTTAACCTT` |
| Adapter, reverse complement | ~9 of 28 | `AGCAATACGTAACTGAACGAAGTACAGG` |

### 2.3 Long amplicon (DM101 + DMxxx)

Example with barcode 17 (NB17).

![DMPK read architecture, long amplicon, forward and reverse](docs/dmpk_read_architecture_long.svg)

#### 2.3.1 Forward read, as sequenced

```
adapter (28) - barcode (40) - left sequence (77) - CAG insert (variable) - right sequence (140) - barcode (40) - adapter (~9)
```

| Element | Length | Sequence |
|---|---|---|
| Adapter | 28 | `CCTGTACTTCGTTCAGTTACGTATTGCT` |
| Barcode NB17 | 40 | `AAGGTTAAACCCTCCAGGAAAGTACCTCTGATCAGCACCT` |
| Left sequence, ends with the prefix | 77 | `CTTCCCAGGCCTGCAGTTTGCCCATCCACGTCAGGGCCTCAGCCTGGCCGAAAGAAAGAAATGGTCTGTGATCCCCC` |
| Insert | variable | `(CAG)n` |
| Right sequence, starts with the suffix | 140 | `CATTCCCGGCTACAAGGACCCTTCGAGCCCCGTTCGCCGGCCGCGGACCCGGCCCCTCCCTCCCCGGCCGCTAGGGGGCGGGCCCGGATCACAGGACTGGAGCTGGGCGGAGACCCACGCTCGGAGCGGTTGTGAACTGG` |
| Barcode NB17, reverse complement | 40 | `AGGTGCTGATCAGAGGTACTTTCCTGGAGGGTTTAACCTT` |
| Adapter, reverse complement | ~9 of 28 | `AGCAATACGTAACTGAACGAAGTACAGG` |

#### 2.3.2 Reverse read, as sequenced

```
adapter (28) - barcode (40) - right sequence (140) - CTG insert (variable) - left sequence (77) - barcode (40) - adapter (~9)
```

| Element | Length | Sequence |
|---|---|---|
| Adapter | 28 | `CCTGTACTTCGTTCAGTTACGTATTGCT` |
| Barcode NB17 | 40 | `AAGGTTAAACCCTCCAGGAAAGTACCTCTGATCAGCACCT` |
| Right sequence, reverse complement | 140 | `CCAGTTCACAACCGCTCCGAGCGTGGGTCTCCGCCCAGCTCCAGTCCTGTGATCCGGGCCCGCCCCCTAGCGGCCGGGGAGGGAGGGGCCGGGTCCGCGGCCGGCGAACGGGGCTCGAAGGGTCCTTGTAGCCGGGAATG` |
| Insert | variable | `(CTG)n` |
| Left sequence, reverse complement | 77 | `GGGGGATCACAGACCATTTCTTTCTTTCGGCCAGGCTGAGGCCCTGACGTGGATGGGCAAACTGCAGGCCTGGGAAG` |
| Barcode NB17, reverse complement | 40 | `AGGTGCTGATCAGAGGTACTTTCCTGGAGGGTTTAACCTT` |
| Adapter, reverse complement | ~9 of 28 | `AGCAATACGTAACTGAACGAAGTACAGG` |

### 2.4 Primers

In the short amplicon, the ends of the DMPK sequence in the reads match the published primer pair DM101 and DM102 ([Singh et al., 2014](https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2014.00094/full)). The long amplicon starts with DM101 as well, but ends with another primer, called DMxxx here. The sequence of DMxxx is confirmed by the lab. DM101 and DM102 are worked out from the reads, to be confirmed against the PCR protocol.

| Primer | Length | Sequence (5' to 3') | Position |
|---|---|---|---|
| DM101 | 26 | `CTTCCCAGGCCTGCAGTTTGCCCATC` | Start of the left sequence, both amplicons |
| DM102 | 27 | `GAACGGGGCTCGAAGGGTCCTTGTAGC` | End of the right sequence in the short amplicon, as its reverse complement |
| DMxxx | 25 | `CCAGTTCACAACCGCTCCGAGCGTG` | End of the right sequence in the long amplicon, as its reverse complement |

- DM102 covers 27 of the 35 bases of the right sequence, including 17 of the 25 suffix bases. DMxxx is outside the suffix.
- The reads show where DMxxx starts, right after the barcode, but not where it ends, because they continue into the gene without a break. Its length of 25 bases comes from the lab.
- The closest published primer found is `CAGTTCACAACCGCTCCGAGC` ([Frontiers in Neuroscience, 2021](https://www.frontiersin.org/journals/neuroscience/articles/10.3389/fnins.2021.686735/full)), which is DMxxx without its first `C` and its last `GTG`.

### 2.5 Notes

- Everything except the insert adds up to about 235 bases in the short amplicon and about 340 in the long one, including a few extra bases, mostly T, before the first adapter.
- The last adapter is cut short, because the read ends there: only about the first 9 bases of the sequence in the table are present.
- Barcode is 8 fixed bases (`AAGGTTAA`), 24 bases specific to the barcode (NB16 is `CGTCAACTGACAGTGGTTCGTACT`, NB17 is `ACCCTCCAGGAAAGTACCTCTGAT`) and 8 fixed bases (`CAGCACCT`).
- Prefix is `AGAAAGAAATGGTCTGTGATCCCCC` (25), suffix is `CATTCCCGGCTACAAGGACCCTTCG` (25), both in forward nucleotides.
- In hg38, left sequence to right sequence is chr19:45,770,128-45,770,299 in the short amplicon and chr19:45,770,128-45,770,404 in the long one, with the repeat (20 CAGs) at chr19:45,770,205-45,770,264. The FASTA forward direction reads CAG, the DMPK gene is on the reverse strand (CTG).
