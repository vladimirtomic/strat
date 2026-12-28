# STRAT

Short tandem repeats analysis tool (STRAT).

- A - green
- C - blue
- G - yellow
- T - red
- DEL - white

## 1. Setup

```
cd ~/repositories
git clone https://github.com/vladimirtomic/strat.git
```

### 1.1 Build STRAT docker image

```
cd ~/repositories/strat
docker build -t strat:latest -f dockerfiles/strat/Dockerfile .
```

### 1.2 Run STRAT docker container for notebooks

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

### 1.3 Run STRAT docker container to execute scripts

```
docker run \
--rm \
-it \
-v ~/repositories/strat/:/opt/repositories/strat/ \
-v ~/data/:/opt/data/ \
strat:latest
```

#### 1.3.1 Execute STRAT prepare script

```
python /opt/repositories/strat/scripts/strat_prepare.py \
--prefix 'AGAAAGAAATGGTCTGTGATCCCCC' \
--suffix 'CATTCCCGGCTACAAGGACCCTTCG' \
--tolerance '{e<=5}' \
--cores 2 \
--input_path '/opt/data/bc3_1/fastq/guppy/' \
--output_path '/opt/data/bc3_1/output/guppy/'
```

#### 1.3.2 Merge results of STRAT prepare

```
cat /opt/data/bc3_1/output/guppy/*.ontarget.tsv 1> /opt/data/workdir/bc3_1.guppy.ontarget.tsv
```

#### 1.3.3 Execute STRAT process script

```
python /opt/repositories/strat/scripts/strat_process.py \
--motif_prim 'CAG' \
--motif_scnd 'CAG' \
--threshold '1' \
--input_path '/opt/data/workdir/bc3_1.guppy.ontarget.tsv' \
--output_path '/opt/data/workdir/' \
1> /opt/data/workdir/bc3_1.guppy.std.out \
2> /opt/data/workdir/bc3_1.guppy.std.err
```

## 2. Read architecture (DMPK)

This section is only for the DMPK (DM1) amplicon, other loci have different left and right sequences. Based on one dataset: native barcoding kit SQK-NBD114-24, barcode trimming off, checked on barcode 16 (NB16). Reads are idealized, lengths are in bases.

![DMPK read architecture, forward and reverse](docs/dmpk_read_architecture.svg)

### 2.1 Forward read, as sequenced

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

### 2.2 Reverse read, as sequenced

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

### 2.3 Primers

The ends of the DMPK sequence in the reads match the published primer pair DM101 and DM102 ([Singh et al., 2014](https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2014.00094/full)). This is worked out from the reads, to be confirmed against the PCR protocol.

| Primer | Length | Sequence (5' to 3') | Position |
|---|---|---|---|
| DM101 | 26 | `CTTCCCAGGCCTGCAGTTTGCCCATC` | Start of the left sequence |
| DM102 | 27 | `GAACGGGGCTCGAAGGGTCCTTGTAGC` | End of the right sequence, as its reverse complement |

DM102 covers 27 of the 35 bases of the right sequence, including 17 of the 25 suffix bases.

### 2.4 Notes

- Everything except the insert adds up to about 235 bases, including a few extra bases, mostly T, before the first adapter.
- The last adapter is cut short, because the read ends there: only about the first 9 bases of the sequence in the table are present.
- Barcode is 8 fixed bases (`AAGGTTAA`), 24 bases specific to the barcode (NB16 is `CGTCAACTGACAGTGGTTCGTACT`) and 8 fixed bases (`CAGCACCT`).
- Prefix is `AGAAAGAAATGGTCTGTGATCCCCC` (25), suffix is `CATTCCCGGCTACAAGGACCCTTCG` (25), both in forward nucleotides.
- In hg38, left sequence to right sequence is chr19:45,770,128-45,770,299, with the repeat (20 CAGs) at chr19:45,770,205-45,770,264. The FASTA forward direction reads CAG, the DMPK gene is on the reverse strand (CTG).
