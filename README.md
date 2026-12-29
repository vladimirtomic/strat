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
