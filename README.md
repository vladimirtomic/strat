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
cd ~/repositories/strat/dockerfiles/strat
docker build -t strat:latest .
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
