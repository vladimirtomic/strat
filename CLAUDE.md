# CLAUDE.md

Guidance for Claude Code when working in this repository.

## Shell: use WSL, never PowerShell

- Run every command (git, python, shell scripts) in a Linux shell, never in PowerShell.
- On Windows, that means WSL (Ubuntu). Convert the repo's Windows path with `wslpath`, then wrap each command:
  `wsl.exe -e bash -lc 'cd "$(wslpath "<Windows repo path>")" && <command>'`
  (for example, `C:\ubuntu-repos\strat` becomes `/mnt/c/ubuntu-repos/strat`).
- On Linux or macOS, use the normal shell.
- Reason: STRAT only runs on Linux. `scripts/strat_prepare.py` uses `os.sched_getaffinity`, and the pipeline runs in the Linux Docker image from `dockerfiles/strat`.

## Git: change files only, never stage or commit

- Only make changes to files in the working tree. Never stage and never commit unless the user explicitly says to.
- That also rules out commands that stage as a side effect: use plain `mv` / `rm`, not `git mv` / `git rm`.
- The user reviews, stages and commits changes themselves.

## Code changes: keep the existing style and libraries

When changing Python or shell scripts, match what is already there instead of introducing new patterns.

- **Python** (`scripts/`): `argparse` with `required=True` options and a `parse_arguments()` function, a `main()` function, constants in UPPER_CASE at module level, small plain functions, f-strings, and progress logs printed as `f'{datetime.now()} - STRAT <Step> - <message>'`.
- **Shell** (`pipeline.sh`, `cases*.sh`): one long option per line with `\` continuation, quoted `"$VARS"`, and stdout/stderr redirected with `1>` / `2>` to `.std.out` / `.std.err` files.
- **Libraries**: use only the standard library and what `requirements.txt` lists (`regex`, `pandas`, `numpy`, `seaborn`/`matplotlib`, `pillow`, and `jupyter` for notebooks). Do not use `string2string`, it was removed. Ask before adding any new dependency.

## Sequences: always in forward-strand nucleotides

- Always describe sequences, motifs, interrupts and errors in forward-strand nucleotides, also for reverse reads (say `CAG`, not `CTG`).
- `scripts/strat_process.py` reverse-complements reverse reads, so the inserts in `*.processed.tsv` and the consensus files are already in forward orientation.
- `*.ontarget.tsv` from `scripts/strat_prepare.py` is not: rows with direction `rev` are as sequenced. Reverse-complement their sequences, reverse their quality strings, and swap the prefix and suffix flanks before describing or comparing them.
