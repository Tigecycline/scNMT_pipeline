# AGENTS.md

Guide for coding agents working on this repo. `README.md` is the user-facing documentation; this file covers how the code fits together and what is easy to get wrong.

## What this is

Snakemake (>= 9) pipelines that map scNMT sequencing data and summarize it as an AnnData `.h5ad` file. One of three pipelines runs per invocation, selected by `config['pipeline']`:

- `star_umite`: UMI extraction (umite) + STAR alignment + UMI counting → expression matrix.
- `salmon`: Salmon quantification → expression matrix.
- `biscuit_methscan`: trim_galore + BISCUIT alignment/methylation calling + MethSCAn VMRs → methylation matrix.

## Layout

- `Snakefile`: entry point. Loads config, resolves samples, includes `modules/{pipeline}.smk`, defines wildcard constraints and `rule all` (target `{outdir}/{dataset}.{pipeline}.h5ad`; also writes `last_success_config.yaml` to `outdir`).
- `resolve_reads.py`: all config validation and sample → FASTQ resolution (plain Python, no Snakemake dependency).
- `modules/*.smk`: one file per pipeline. They run in the Snakefile's namespace, so they rely on its imports (`join`, `dirname`, `basename`, `pd`) and on `sample_to_reads`. Removing an import from the Snakefile can break a module.
- `scripts/*.py`: argparse CLI scripts called from rule `shell:` blocks as `python3 scripts/...`.
- `envs/*.yaml`: conda envs per tool (`--sdm conda`); `envs/snakemake.yaml` is the env Snakemake itself runs in.
- `defaultconfig.yaml`: defaults and tool arguments. `snakeconfig.yaml`: the user's config (gitignored).
- `tui.py`: experimental Textual editor for `snakeconfig.yaml` (`textual` is not in `envs/snakemake.yaml`). Its `FIELD_SPECS` mirror the config entries; blank fields are removed so defaults apply. Update it when config entries change.
- `test/`: local test data (gitignored): `test/metadata.xls` (ILSe format, lists `p4_*` samples) and `test/fastq/` (24 `p5_*` read pairs, `{fqid}_R{1,2}_001.fastq.gz`). The metadata and FASTQs do not match each other.

## Config and sample resolution

1. `merge_default_config(config, defaultconfig.yaml)`: top-level keys from `snakeconfig.yaml` replace defaults wholesale, except sections in `NESTED_DEFAULT_SECTIONS` (`samples`), which are merged entry by entry. Defaults make ILSe metadata work without setting `format`/`sample_col`/`fqid_col`.
2. `resolve_reads(config)` validates the config and returns `sample_to_reads: dict[sample, dict[fqid, (read1_path, read2_path)]]`, the single object the modules use.

`samples` section:

- `metadata`: one or more `.xls`/`.xlsx`/`.csv`/`.tsv` files (space-separated string or list).
- `format: pattern` (default): `sample_col`, `fqid_col`, `read1_pattern`, `read2_pattern`. Patterns contain `{fqid}`/`{sample}`; several patterns are allowed, the first existing file wins. Rows with an empty fqid are skipped.
- `format: direct`: `sample_col`, `read1_col`, `read2_col` hold absolute FASTQ paths. fqids are synthesized as `fq1`, `fq2`, ... per sample.
- `include`/`exclude`: regexes, full-match on sample names. Applied in `read_metadata` right after loading each file, so unselected samples are never looked up or validated (their FASTQs need not exist).
- The same sample in several rows/files = one sample with several read pairs.
- `skip_empty_reads` (default `true`): after resolution, `drop_empty_reads` drops read pairs with an empty FASTQ (empty control wells make Trim Galore fail) and samples left without pairs, printing a warning. Only files up to `EMPTY_FASTQ_MAX_BYTES` are opened, to stay cheap on network drives.
- Names end up in file paths and wildcards: samples must match `SAMPLE_REGEX` (`\w+`), fqids `FQID_REGEX` (`[\w.-]+`). The Snakefile's `wildcard_constraints` import these regexes, so change them in `resolve_reads.py` only.

All config paths must be absolute. Raise `ValueError` with a clear message for invalid user input; collect all offending values into one error when practical.

## Tool quirks the modules work around

- `umiextract` names outputs after the input file basename (`{basename}_umiextract.fastq.gz`) and has no output-name option. `extract_umi` therefore symlinks inputs to `{fqid}_R{1,2}.fastq.gz` in a temporary dir, runs once per sample (`-c` parallelizes over read pairs), and outputs a per-sample `directory()`. `align_to_ref` rebuilds the file list from `sample_to_reads` via `umiextract_outputs()`.
- `trim_galore` also names outputs after inputs; `--basename {fqid}` fixes that.
- `biscuit align` accepts exactly one read pair, so multiple pairs per sample are concatenated with `<(cat ...)`.
- `biscuit index -p` does not create its directory; Snakemake does not create `directory()` outputs either. Use `mkdir -p {output}`.
- umicount needs `exon_id` on every GTF exon; `scripts/add_gtf_exon_ids.py` adds missing ones (accepts gzipped GTF, writes `{gtf_name}.with_exon_id.gtf` next to the source GTF). The umicount GTF pickle is `temp()` in `outdir` so it is reparsed every run.
- Reference indices (STAR, Salmon, BISCUIT) are written next to the genome FASTA and used via `ancient()`, so they are not rebuilt when timestamps change.
- `methscan prepare` names cells after the BED files (`{sample}_HCG`) and writes NaN `global_meth_frac` for cells without covered CpGs, which crashes `methscan filter`. `prepare_methscan_data_and_rename_columns` strips the suffix and fills NaN with 0.

## Commands

```bash
conda activate snakemake                                  # env from envs/snakemake.yaml
snakemake -n --cores 4                                    # dry run (--cores required, some rules use workflow.cores)
snakemake --cores 24 --sdm conda --keep-incomplete        # full run
snakemake <target_file> --cores 4 --sdm conda --configfile other.yaml   # build one target
```

- `--configfile` takes multiple values: put targets **before** it, or they are parsed as config files.
- `--configfile` extends `snakeconfig.yaml` (deep merge), it does not replace it.
- `conda run -n <env>` does not forward stdin, so heredocs piped into it are silently ignored. Write scripts to a file first.
- The system `python` may not exist; use `conda run -n snakemake python ...`.

## Testing

There is no test suite. To check changes:

- `resolve_reads.py`: call `merge_default_config`/`resolve_reads` from a scratch script with synthetic CSV/TSV metadata pointing at `test/fastq/` (both formats, include/exclude, invalid names and paths).
- Modules: dry run each pipeline in both formats with a scratch config (dummy reference files are enough for `-n`) and inspect the shell commands with `-p`. For rules with naming or concatenation logic, run the rule for real with `--notemp` on `test/fastq/` and check the outputs.
- Never write test outputs into the repo; use a scratch `outdir`.
- `/mnt/o/...` (Windows share holding the real references) is very slow; reading a 1 GB GTF takes over 15 minutes. Avoid it in quick checks.

## Style

- 4-space indentation, f-strings, `yaml.safe_load`/`yaml.safe_dump`, imports grouped stdlib / third-party / local.
- Small single-purpose functions; type hints on helpers in `resolve_reads.py`.
- Rules: `input`/`output`/`params`/`log`/`threads`/`conda`/`shell` order, paths built with `join(config['outdir'], ...)`, intermediates not needed after the run marked `temp()`.
- Comment only what is not obvious (typically tool quirks).
- Make focused changes and keep unrelated commented-out code unless asked to remove it.
