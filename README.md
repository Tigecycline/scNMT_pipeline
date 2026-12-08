This repo contains a collection of pipelines to process scNMT sequencing data, intended for DKFZ A290 internal use.



# Important notes

- A lot of steps of the pipeline have issues with the Windows filesystem (e.g. the O drive). As a result, it is recommended to have **the pipeline folder, the output directory and the reference files all on a Linux volume** (e.g. scratch).
- Paths in the config file (see below) must be **absolute** paths and must not contain whitespaces.
- Both STAR and Salmon require a significant amount of RAM (up to 10 times the size of the unzipped genome) at indexing step. **Make sure your machine has enough RAM left.**

# Preparation
## Environment setup

The pipeline assumes availability of the following commands.

- `conda`
- `snakemake`

One way to get `conda` is to install Miniforge, following instructions on [their GitHub repo](https://github.com/conda-forge/miniforge), but feel free to choose any alternative.

Once `conda` is available, create a conda environment called "snakemake" and install necessary packages, which are `snakemake`, `pandas`, `xlrd` and `openpyxl`. To ensure portability, you can use the the provided environment file:

```bash
conda env create -n snakemake -f envs/snakemake.yaml
```

## Reference genome transcriptome and annotation

For most popular species, these files can be downloaded from [Ensembl](https://www.ensembl.org/index.html).

For mouse GRCm39 release 115, use the following commands:

```bash
curl -O https://ftp.ensembl.org/pub/release-115/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna_sm.primary_assembly.fa.gz
curl -O https://ftp.ensembl.org/pub/release-115/fasta/mus_musculus/cdna/Mus_musculus.GRCm39.cdna.all.fa.gz
curl -O https://ftp.ensembl.org/pub/release-115/gtf/mus_musculus/Mus_musculus.GRCm39.115.gtf.gz
```

Similarly, for human GRCh38 release 115, use:

```bash
curl -O https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz
curl -O https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz
curl -O https://ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/Homo_sapiens.GRCh38.115.gtf.gz
```

## Configuration

The config file `snakeconfig.yaml` is where you configure the pipeline parameters.

```yaml
dataset: [dataset_name]
outdir: [path_to_output_directory]

reference:
  genome: [path_to_genome_fasta]
  transcriptome: [path_to_transcriptome_fasta]
  genes: [path_to_annotation_gtf]

samples:
  metadata: [paths_to_metadata_files]
  read1_pattern: [read1_path_patterns]
  read2_pattern: [read2_path_patterns]

pipeline: [pipeline_name]
```

- `[dataset_name]`: name of the dataset, used to name the output files.
- `[path_to_output_directory]`: the directory to store all outputs and log files of the pipeline.
- `[path_to_genome_fasta]`, `[path_to_transcriptome_fasta]` (optional), `[path_to_annotation_gtf]`: path to the reference genome, reference transcriptome and gene annotation files. `[path_to_transcriptome_fasta]` is required only when `[pipeline_name]` is "salmon" (see below). The "star_umite" pipeline requires every exon in the GTF to have an `exon_id` attribute; missing ones are added automatically and the result is written next to the GTF as `[gtf_name].with_exon_id.gtf`.
- `[pipeline_name]`: the pipeline used to map the sequences, possible options are "star_umite", "salmon" or "biscuit_methscan".
- `samples`: tells the pipeline which samples to map and where their FASTQ files are, see below.

### Samples

Samples are read from one or more metadata tables (`.xls`, `.xlsx`, `.csv` or `.tsv`), given as space-separated paths in `metadata`. Each row links a sample name to one pair of FASTQ files (read 1 and read 2). If the same sample name appears in several rows or metadata files, the pipeline treats them as **one sample being sequenced multiple times** and maps all of its read pairs together. Therefore, make sure that sample names are consistent across sequencing runs and remove rows that do not belong to the dataset being mapped.

There are two ways to find the FASTQ files, chosen by `format`:

**`format: pattern`** (default): each row contains a FASTQ ID, which is filled into path patterns to find the files.

- `sample_col`: column with sample names, default "Sample Name".
- `fqid_col`: column with FASTQ IDs, default "Unique ID / Lane". Rows without a FASTQ ID are skipped.
- `read1_pattern`, `read2_pattern`: path patterns of the read 1 and read 2 files, in which `{fqid}` and `{sample}` are replaced by the FASTQ ID and the sample name of each row. Several space-separated patterns can be given (e.g. one per sequencing run), in which case the first one pointing to an existing file is used.

**`format: direct`**: each row contains the paths of the FASTQ files themselves.

- `sample_col`: column with sample names, default "Sample Name".
- `read1_col`, `read2_col`: columns with the paths of the read 1 and read 2 files.

Optionally, `include` and `exclude` take one or more regular expressions (space-separated or as a YAML list) to select samples by name. A sample is kept only if its full name matches at least one `include` pattern (if given) and no `exclude` pattern. Samples that are not kept are ignored entirely, so their FASTQ files do not need to exist.

Read pairs whose FASTQ files are empty (e.g. empty control wells) are skipped with a warning, and samples that are left without any read pairs are left out of the run entirely. This check is on by default; set `skip_empty_reads: false` to disable it. Alternatively, list known empty wells in `exclude` to skip them without checking any files.

Defaults for `samples` are in `defaultconfig.yaml`. Unlike other sections, only the entries you set in `snakeconfig.yaml` override the defaults, so for ILSe metadata you do not need to set `format`, `sample_col` and `fqid_col`. For example, ILSe data with FASTQ files on the NGS drive:

```yaml
samples:
  metadata: /path/to/ILSe1-result.xls /path/to/ILSe2-result.xls
  read1_pattern: /path/to/ngs/run1/{fqid}/fastq/{fqid}_R1.fastq.gz /path/to/ngs/run2/{fqid}/fastq/{fqid}_R1.fastq.gz
  read2_pattern: /path/to/ngs/run1/{fqid}/fastq/{fqid}_R2.fastq.gz /path/to/ngs/run2/{fqid}/fastq/{fqid}_R2.fastq.gz
```

or a sample sheet with FASTQ paths:

```yaml
samples:
  format: direct
  metadata: /path/to/samplesheet.tsv
  sample_col: cell
  read1_col: fastq_1
  read2_col: fastq_2
  exclude: neg_ctrl.* pos_ctrl.*
```

Sample names are used in file names and may only contain letters, digits and "_". FASTQ IDs may additionally contain "-" and ".". The pipeline checks all paths and names before running and reports any problems.

Finally, the experimental `tui.py` provides a form to edit `snakeconfig.yaml` (requires the `textual` package). Fields left blank fall back to `defaultconfig.yaml`.

# Running the pipeline

Change to the directory containing the script and activate the snakemake environment.

```bash
cd /path/to/pipeline/directory
conda activate snakemake
```

Use the following command to run the pipeline.

```bash
snakemake --cores 24 --sdm conda --keep-incomplete
```

Change the number of cores to match your system's capabilities. For a dry run, add the `-n` flag to the end of the command.

The result is written to `[path_to_output_directory]/[dataset_name].[pipeline_name].h5ad`, together with `last_success_config.yaml`, a copy of the config used by the last successful run.


# Known issues

If STAR is interrupted from outside (e.g. command line interruption or killed due to memory shortage), the loaded genome might stay in memory and become locked, preventing the next STAR instance to load any genome at all.
When this happens, use `STAR --genomeDir [/path/to/STAR/indices] --genomeLoad Remove`.
