import gzip
import os
import re
from collections.abc import Callable

import pandas as pd
import yaml




SAMPLE_FORMAT_ENTRIES = {
    'pattern': ('sample_col', 'fqid_col', 'read1_pattern', 'read2_pattern'),
    'direct': ('sample_col', 'read1_col', 'read2_col'),
}

# sample names and fqids become part of output file names, sample names also of Snakemake wildcards
SAMPLE_REGEX = re.compile(r'\w+')
FQID_REGEX = re.compile(r'[\w.-]+')

# sections whose entries are merged individually with the defaults instead of replaced as a whole
NESTED_DEFAULT_SECTIONS = ('samples',)

# files above this size are assumed to contain reads without being inspected;
# an empty gzipped FASTQ is about 23 bytes
EMPTY_FASTQ_MAX_BYTES = 100




def merge_default_config(config: dict, default_path: str) -> dict:
    with open(default_path) as f:
        default_config = yaml.safe_load(f) or {}

    merged = default_config | config
    for section in NESTED_DEFAULT_SECTIONS:
        default_section = default_config.get(section) or {}
        user_section = config.get(section) or {}
        if not isinstance(user_section, dict):
            raise ValueError(f'Config section "{section}" must be a mapping.')
        merged[section] = default_section | user_section
    return merged


def assert_config_integrity(config: dict) -> None:
    for section in ('dataset', 'reference', 'outdir', 'samples', 'pipeline'):
        if section not in config:
            raise ValueError(f'Missing config section "{section}".')

    samples_config = config['samples']
    if not isinstance(samples_config, dict):
        raise ValueError('Config section "samples" must be a mapping.')

    if not samples_config.get('metadata'):
        raise ValueError('Missing path to metadata file.')

    input_format = samples_config.get('format')
    if input_format not in SAMPLE_FORMAT_ENTRIES:
        raise ValueError(f'Unknown input format "{input_format}".')

    for entry in SAMPLE_FORMAT_ENTRIES[input_format]:
        if not samples_config.get(entry):
            raise ValueError(f'Missing entry "samples/{entry}" in config.')

    pipeline = config['pipeline']
    if pipeline not in ('star_umite', 'salmon', 'biscuit_methscan'):
        raise ValueError(f'Unknown pipeline "{pipeline}".')


def as_list(value, name: str) -> list[str]:
    if isinstance(value, str):
        return value.split()
    if isinstance(value, list):
        return [str(item) for item in value]
    raise ValueError(f'"{name}" must be a list or a whitespace-separated string.')


def check_absolute_paths(paths: list[str], name: str) -> None:
    for path in paths:
        if not os.path.isabs(path):
            raise ValueError(f'Path "{path}" in "{name}" must be absolute.')


def build_sample_filter(include_patterns: list[str], exclude_patterns: list[str]) -> Callable[[str], bool]:
    try:
        include_regexes = [re.compile(ptrn) for ptrn in include_patterns]
        exclude_regexes = [re.compile(ptrn) for ptrn in exclude_patterns]
    except re.error as e:
        raise ValueError(f'Invalid regular expression in samples/include or samples/exclude: {e}') from e

    def is_selected(sample: str) -> bool:
        if include_regexes and not any(ptrn.fullmatch(sample) for ptrn in include_regexes):
            return False
        return not any(ptrn.fullmatch(sample) for ptrn in exclude_regexes)

    return is_selected


def read_metadata(path: str, sample_col: str, is_selected: Callable[[str], bool]) -> pd.DataFrame:
    if not os.path.exists(path):
        raise ValueError(f'Metadata file {path} does not exist.')

    ext = os.path.splitext(path)[-1]
    if ext in ('.xls', '.xlsx'):
        df_meta = pd.read_excel(path, dtype=str)
    elif ext == '.csv':
        df_meta = pd.read_csv(path, dtype=str)
    elif ext == '.tsv':
        df_meta = pd.read_csv(path, sep='\t', dtype=str)
    else:
        raise ValueError(f'Metadata file extension "{ext}" not supported.')

    df_meta.columns = df_meta.columns.str.strip()
    if sample_col not in df_meta.columns:
        raise ValueError(f'Missing column "{sample_col}" in metadata file {path}.')

    df_meta = df_meta.dropna(subset=[sample_col])
    df_meta[sample_col] = df_meta[sample_col].str.strip()
    # drop unselected samples before their reads are looked up
    df_meta = df_meta[df_meta[sample_col].map(is_selected)]
    return df_meta.set_index(sample_col)


def search_read_file_from_patterns(patterns: list[str], sample: str, fqid: str) -> str:
    for ptrn in patterns:
        path = ptrn.replace('{sample}', sample).replace('{fqid}', fqid)
        if os.path.exists(path):
            return path
    return ''


def add_reads(sample_to_reads: dict, sample: str, fqid: str, reads: tuple[str, str]) -> None:
    sample_reads = sample_to_reads.setdefault(sample, {})
    if fqid in sample_reads and sample_reads[fqid] != reads:
        raise ValueError(
            f'FASTQ ID {fqid} of sample {sample} resolves to different files: '
            f'{sample_reads[fqid]} and {reads}.'
        )
    sample_reads[fqid] = reads


def map_reads_from_pattern(
    metapaths: list[str],
    sample_col: str,
    fqid_col: str,
    read1_patterns: list[str],
    read2_patterns: list[str],
    is_selected: Callable[[str], bool],
) -> dict[str, dict[str, tuple[str, str]]]:
    sample_to_reads = {}
    for path in metapaths:
        df_meta = read_metadata(path, sample_col, is_selected)
        if fqid_col not in df_meta.columns:
            raise ValueError(f'Missing column "{fqid_col}" in metadata file {path}.')
        for sample, row in df_meta.iterrows():
            fqid = row[fqid_col]
            if pd.isna(fqid):
                continue
            fqid = fqid.strip()
            r1path = search_read_file_from_patterns(read1_patterns, sample, fqid)
            r2path = search_read_file_from_patterns(read2_patterns, sample, fqid)
            if not r1path:
                raise ValueError(f'No read1 file found for sample {sample} and FASTQ ID {fqid}.')
            if not r2path:
                raise ValueError(f'No read2 file found for sample {sample} and FASTQ ID {fqid}.')
            add_reads(sample_to_reads, sample, fqid, (r1path, r2path))

    return sample_to_reads


def map_reads_from_direct_paths(
    metapaths: list[str],
    sample_col: str,
    read1_col: str,
    read2_col: str,
    is_selected: Callable[[str], bool],
) -> dict[str, dict[str, tuple[str, str]]]:
    sample_to_reads = {}
    for path in metapaths:
        df_meta = read_metadata(path, sample_col, is_selected)
        for col in (read1_col, read2_col):
            if col not in df_meta.columns:
                raise ValueError(f'Missing column "{col}" in metadata file {path}.')
        for sample, row in df_meta.iterrows():
            r1path = row[read1_col]
            r2path = row[read2_col]
            if pd.isna(r1path) or pd.isna(r2path):
                raise ValueError(f'Missing read1 and/or read2 path for sample {sample} in {path}.')
            r1path, r2path = r1path.strip(), r2path.strip()
            check_absolute_paths([r1path, r2path], f'{read1_col}/{read2_col}')
            if not os.path.exists(r1path):
                raise ValueError(f'Missing read1 file {r1path} for sample {sample}.')
            if not os.path.exists(r2path):
                raise ValueError(f'Missing read2 file {r2path} for sample {sample}.')
            # skip exact duplicates, otherwise number the read pairs of each sample
            if (r1path, r2path) in sample_to_reads.get(sample, {}).values():
                continue
            fqid = 'fq' + str(len(sample_to_reads.get(sample, {})) + 1)
            add_reads(sample_to_reads, sample, fqid, (r1path, r2path))

    return sample_to_reads


def check_names(sample_to_reads: dict) -> None:
    bad_samples = [sample for sample in sample_to_reads if not SAMPLE_REGEX.fullmatch(sample)]
    bad_fqids = [
        f'{fqid} (sample {sample})'
        for sample, reads in sample_to_reads.items()
        for fqid in reads
        if not FQID_REGEX.fullmatch(fqid)
    ]

    errors = []
    if bad_samples:
        errors.append(
            'Sample names may only contain letters, digits and "_". Invalid: ' + ', '.join(bad_samples)
        )
    if bad_fqids:
        errors.append(
            'FASTQ IDs may only contain letters, digits, "_", "-" and ".". Invalid: ' + ', '.join(bad_fqids)
        )
    if errors:
        raise ValueError('\n'.join(errors))


def is_empty_fastq(path: str) -> bool:
    '''
    Check whether a FASTQ file contains no reads. Only files up to
    EMPTY_FASTQ_MAX_BYTES in size are inspected, to keep the check cheap on
    network drives; larger files are assumed to contain reads. Unreadable
    files are reported as non-empty so that downstream tools report the
    actual problem.
    '''
    size = os.path.getsize(path)
    if size == 0:
        return True
    if size > EMPTY_FASTQ_MAX_BYTES:
        return False
    opener = gzip.open if path.endswith('.gz') else open
    try:
        with opener(path, 'rb') as f:
            return f.read(1) == b''
    except (OSError, EOFError):
        return False


def drop_empty_reads(sample_to_reads: dict) -> dict[str, dict[str, tuple[str, str]]]:
    '''
    Drop read pairs whose FASTQ files are empty (e.g. empty control wells)
    and samples that are left without any read pairs.
    '''
    non_empty = {}
    for sample, reads in sample_to_reads.items():
        kept = {}
        for fqid, (read1, read2) in reads.items():
            if is_empty_fastq(read1) or is_empty_fastq(read2):
                print(f'WARNING: Skipping empty read pair {fqid} of sample {sample}.')
                continue
            kept[fqid] = (read1, read2)
        if kept:
            non_empty[sample] = kept
        else:
            print(f'WARNING: Sample {sample} has no non-empty read pairs and is skipped.')
    return non_empty


def resolve_reads(config: dict) -> dict[str, dict[str, tuple[str, str]]]:
    '''
    Map each sample to {fqid: (read1_path, read2_path)}.
    Expects config to be already merged with defaultconfig.yaml via merge_default_config.
    '''
    # reject invalid configs
    assert_config_integrity(config)
    samples_config = config['samples']

    metadata_paths = as_list(samples_config['metadata'], 'samples/metadata')
    check_absolute_paths(metadata_paths, 'samples/metadata')

    # include/exclude regexes decide which metadata rows are looked at further
    is_selected = build_sample_filter(
        as_list(samples_config.get('include') or [], 'samples/include'),
        as_list(samples_config.get('exclude') or [], 'samples/exclude'),
    )

    # build dictionary from sample name to read1 and read2 paths
    # pattern: derives the paths from the FASTQ ID in each metadata row
    # direct: takes the paths from dedicated columns
    if samples_config['format'] == 'pattern':
        read1_patterns = as_list(samples_config['read1_pattern'], 'samples/read1_pattern')
        read2_patterns = as_list(samples_config['read2_pattern'], 'samples/read2_pattern')
        check_absolute_paths(read1_patterns, 'samples/read1_pattern')
        check_absolute_paths(read2_patterns, 'samples/read2_pattern')
        sample_to_reads = map_reads_from_pattern(
            metadata_paths,
            samples_config['sample_col'],
            samples_config['fqid_col'],
            read1_patterns,
            read2_patterns,
            is_selected,
        )
    elif samples_config['format'] == 'direct':
        sample_to_reads = map_reads_from_direct_paths(
            metadata_paths,
            samples_config['sample_col'],
            samples_config['read1_col'],
            samples_config['read2_col'],
            is_selected,
        )
    else:
        raise ValueError(f'Unknown input format "{samples_config["format"]}".')

    # drop empty FASTQ files (e.g. empty control wells), which would make Trim Galore fail
    skip_empty_reads = samples_config.get('skip_empty_reads', True)
    if not isinstance(skip_empty_reads, bool):
        raise ValueError('Config entry "samples/skip_empty_reads" must be true or false.')
    if skip_empty_reads:
        sample_to_reads = drop_empty_reads(sample_to_reads)

    if not sample_to_reads:
        raise ValueError('No samples left after resolving reads.')

    # make sure sample names and FASTQ IDs match the specified patterns,
    # otherwise snakemake gives a confusing "no rule to make file" error
    check_names(sample_to_reads)

    return sample_to_reads
