"""Add an exon_id attribute to GTF exon lines that lack one, as umicount requires it.

The added ID is "{transcript_id}_{exon_number}". If exon_number is missing, exons are
numbered in order of appearance within their transcript. All other lines and attributes
are written out unchanged.
"""
import argparse
import gzip
import re
import sys
from collections import Counter


parser = argparse.ArgumentParser()
parser.add_argument('gtf', help='input GTF file, optionally gzipped')
parser.add_argument('-o', '--output', required=True, help='output GTF file (uncompressed)')
args = parser.parse_args()


def attribute_regex(key: str) -> re.Pattern:
    # matches both quoted (key "value";) and unquoted (key value;) GTF attributes
    return re.compile(rf'(?:^|;)\s*{key}\s+"?([^";]+)"?')


EXON_ID_REGEX = attribute_regex('exon_id')
TRANSCRIPT_ID_REGEX = attribute_regex('transcript_id')
EXON_NUMBER_REGEX = attribute_regex('exon_number')


def open_text(path: str):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


exon_counts = Counter()
n_added = 0
with open_text(args.gtf) as fin, open(args.output, 'w') as fout:
    for line_number, line in enumerate(fin, start=1):
        fields = line.rstrip('\n').split('\t')
        if line.startswith('#') or len(fields) < 9 or fields[2] != 'exon':
            fout.write(line)
            continue

        attributes = fields[8].rstrip()
        transcript_match = TRANSCRIPT_ID_REGEX.search(attributes)
        if transcript_match is None:
            sys.exit(f'Error: exon without transcript_id on line {line_number} of {args.gtf}.')
        transcript_id = transcript_match.group(1)
        exon_counts[transcript_id] += 1

        if EXON_ID_REGEX.search(attributes) is None:
            exon_number_match = EXON_NUMBER_REGEX.search(attributes)
            exon_number = exon_number_match.group(1) if exon_number_match else exon_counts[transcript_id]
            separator = ' ' if attributes.endswith(';') else '; '
            fields[8] = f'{attributes}{separator}exon_id "{transcript_id}_{exon_number}";'
            n_added += 1

        fout.write('\t'.join(fields) + '\n')

print(f'Added exon_id to {n_added} exons.')
