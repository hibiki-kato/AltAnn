#!/usr/bin/env python3
"""Decompress the bundled FASTA and both-strand probability tables into example/work."""
import gzip
from pathlib import Path
import shutil

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / 'data' / 'NC_003421.2'
OUTPUT = ROOT / 'work' / 'NC_003421.2'

if __name__ == '__main__':
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for name in ('sequence.fna', 'psauron_score.csv', 'sites.tsv'):
        with gzip.open(SOURCE / (name + '.gz'), 'rb') as source, (OUTPUT / name).open('wb') as target:
            shutil.copyfileobj(source, target)
    print(f'Prepared both-strand inputs: {OUTPUT}')
