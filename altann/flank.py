"""Search flanks from a species annotation and its RNA junctions.

The rule (2026-11-27) uses no reference annotation and no per-species tuning.
Each side of a reference gene is searched for one intron plus one terminal exon:
EviAnn intron p90 + terminal CDS exon p90. An RNA junction that leaves the
reference from inside its span widens that side to the junction's far end plus
the terminal exon p90, when its reads reach 0.1 x the median reads of the
reference's own CDS introns, at most max(intron p99, base flank).
"""
from collections import defaultdict
import gzip
from urllib.parse import unquote


def quantile(values, fraction):
    return values[min(len(values) - 1, int(fraction * len(values)))]


def flank_rule(annotation):
    """Return dict(flank, pad, cap) from the introns and terminal CDS exons of a GFF3/GTF."""
    exons, cds = defaultdict(list), defaultdict(list)
    opener = gzip.open if str(annotation).endswith('.gz') else open
    with opener(annotation, 'rt') as handle:
        for line in handle:
            row = line.rstrip('\n').split('\t')
            if line.startswith('#') or len(row) < 9 or row[2] not in ('exon', 'CDS'):
                continue
            if 'transcript_id "' in row[8]:
                parent = row[8].split('transcript_id "', 1)[1].split('"', 1)[0]
            else:
                info = dict(item.split('=', 1) for item in row[8].split(';') if '=' in item)
                parent = unquote(info.get('Parent', ''))
            if not parent:
                continue
            (exons if row[2] == 'exon' else cds)[row[0], row[6], parent].append((int(row[3]), int(row[4])))
    introns = set()
    for (seqid, strand, _), blocks in exons.items():
        blocks.sort()
        introns.update((seqid, strand, a[1] + 1, b[0] - 1) for a, b in zip(blocks, blocks[1:]))
    intron_lengths = sorted(end - start + 1 for *_, start, end in introns)
    terminal = []
    for seqid, strand, chain in {(k[0], k[1], tuple(sorted(v))) for k, v in cds.items()}:
        if len(chain) > 1:
            terminal += [chain[0][1] - chain[0][0] + 1, chain[-1][1] - chain[-1][0] + 1]
    if not intron_lengths or not terminal:
        raise ValueError(f'No spliced transcripts with CDS in {annotation}')
    terminal.sort()
    pad = quantile(terminal, 0.9)
    flank = quantile(intron_lengths, 0.9) + pad
    return dict(flank=flank, pad=pad, cap=max(quantile(intron_lengths, 0.99), flank))


def write_junctions(bed, output, *, chromosome, offset, length, minus, **_):
    """Write START END READS rows for one oriented sequence.

    BED rows are chrom, start, end, name, reads, strand with zero-based half-open
    introns [GT, AG + 2) in original coordinates; only rows on this sequence and
    strand that lie inside it are kept.
    """
    rows = []
    with open(bed) as handle:
        for number, line in enumerate(handle, 1):
            fields = line.split()
            if not fields or line.startswith(('#', 'track')):
                continue
            if len(fields) < 6:
                raise ValueError(f'Expected chrom, start, end, name, reads and strand in {bed}:{number}')
            if fields[0] != chromosome or fields[5] != ('-' if minus else '+'):
                continue
            start, end, reads = int(fields[1]) - offset, int(fields[2]) - offset, float(fields[4])
            if 0 <= start < end <= length:
                rows.append((length - end, length - start, reads) if minus else (start, end, reads))
    with open(output, 'w') as handle:
        for start, end, reads in sorted(rows):
            handle.write(f'{start}\t{end}\t{reads:g}\n')
