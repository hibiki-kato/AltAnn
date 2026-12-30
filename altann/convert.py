#!/usr/bin/env python3
"""Export ranked AltAnn paths as GFF3 in genomic coordinates."""
from collections import Counter
import csv
from decimal import Decimal, localcontext
import json
from itertools import chain
from pathlib import Path
import re
from urllib.parse import quote

SEGMENT = re.compile(r"^(.*)__(\d+)-(\d+)-(\d+)$")
MIN_CDS_BASES_EXCLUSIVE = 50 * 3


def attrs(row):
    return dict(item.split('=', 1) for item in row[8].split(';') if '=' in item)


def owned(start, end, offset, stop, total, overlap, margin):
    midpoint = (start + end) // 2
    lo = 1 if offset == 0 else offset + (overlap // 2) + 1
    hi = total if stop == total else stop - (overlap // 2)
    inner_lo = 1 if offset == 0 else offset + margin + 1
    inner_hi = total if stop == total else stop - margin
    return lo <= midpoint <= hi and start >= inner_lo and end <= inner_hi


def reference_scores(input_path):
    """Return locus reference scores and candidate splice-site Jaccard values.

    Jaccard keys are (locus, rank, gene); reports predating the column give none.
    """
    report = Path(input_path).with_suffix('.tsv')
    scores, jaccards = {}, {}
    with report.open() as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        required = {'reference_gene_index', 'reference_fixed_interval_score'}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f'Missing reference columns in {report}')
        for row in reader:
            index = int(row['reference_gene_index'])
            if index < 1:
                raise ValueError(f'Invalid reference gene index: {index}')
            locus = f'locus{index}'
            score = Decimal(row['reference_fixed_interval_score'])
            if not score.is_finite():
                raise ValueError(f'Non-finite reference score: {locus}')
            if locus in scores and scores[locus] != score:
                raise ValueError(f'Inconsistent reference score: {locus}')
            scores[locus] = score
            if row.get('splice_site_jaccard'):
                jaccards[(locus, int(row['rank']), f"g{row['gene_in_path']}")] = \
                    format(float(row['splice_site_jaccard']), '.6g')
    return scores, jaccards


def convert(input_path, segment, strand, output_path, stats_path, *, chromosome,
            offset, length, total, segmented=False, k=10,
            overlap=4_000_000, margin=20_000, raw=False):
    stop = offset + length
    references, jaccards = reference_scores(input_path)
    transcripts, children, scores = {}, [], {}
    counts = Counter(input_transcripts=0, emitted_transcripts=0, duplicate_transcripts=0,
                     short_cds_transcripts=0, boundary_transcripts=0, emitted_exons=0,
                     emitted_cds=0, emitted_rank1=0, emitted_references=0,
                     emitted_local_candidates=0)
    reference_path = Path(str(input_path) + '.reference.gff')
    with reference_path.open() as ref_handle, open(input_path) as candidate_handle:
        handle = chain(ref_handle, candidate_handle)
        for line in handle:
            if line.startswith('#') or not line.strip():
                continue
            row = line.rstrip('\n').split('\t')
            if len(row) != 9:
                raise ValueError('Expected nine GFF columns')
            if row[2] not in ('transcript', 'mRNA', 'exon', 'CDS'):
                continue
            if not 1 <= int(row[3]) <= int(row[4]) <= length:
                raise ValueError(f'Coordinates outside segment: {row}')
            info = attrs(row)
            if row[2] in ('transcript', 'mRNA'):
                tid = info['ID']
                if tid in transcripts:
                    raise ValueError(f'Duplicate raw ID: {tid}')
                parts = tid.split('.')
                locus = parts[0]
                is_reference = parts[1] == 'reference'
                rank = 0 if is_reference else int(parts[1].removeprefix('k'))
                if not is_reference and not 1 <= rank <= k:
                    raise ValueError(f'Invalid local rank: {rank}')
                gene = parts[2]
                score = Decimal(row[5])
                if not score.is_finite():
                    raise ValueError('Non-finite path score')
                key = (locus, rank)
                if key in scores and scores[key] != score:
                    raise ValueError(f'Inconsistent path score: {key}')
                scores[key] = score
                transcripts[tid] = dict(row=row, exons=[], cds=[], locus=locus,
                                        rank=rank, gene=gene, score=score,
                                        origin='altann_best' if is_reference else 'local_kbest')
            else:
                children.append((info['Parent'], row))
    for parent, row in children:
        transcripts[parent]['exons' if row[2] == 'exon' else 'cds'].append(row)
    counts['input_transcripts'] = len(transcripts)
    counts['input_loci'] = len({t['locus'] for t in transcripts.values()})
    # No-candidate loci have a sidecar reference but no TSV candidate rows.
    reference_loci = {t['locus'] for t in transcripts.values() if t['rank'] == 0}
    if not set(references).issubset(reference_loci):
        raise ValueError('TSV reference loci missing from reference GFF')
    missing = {t['locus'] for t in transcripts.values() if t['rank'] > 0} - references.keys()
    if missing:
        raise ValueError(f'Missing AltAnn reference scores: {sorted(missing)}')
    for t in transcripts.values():
        if t['rank'] == 0:
            if t['locus'] in references and t['score'] != references[t['locus']]:
                raise ValueError(f"Reference GFF/TSV score mismatch: {t['locus']}")
            references[t['locus']] = t['score']
    counts['input_reference_transcripts'] = sum(t['rank'] == 0 for t in transcripts.values())

    def transform(row):
        row = row.copy()
        start, end = int(row[3]), int(row[4])
        if strand == 'minus':
            start, end = length - end + 1, length - start + 1
        row[0], row[3], row[4] = quote(chromosome, safe='._-:'), str(start + offset), str(end + offset)
        row[5], row[6] = '.', '-' if strand == 'minus' else '+'
        return row

    seen, single_exon, output, ranks = set(), {}, ['##gff-version 3'], Counter()
    for tid, t in sorted(transcripts.items(), key=lambda item: item[1]['rank']):
        exons = sorted((int(r[3]), int(r[4])) for r in t['exons'])
        if not exons or any(a[1] >= b[0] for a, b in zip(exons, exons[1:])):
            raise ValueError(f'Invalid exon chain: {tid}')
        coding_bases = sum(int(r[4]) - int(r[3]) + 1 for r in t['cds'])
        if not raw and len(exons) <= 2 and coding_bases <= MIN_CDS_BASES_EXCLUSIVE:
            counts['short_cds_transcripts'] += 1
            continue
        row = transform(t['row'])
        if segmented and not owned(int(row[3]), int(row[4]), offset, stop, total, overlap, margin):
            counts['boundary_transcripts'] += 1
            continue
        # A transcript that cannot be emitted must not suppress a later rank.
        if not raw:
            introns = tuple((a[1] + 1, b[0] - 1) for a, b in zip(exons, exons[1:]))
            if introns:
                key = (t['locus'], introns)
                duplicate = key in seen
                seen.add(key)
            else:
                kept = single_exon.setdefault(t['locus'], [])
                start, end = exons[0]
                duplicate = any(start <= b and a <= end for a, b in kept)
                if not duplicate:
                    kept.append((start, end))
            if duplicate:
                counts['duplicate_transcripts'] += 1
                continue
        reference = references[t['locus']]
        with localcontext() as ctx:
            ctx.prec = max(50, len(t['score'].as_tuple().digits) + len(reference.as_tuple().digits) +
                           abs(t['score'].as_tuple().exponent - reference.as_tuple().exponent) + 5)
            delta = t['score'] - reference
        new_id = quote(f'{segment}.{strand}.kbest.{tid}', safe='._-')
        row[8] = ';'.join(f'{k}={v}' for k, v in [
            ('ID', new_id), ('kbest_score', format(t['score'], 'f')),
            ('kbest_reference', 'altann_best'), ('kbest_origin', t['origin']),
            ('kbest_reference_score', format(reference, 'f')), ('kbest_delta', format(delta, 'f')),
            ('kbest_rank', t['rank']), ('kbest_locus', quote(f"{segment}.{strand}.kbest.{t['locus']}", safe='._-')),
            ('kbest_gene_in_path', quote(t['gene'], safe='._-')),
            # The global-best reference is its own reference, so it scores 1.
            *([('kbest_splice_jaccard', '1' if t['rank'] == 0
                else jaccards[(t['locus'], t['rank'], t['gene'])])]
              if jaccards else [])])
        output.append('\t'.join(row))
        for kind, rows in [('exon', t['exons']), ('CDS', t['cds'])]:
            for index, child in enumerate(rows, 1):
                child = transform(child)
                child[8] = f'ID={new_id}.{kind}{index};Parent={new_id}'
                output.append('\t'.join(child))
        counts['emitted_transcripts'] += 1
        counts['emitted_rank1'] += t['rank'] == 1
        counts['emitted_references'] += t['rank'] == 0
        counts['emitted_local_candidates'] += t['rank'] > 0
        counts['emitted_exons'] += len(t['exons'])
        counts['emitted_cds'] += len(t['cds'])
        ranks[str(t['rank'])] += 1
    Path(output_path).write_text('\n'.join(output) + '\n')
    result = dict(counts, segment=segment, strand=strand, emitted_by_rank=dict(ranks))
    Path(stats_path).write_text(json.dumps(result, indent=2) + '\n')
    return result
