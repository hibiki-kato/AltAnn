"""Decode and score gene models from sequence and coding and splice scores."""
import argparse
import csv
import json
import os
from pathlib import Path
import sqlite3
import sys
import tempfile
import time

from . import __version__
from .convert import convert
from .inputs import FILE_KEYS, coordinates, job_from_args, protect_inputs
from .preprocess import DEFAULT_MULT, prepare_cnn, prepare_raw
from .runtime import CORE_INPUTS, find_core, run_core, thread_count
from .strands import prepare_both, score_paths
from .flank import flank_rule, write_junctions

ADAPTIVE_K = '5,20,0.1,40'
FILE_HELP = {
    'coding': 'Oriented CNN-Mamba probability table.',
    'fasta': 'FASTA containing exactly one sequence.',
    'psauron': 'PSAURON CSV with all frame probabilities (PSAURON -a).',
    'scores': 'Site probability table: chrom pos strand type motif prob [rescaled_prob].',
    'emissions': 'Processed emission scores (out.ps.txt).',
    'gt': 'Processed donor transition scores (out.gt.txt).',
    'ag': 'Processed acceptor transition scores (out.ag.txt).',
    'atg': 'Processed start transition scores (out.atg.txt).',
    'stop': 'Processed stop transition scores (out.stop.txt).',
}


def parser():
    d = argparse.ArgumentParser(description="Decode the global best path. Add --k N or --k adaptive for local alternatives.",
                                epilog="Use altann score --help to score existing annotations.")
    d.add_argument('--version', action='version', version=f'AltAnn {__version__}')
    add_input_arguments(d)
    d.add_argument('-m', '--mult', type=float, default=DEFAULT_MULT,
                   help='Site probability multiplier before logarithmic scaling, between 1 and 100 (default: exp(1)).')
    d.add_argument('-a', '--all-prob', dest='both_strands', action='store_true',
                   help='Decode both strands from the original FASTA and strand-tagged scores or six-frame probabilities.')
    d.add_argument('-k', '--k', metavar='N|adaptive', type=parse_k,
                   help='Also search local paths per gene. Use 1..32767 or adaptive (5 to 40).')
    d.add_argument('--flank-annotation', type=Path,
                   help='Annotation of this species (for example EviAnn GFF3) that sets the flank: intron p90 + '
                        'terminal CDS exon p90; replaces --flank.')
    d.add_argument('--junctions', type=Path,
                   help='RNA junction BED (chrom, start, end, name, reads, strand; EviAnn genome.fna.junc.bed). '
                        'With --flank-annotation, a side also reaches junctions leaving the reference.')
    d.add_argument('--raw', action='store_true',
                   help='Inspect complete genes by path rank, bypassing CDS overlap, length and duplicate filters.')
    d.add_argument('--segment-overlap', type=int, default=4_000_000)
    d.add_argument('--segment-margin', type=int, default=20_000)
    return d


def score_parser():
    s = argparse.ArgumentParser(prog='altann score', description='Score supplied CDS models against the global path.')
    add_input_arguments(s, require_output=True, keys=CORE_INPUTS)
    s.add_argument('--models', required=True, type=Path,
                   help='GFF3/GTF-like annotation whose transcript CDS chains are scored; only models on this sequence and orientation are used.')
    s.set_defaults(both_strands=False, mult=DEFAULT_MULT, psauron=None, scores=None, coding=None)
    return s


def add_input_arguments(d, keys=FILE_KEYS, *, require_output=False):
    d.add_argument('--input', type=Path, help='Directory containing exactly one sequence and its scores; prefer processed out.ps.txt when present.')
    aliases = {'fasta': ('-f',), 'psauron': ('-p',), 'scores': ('-s',), 'coding': ('-c', '--coding-frame')}
    for key in keys:
        d.add_argument('--' + key, *aliases.get(key, ()), type=Path, help=FILE_HELP[key])
    d.add_argument('--reverse', action='store_true', help='Input is already reverse complemented; map output coordinates back and use the negative strand.')
    d.add_argument('--seqid', help='Chromosome identifier used in exported GFF3.')
    d.add_argument('--offset', type=int, help='Zero-based segment start in the original chromosome.')
    d.add_argument('--sequence-length', type=int, help='Full original chromosome length.')
    d.add_argument('--flank', type=int, default=1000)
    d.add_argument('--threads', default='auto', help='Native worker count or auto (available CPUs).')
    d.add_argument('--core', type=Path, help='Path to altann-core.')
    d.add_argument('-o', '--output', required=require_output, type=Path, help='Output file' if require_output else 'Default: FASTA.altann.gff')


def parse_k(value):
    if value == 'adaptive':
        return value
    if value.isascii() and value.isdecimal() and 1 <= int(value) <= 32767:
        return int(value)
    raise argparse.ArgumentTypeError('expected an integer from 1 to 32767 or adaptive')


def search_options(k):
    """Return the native flags and the largest legal local rank."""
    if k is None:
        return ['--global-only'], 0
    if k == 'adaptive':
        return ['--adaptive-k', ADAPTIVE_K], int(ADAPTIVE_K.split(',')[-1])
    return ['--k', k], k


def oriented_jobs(job, directory, both):
    if job['coding']:
        metadata = prepare_cnn(job['fasta'], job['coding'], directory, job['scores'], job['mult'])
        return [dict(job, source_inputs=metadata, **score_paths(directory))]
    if job['psauron'] or both:
        coordinates(job)
        if job['psauron']:
            return prepare_raw(job, directory, both=both)
        return prepare_both(job, directory)
    return [job]


def decode_orientation(job, core, work, threads, search, *, k=0, raw=False, overlap=4_000_000, margin=20_000):
    """Run the constrained global path and any requested local searches."""
    coords, segment = coordinates(job)
    work.mkdir()
    paths = work / 'paths.gff'
    report = paths.with_suffix('.tsv')
    if raw:
        search.append('--raw')
    log = run_core(core, job, threads, work, '--output', paths, '--report', report, *search)
    with log.open() as handle:
        for line in handle:
            if line.startswith('search_stats'):
                print(f'{segment}\t{job["strand"]}\t{line.rstrip()}', file=sys.stderr)
    converted = work / 'converted.gff3'
    stats = convert(paths, segment, job['strand'], converted, work / 'stats.json', **coords,
                    k=k, overlap=overlap, margin=margin, raw=raw)
    return converted, report, stats, coords, segment


def add_models(database, converted):
    # SQLite bounds memory while sorting complete transcript blocks.
    # Child feature order is retained, including for reverse coordinates.
    block, key = [], None
    with converted.open() as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if fields[2] in ('transcript', 'mRNA'):
                if block:
                    database.execute('INSERT INTO models VALUES (?,?,?,?,?,?)', (*key, ''.join(block)))
                key = (fields[0], int(fields[3]), int(fields[4]), fields[6], fields[8].split(';')[0])
                block = []
            block.append(line)
        if block:
            database.execute('INSERT INTO models VALUES (?,?,?,?,?,?)', (*key, ''.join(block)))
    database.commit()


def decode(args):
    flags, max_k = search_options(args.k)
    local = max_k > 0
    if args.junctions and not args.flank_annotation:
        raise ValueError('--junctions needs --flank-annotation')
    flank = flank_rule(args.flank_annotation) if args.flank_annotation else dict(flank=args.flank)
    started = time.monotonic()
    if args.flank < 0 or args.segment_overlap < 0 or args.segment_margin < 0:
        raise ValueError('Flank and segment settings must be nonnegative')
    threads = thread_count(args)
    job = job_from_args(args)
    core = find_core(args)
    output = (args.output or Path(str(job['fasta']) + '.altann.gff')).resolve()
    targets = [output]
    if local:
        targets.extend([Path(str(output)+'.tsv'), Path(str(output)+'.json')])
    protect_inputs(job, targets, args.flank_annotation, args.junctions)
    output.parent.mkdir(parents=True, exist_ok=True)
    if local:
        metadata = dict(version=__version__, command=sys.argv, threads=threads,
                        reverse=args.reverse, both_strands=args.both_strands, raw=args.raw,
                        k=args.k, flank=flank,
                        flank_annotation=str(args.flank_annotation.resolve()) if args.flank_annotation else None,
                        junctions=str(args.junctions.resolve()) if args.junctions else None, jobs=[])
    with tempfile.TemporaryDirectory(prefix='.altann-', dir=output.parent) as temp:
        temp = Path(temp)
        jobs = oriented_jobs(job, temp / 'inputs', args.both_strands)
        database = sqlite3.connect(temp / 'merge.sqlite')
        database.execute('CREATE TABLE models (seqid TEXT, start INTEGER, finish INTEGER, strand TEXT, id TEXT, body TEXT)')
        report_path = temp / 'combined.tsv'
        if local and not jobs:
            report_path.write_text('segment\tstrand\treference_gene_index\trank\tgenes_in_path\tgene_in_path\t'
                                   'reference_start_1based\treference_end_1based\tcandidate_start_1based\t'
                                   'candidate_end_1based\tfixed_interval_score\treference_fixed_interval_score\t'
                                   'score_delta\tactual_start_score\tintron_chain\treference_intron_chain\t'
                                   'identical_to_reference\tclassification\twindow_start_1based\t'
                                   'window_end_1based\tinitial_inter_len\tsplice_site_jaccard\tsearch_k\n')
        for index, job in enumerate(jobs):
            begin = time.monotonic()
            work = temp / f'decode-{index}'
            search = [*flags, '--flank', flank['flank']]
            if args.junctions:
                junctions = temp / f'junctions-{index}.tsv'
                coords, _ = coordinates(job)
                write_junctions(args.junctions, junctions, **coords, minus=job['strand'] == 'minus')
                search += ['--flank-junctions', junctions, '--flank-junction-pad', flank['pad'],
                           '--flank-junction-cap', flank['cap'], '--flank-junction-min-fraction', 0.1]
            converted, report, stats, coords, segment = decode_orientation(
                job, core, work, threads, search, k=max_k, raw=args.raw,
                overlap=args.segment_overlap, margin=args.segment_margin)
            add_models(database, converted)
            if not local:
                continue
            with report.open() as handle, report_path.open('w' if index == 0 else 'a') as report_out:
                header = handle.readline()
                if index == 0:
                    report_out.write('segment\tstrand\t' + header)
                for line in handle:
                    report_out.write(f'{segment}\t{job["strand"]}\t{line}')
            source = {k:v for k,v in job.items() if k != 'source_inputs'}
            if job.get('source_inputs'):
                source = {k:v for k,v in source.items() if k not in FILE_KEYS}
            source.update(job.get('source_inputs', {}))
            metadata['jobs'].append(dict(inputs={k:str(v) for k,v in source.items() if v is not None},
                                          coordinates=coords, statistics=stats,
                                          seconds=time.monotonic()-begin))
        staged = temp/'result.gff3'
        with staged.open('w') as handle:
            handle.write('##gff-version 3\n')
            for (body,) in database.execute('SELECT body FROM models ORDER BY seqid,start,finish,strand,id'):
                handle.write(body)
        database.close()
        if local:
            metadata['seconds'] = time.monotonic()-started
            meta_path = temp/'metadata.json'
            meta_path.write_text(json.dumps(metadata, indent=2)+'\n')
            # Each file is replaced atomically, with the main GFF published last.
            os.replace(report_path, targets[1])
            os.replace(meta_path, targets[2])
        os.replace(staged, targets[0])
    print(f'Wrote {output}', file=sys.stderr)


def main():
    argv = sys.argv[1:]
    try:
        if argv[:1] == ['score']:
            from .score import score
            score(score_parser().parse_args(argv[1:]))
        else:
            decode(parser().parse_args(argv))
    except (ValueError, OSError, KeyError, ArithmeticError, csv.Error) as error:
        print(f'altann: error: {error}', file=sys.stderr)
        return 2
    return 0
