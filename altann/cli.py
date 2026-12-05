"""Decode and score gene models from sequence and coding and splice scores."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import time

from . import __version__
from .convert import SEGMENT, convert
from .policy import load_adaptive_k_policy

ROOT = Path(__file__).resolve().parent.parent
FILE_KEYS = ('fasta', 'psauron', 'scores', 'emissions', 'gt', 'ag', 'atg', 'stop')
FILE_HELP = {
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
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version', action='version', version=f'AltAnn {__version__}')
    sub = p.add_subparsers(dest='command', required=True)
    d = sub.add_parser('decode', help='Decode one sequence using PSAURON/site probabilities or processed scores.',
                       description='Decode from scores. Standard GFF3 output omits CDS of 50 codons or fewer.')
    add_input_arguments(d)
    d.add_argument('-m', '--mult', type=float, default=2.71828182845905,
                   help='Site probability multiplier before logarithmic scaling, between 1 and 100 (default: exp(1)).')
    d.add_argument('-a', '--all-prob', dest='both_strands', action='store_true',
                   help='Decode both strands from the original FASTA and strand-tagged scores or six-frame probabilities.')
    d.add_argument('--k', type=int, default=None, help='Retained paths per state (default: 10).')
    d.add_argument('--adaptive-k-policy', type=Path, help='Opt-in adaptive K policy JSON; --k, if supplied, must match its cap.')
    d.add_argument('--metadata-states', action='store_true', help='Exact K-best: keep K paths per state and transition-relevant metadata (lengths, exon origin, spliced codon).')
    d.add_argument('--verify-exact', action='store_true', help=argparse.SUPPRESS)
    baseline = d.add_mutually_exclusive_group()
    baseline.add_argument('--exact-baseline', dest='coarse_baseline', action='store_false',
                          help='Use the exact K=1 reference decoder (default).')
    baseline.add_argument('--coarse-baseline', action='store_true',
                          help='Use the seven-state reference decoder for comparisons.')
    d.set_defaults(coarse_baseline=False)
    d.add_argument('--spill-dir', type=Path, help='Directory for traceback spill files (default: beside the output).')
    d.add_argument('--raw', action='store_true',
                   help='Inspect complete genes by path rank, bypassing CDS overlap, length and duplicate filters.')
    d.add_argument('--traceback-memory', type=int, default=1024, metavar='MB', help='Traceback memory shared by concurrent loci; tracebacks that do not fit spill to a temporary file beside the output (default: 1024).')
    d.add_argument('--segment-overlap', type=int, default=4_000_000)
    d.add_argument('--segment-margin', type=int, default=20_000)
    s = sub.add_parser('score', help='Score supplied CDS models (for example EviAnn isoforms) against the global-best path.')
    add_input_arguments(s, keys=tuple(k for k in FILE_KEYS if k not in ('psauron', 'scores')))
    s.add_argument('--models', required=True, type=Path,
                   help='GFF3/GTF-like annotation whose transcript CDS chains are scored; only models on this sequence and orientation are used.')
    s.set_defaults(both_strands=False, mult=2.71828182845905, psauron=None, scores=None)
    r = sub.add_parser('prepare', help='Write decoder inputs (out.ps.txt and site scores) for one oriented sequence '
                                       'from calibrated CNN-Mamba probabilities, without a further temperature.')
    r.add_argument('-f', '--fasta', required=True, type=Path, help='FASTA containing exactly one oriented sequence.')
    r.add_argument('-c', '--coding-frame', required=True, type=Path,
                   help='CNN-Mamba frame table: chrom position_1based strand frame0..2 noncoding '
                        '[predicted_state], + labels, one row per base (header optional).')
    r.add_argument('-s', '--scores', type=Path,
                   help='Site probability table: chrom pos strand type motif prob [rescaled_prob]. '
                        'Without it only out.ps.txt is written.')
    r.add_argument('-m', '--mult', type=float, default=2.71828182845905,
                   help='Site probability multiplier before logarithmic scaling, between 1 and 100 (default: exp(1)).')
    r.add_argument('--output', required=True, type=Path, help='New or empty directory for sequence.fna and out.*.txt.')
    return p


def prepare(args):
    from .preprocess import prepare_cnn
    started = time.monotonic()
    metadata = prepare_cnn(args.fasta, args.coding_frame, args.output, args.scores, args.mult)
    metadata.update(version=__version__, command=sys.argv, seconds=time.monotonic() - started)
    (args.output / 'prepare.json').write_text(json.dumps(metadata, indent=2) + '\n')
    print(f'Wrote {args.output}', file=sys.stderr)


def add_input_arguments(d, keys=FILE_KEYS):
    d.add_argument('--input', type=Path, help='Directory containing exactly one sequence and its scores; prefer processed out.ps.txt when present.')
    for key in keys:
        names = ('--' + key.replace('_', '-'),)
        if key in ('fasta', 'psauron', 'scores'):
            names += ({'fasta': '-f', 'psauron': '-p', 'scores': '-s'}[key],)
        d.add_argument(*names, type=Path, help=FILE_HELP[key])
    d.add_argument('--reverse', action='store_true', help='Input is already reverse complemented; map output coordinates back and use the negative strand.')
    d.add_argument('--seqid', help='Chromosome identifier used in exported GFF3.')
    d.add_argument('--offset', type=int, help='Zero-based segment start in the original chromosome.')
    d.add_argument('--sequence-length', type=int, help='Full original chromosome length.')
    d.add_argument('--flank', type=int, default=1000)
    d.add_argument('--threads', default='auto', help='Native worker count or auto (available CPUs).')
    d.add_argument('--core', type=Path, help='Path to altann-core.')
    d.add_argument('--output', required=True, type=Path)


def unique(directory, patterns, label, required=False):
    found = sorted({p.resolve() for pattern in patterns for p in directory.glob(pattern) if p.is_file()})
    if len(found) > 1:
        raise ValueError(f'Ambiguous {label} in {directory}; specify its path explicitly: {found}')
    if required and not found:
        raise ValueError(f'Missing {label} in {directory}')
    return found[0] if found else None


def job_from_args(args):
    if args.both_strands and args.reverse:
        raise ValueError('--reverse cannot be combined with --all-prob')
    job = {key: getattr(args, key).resolve() if getattr(args, key) else None
           for key in FILE_KEYS}
    directory = args.input.resolve() if args.input else (job['fasta'].parent if job['fasta'] else None)
    if directory is None:
        raise ValueError('Supply --input or --fasta with its matching score files')
    if not directory.is_dir():
        raise ValueError(f'Input directory does not exist: {directory}')
    if not job['fasta']:
        job['fasta'] = unique(directory, ('*.fa', '*.fasta', '*.fna'), 'FASTA', True)
    processed = ('emissions', 'gt', 'ag', 'atg', 'stop')
    if job['psauron'] or job['scores']:
        if any(job[key] for key in processed):
            raise ValueError('PSAURON/site probabilities cannot be combined with processed score arguments')
        raw = True
    else:
        raw = not any(job[key] for key in processed) and not (directory / 'out.ps.txt').is_file()
    if raw:
        if not math.isfinite(args.mult) or not 1 <= args.mult <= 100:
            raise ValueError('--mult must be a finite number between 1 and 100')
        if not job['psauron']:
            job['psauron'] = unique(directory, ('psauron_score.csv',), 'PSAURON scores', True)
        if not job['scores']:
            job['scores'] = unique(directory, ('sites*.tsv', '*_sites.tsv', 'scores.txt'), 'site probabilities', True)
    else:
        for key, filename in [('emissions', 'out.ps.txt'), ('gt', 'out.gt.txt'),
                              ('ag', 'out.ag.txt'), ('atg', 'out.atg.txt'), ('stop', 'out.stop.txt')]:
            if not job[key]:
                job[key] = unique(directory, (filename,), key, True)
    for key in FILE_KEYS:
        if job[key] and not job[key].is_file():
            raise ValueError(f'Missing {key} file: {job[key]}')
    job.update(strand='minus' if args.reverse else 'plus', seqid=args.seqid,
               offset=args.offset, sequence_length=args.sequence_length, mult=args.mult)
    return job


def coordinates(job):
    """Read one oriented sequence and determine its original genomic interval."""
    header, length = None, 0
    with job['fasta'].open() as handle:
        for line in handle:
            if line.startswith('>'):
                if header is not None:
                    raise ValueError('Each job requires exactly one FASTA record')
                parts = line[1:].split()
                if not parts:
                    raise ValueError('FASTA header has no sequence identifier')
                header = parts[0]
            elif line.strip():
                if header is None:
                    raise ValueError('Sequence found before FASTA header')
                length += len(''.join(line.split()))
    if not header or not length:
        raise ValueError('Empty FASTA sequence')
    match = SEGMENT.fullmatch(header)
    if match:
        seqid, offset, end, total = match.groups()
        offset, end, total = int(offset), int(end), int(total)
        if end - offset != length:
            raise ValueError(f'Segment header disagrees with FASTA length: {header}')
    else:
        seqid, offset, total = header, 0, length
    seqid = job.get('seqid') or seqid
    offset = int(job['offset']) if job.get('offset') not in (None, '') else offset
    total = int(job['sequence_length']) if job.get('sequence_length') not in (None, '') else total
    if not 0 <= offset < offset + length <= total:
        raise ValueError('Invalid offset, sequence length, or segment bounds')
    return dict(chromosome=seqid, offset=offset, length=length, total=total,
                segmented=bool(match) or offset != 0 or offset + length != total), job.get('segment') or job.get('id') or header


def run_process(command, log, cwd):
    with log.open('w') as handle:
        result = subprocess.run([str(x) for x in command], cwd=cwd, stdout=handle, stderr=subprocess.STDOUT)
    if result.returncode:
        # Keep errors useful without printing an enormous native trace.
        with log.open('rb') as handle:
            handle.seek(max(0, log.stat().st_size - 6000))
            tail = handle.read().decode(errors='replace')
        raise ValueError(f'Command failed ({result.returncode}): {command[0]}\n{tail}')


def thread_count(args):
    threads = (len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else os.cpu_count() or 1) if args.threads == 'auto' else int(args.threads)
    if threads < 1:
        raise ValueError('Thread count must be positive')
    return threads


def find_core(args):
    core = args.core or (ROOT / 'build' / 'altann-core')
    if not Path(core).is_file():
        installed_core = ROOT.parent.parent / 'bin' / 'altann-core'
        if args.core is None and ROOT.parent.name == 'share' and installed_core.is_file():
            core = installed_core
        else:
            core = shutil.which('altann-core') if args.core is None else None
    if not core:
        raise ValueError('altann-core was not found; build it first or specify --core')
    return Path(core).resolve()


def decode(args):
    adaptive_policy = None
    adaptive_spec = None
    if getattr(args, 'adaptive_k_policy', None) is not None:
        policy_path = args.adaptive_k_policy.resolve()
        adaptive_policy, adaptive_spec = load_adaptive_k_policy(policy_path)
        if args.k is not None and args.k != adaptive_policy['cap']:
            raise ValueError('--k must equal the adaptive K policy cap')
        args.k = adaptive_policy['cap']
    elif args.k is None:
        args.k = 10
    started = time.monotonic()
    if not 1 <= args.k <= 32767 or args.flank < 0 or args.segment_overlap < 0 or args.segment_margin < 0:
        raise ValueError('K must be between 1 and 32767; flank and segment settings must be nonnegative')
    if args.traceback_memory < 0:
        raise ValueError('--traceback-memory must be nonnegative')
    threads = thread_count(args)
    job = job_from_args(args)
    core = find_core(args)
    output = args.output.resolve()
    targets = [output, Path(str(output)+'.tsv'), Path(str(output)+'.json')]
    inputs = {Path(v).resolve() for k, v in job.items() if k in FILE_KEYS and v}
    if adaptive_policy is not None:
        inputs.add(policy_path)
    if any(t in inputs or (t.exists() and any(t.samefile(p) for p in inputs)) for t in targets):
        raise ValueError('Output paths must not overwrite input files')
    output.parent.mkdir(parents=True, exist_ok=True)
    metadata = dict(version=__version__, command=sys.argv, threads=threads,
                    reverse=args.reverse, both_strands=args.both_strands, raw=args.raw,
                    reference_mode='coarse' if args.coarse_baseline else 'exact', jobs=[])
    if adaptive_policy is not None:
        metadata['adaptive_k_policy'] = {'source_path': str(policy_path), 'policy': adaptive_policy}
    with tempfile.TemporaryDirectory(prefix='.altann-', dir=output.parent) as temp:
        temp = Path(temp)
        if job['psauron']:
            from .preprocess import prepare_raw
            coordinates(job)
            jobs = prepare_raw(job, temp / 'inputs', both=args.both_strands)
        elif args.both_strands:
            from .strands import prepare_both
            coordinates(job)
            jobs = prepare_both(job, temp / 'inputs')
        else:
            jobs = [job]
        database = sqlite3.connect(temp / 'merge.sqlite')
        database.execute('CREATE TABLE models (seqid TEXT, start INTEGER, finish INTEGER, strand TEXT, id TEXT, body TEXT)')
        report_path = temp / 'combined.tsv'
        if not jobs:
            report_path.write_text('segment\tstrand\treference_gene_index\trank\tgenes_in_path\tgene_in_path\t'
                                   'reference_start_1based\treference_end_1based\tcandidate_start_1based\t'
                                   'candidate_end_1based\tfixed_interval_score\treference_fixed_interval_score\t'
                                   'score_delta\tactual_start_score\tintron_chain\treference_intron_chain\t'
                                   'identical_to_reference\tclassification\twindow_start_1based\t'
                                   'window_end_1based\tinitial_inter_len\tsplice_site_jaccard' +
                                   ('\tsearch_k' if adaptive_spec is not None else '') + '\n')
        for index, job in enumerate(jobs):
            begin = time.monotonic()
            coords, segment = coordinates(job)
            work = temp / f'decode-{index}'
            work.mkdir()
            scores = {key: job[key] for key in ('emissions', 'gt', 'ag', 'atg', 'stop')}
            raw = work/'paths.gff'
            report = raw.with_suffix('.tsv')
            command = [core, job['fasta'], *(scores[key] for key in ('emissions','gt','ag','atg','stop')),
                       '--k', args.k, '--flank', args.flank, '--threads', threads, '--output', raw, '--report', report]
            if adaptive_spec is not None:
                command.extend(['--adaptive-k', adaptive_spec])
            command.extend(['--traceback-memory', args.traceback_memory])
            if args.raw:
                command.append('--raw')
            if args.metadata_states:
                command.append('--metadata-states')
            if args.verify_exact:
                command.append('--verify-exact')
            if args.coarse_baseline:
                command.append('--coarse-baseline')
            if getattr(args, 'spill_dir', None):
                command.extend(['--spill-dir', args.spill_dir.resolve()])
            run_process(command, work/'decoder.log', work)
            # Surface the decoder's search summary (time, retained paths).
            with (work/'decoder.log').open() as handle:
                for line in handle:
                    if line.startswith('search_stats'):
                        print(f'{segment}\t{job["strand"]}\t{line.rstrip()}', file=sys.stderr)
            converted = work/'converted.gff3'
            stats = convert(raw, segment, job['strand'], converted, work/'stats.json', **coords,
                            k=args.k, overlap=args.segment_overlap, margin=args.segment_margin, raw=args.raw)
            with report.open() as handle, report_path.open('w' if index == 0 else 'a') as report_out:
                header = handle.readline()
                if index == 0:
                    report_out.write('segment\tstrand\t' + header)
                for line in handle:
                    report_out.write(f'{segment}\t{job["strand"]}\t{line}')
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
        metadata['seconds'] = time.monotonic()-started
        meta_path = temp/'metadata.json'
        meta_path.write_text(json.dumps(metadata, indent=2)+'\n')
        # Each file is replaced atomically, with the main GFF published last.
        os.replace(report_path, targets[1])
        os.replace(meta_path, targets[2])
        os.replace(staged, targets[0])
    print(f'Wrote {output}', file=sys.stderr)


def main():
    args = parser().parse_args()
    try:
        if args.command == 'score':
            from .score import score
            score(args)
        elif args.command == 'prepare':
            prepare(args)
        else:
            decode(args)
    except (ValueError, OSError, KeyError, ArithmeticError, csv.Error) as error:
        print(f'altann: error: {error}', file=sys.stderr)
        return 2
    return 0
