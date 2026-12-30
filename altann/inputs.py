"""Resolve source files and genomic coordinates for an oriented decoder job."""

from .convert import SEGMENT
from .runtime import CORE_INPUTS
from .strands import SCORES, score_paths

FILE_KEYS = (*CORE_INPUTS, 'psauron', 'scores', 'coding')


def protect_inputs(job, targets, *extra):
    inputs = [job[key] for key in FILE_KEYS if job.get(key)]
    inputs.extend(path.resolve() for path in extra if path)
    for target in targets:
        if target in inputs or (target.exists() and any(target.samefile(path) for path in inputs)):
            raise ValueError('Output paths must not overwrite input files')


def unique(directory, patterns, label):
    found = sorted({p.resolve() for pattern in patterns for p in directory.glob(pattern) if p.is_file()})
    if len(found) > 1:
        raise ValueError(f'Ambiguous {label} in {directory}; specify its path explicitly: {found}')
    if not found:
        raise ValueError(f'Missing {label} in {directory}')
    return found[0]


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
        job['fasta'] = unique(directory, ('*.fa', '*.fasta', '*.fna'), 'FASTA')
    processed = any(job[key] for key in SCORES)
    if job['coding']:
        if args.input or args.both_strands or job['psauron'] or processed:
            raise ValueError('Use -c with one oriented FASTA and site table only')
        if not job['scores']:
            raise ValueError('-c requires -s')
    elif job['psauron'] or job['scores'] or (
            not processed and not (directory / 'out.ps.txt').is_file()):
        if processed:
            raise ValueError('PSAURON/site probabilities cannot be combined with processed score arguments')
        if not job['psauron']:
            job['psauron'] = unique(directory, ('psauron_score.csv',), 'PSAURON scores')
        if not job['scores']:
            job['scores'] = unique(directory, ('sites*.tsv', '*_sites.tsv', 'scores.txt'), 'site probabilities')
    else:
        for key, path in score_paths(directory).items():
            job[key] = job[key] or path.resolve()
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
