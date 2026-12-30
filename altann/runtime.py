"""Native decoder discovery and invocation, shared by decoding and scoring."""
import os
from pathlib import Path
import platform
import subprocess

from .strands import SCORES

ROOT = Path(__file__).resolve().parent.parent
CORE_INPUTS = ('fasta', *SCORES)


def run_core(core, job, threads, work, *options):
    command = [core, *(job[key] for key in CORE_INPUTS), '--threads', threads, *options]
    log = work / 'core.log'
    with log.open('w') as handle:
        result = subprocess.run([str(x) for x in command], cwd=work, stdout=handle, stderr=subprocess.STDOUT)
    if result.returncode:
        # Keep errors useful without printing an enormous native trace.
        with log.open('rb') as handle:
            handle.seek(max(0, log.stat().st_size - 6000))
            tail = handle.read().decode(errors='replace')
        raise ValueError(f'Command failed ({result.returncode}): {command[0]}\n{tail}')
    return log


def thread_count(args):
    if args.threads == 'auto':
        return len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else os.cpu_count() or 1
    threads = int(args.threads)
    if threads < 1:
        raise ValueError('Thread count must be positive')
    return threads


def host_platform():
    system = platform.system().lower()
    machine = platform.machine().lower()
    os_name = {'darwin': 'macos', 'linux': 'linux'}.get(system, system)
    cpu = {'x86_64': 'amd64', 'aarch64': 'arm64'}.get(machine, machine)
    return os_name, cpu


def find_core(args):
    key = '-'.join(host_platform())
    if args.core is not None:
        core = args.core
    elif ROOT.parent.name == 'share' and not (ROOT / 'prebuilt').is_dir():
        core = ROOT.parent.parent / 'bin' / 'altann-core'
    else:
        core = ROOT / 'prebuilt' / key / 'bin' / 'altann-core'
        if not core.is_file():
            core = ROOT / 'build' / 'altann-core'
    if not core.is_file() or not os.access(core, os.X_OK):
        raise ValueError(f'No executable decoder for {key} at {core}. Build from source or specify --core PATH.')
    return core.resolve()
