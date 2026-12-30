"""Exercise an unpacked release outside the source tree."""
from pathlib import Path
import subprocess
import sys
import tempfile

from fixtures import write_fixture


def check(binary):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        paths = write_fixture(root / 'source')
        with (root / 'coding.txt').open('w') as coding:
            for n in range(1200):
                frame = [0.01] * 3
                frame[n % 3] = 0.96
                print('fixture', n + 1, '+', *frame, 0.01, sep='\t', file=coding)
        with (root / 'scores.txt').open('w') as sites:
            for key, kind in [('atg', 'start'), ('stop', 'stop'), ('gt', 'donor'), ('ag', 'acceptor')]:
                for line in paths[key].read_text().splitlines():
                    print('fixture', int(line.split()[0]) + 1, '+', kind, key, 0.99, sep='\t', file=sites)
        inputs = ['-f', paths['fasta'], '-c', 'coding.txt', '-s', 'scores.txt']
        for orientation in ([], ['--reverse']):
            result = subprocess.run([binary, *inputs, *orientation], cwd=root,
                                    capture_output=True, text=True)
            assert result.returncode == 0, result.stderr
            assert 'window_bases=0\t' in result.stderr, result.stderr
            out = Path(str(paths['fasta']) + '.altann.gff')
            assert not Path(str(out) + '.tsv').exists()
            assert not list(out.parent.glob('.altann-*'))
            subprocess.run([binary, *inputs, *orientation, '--k', '2',
                            '--output', 'local.gff'], cwd=root, check=True)
            def records(path):
                return sorted(tuple(row.split('\t')[:8]) for row in path.read_text().splitlines()
                              if row and not row.startswith('#') and '.reference.' in row)
            assert out.read_text().count('kbest_rank=0;') == 2, out.read_text()
            assert 'local_kbest' not in out.read_text()
            assert records(out) == records(root / 'local.gff') and records(out)
            subprocess.run([binary, *inputs, *orientation, '--k', 'adaptive',
                            '-o', 'adaptive.gff'], cwd=root, check=True)
            assert records(out) == records(root / 'adaptive.gff')
            assert 'mean_k=0' in result.stderr
            assert not Path(str(out) + '.json').exists()


if __name__ == '__main__':
    check(Path(sys.argv[1]).resolve())
