# AltAnn

AltAnn predicts gene structures in one genomic sequence. It returns the best
gene model, and with `--k` also the next-best alternatives around each gene.

## Run

Python 3.9+ is needed. No build is needed: the checkout already has the decoder
for Linux and macOS (x86-64 and ARM64).

```sh
git pull --ff-only
bin/altann -f sequence.fna -c coding.tsv -s sites.tsv            # best gene models
bin/altann -f sequence.fna -c coding.tsv -s sites.tsv --k adaptive  # plus alternatives
```

The output is `sequence.fna.altann.gff` (GFF3); `-o FILE` sets another path.
A [release archive](https://github.com/hibiki-kato/AltAnn/releases/latest) works the same way.

## Try the example

Both strands of *S. pombe* chromosome III, in about 15 seconds
([details](example/README.md)):

```sh
python3 example/prepare_stranded_inputs.py
bin/altann --k adaptive --input example/work/NC_003421.2 -a --threads 4 --output chr3.gff3
```

## Inputs

| Input | Options |
| --- | --- |
| CNN-Mamba probabilities (one strand) | `-f sequence.fna -c coding.tsv -s sites.tsv` |
| PSAURON and site probabilities (both strands) | `-f chromosome.fna -p psauron_score.csv -s sites.tsv -a` |
| Already processed scores | `--input DIR` |

## Common options

| Option | Meaning |
| --- | --- |
| `--k N` / `--k adaptive` | Also report up to N alternatives per gene (adaptive: more for genes with more exons) |
| `--threads N` | Parallel workers (default: all CPUs) |
| `-o FILE` | Output path |

In the output, `kbest_rank=0` is the best model and 1, 2, ... are alternatives;
`kbest_delta` is how much worse an alternative scores.

`altann score` scores existing models (for example EviAnn isoforms) instead of searching.

## More

- [docs/usage.md](docs/usage.md): all options, input forms, output columns, filters, building from source
- [docs/format.md](docs/format.md): file formats and coordinates
- [docs/algorithm.md](docs/algorithm.md): how the exact search works

| Folder | What it is |
| --- | --- |
| `bin/` | The `altann` command |
| `altann/` | Python part: input preparation and GFF3 output |
| `src/` | C++ decoder source |
| `prebuilt/` | Ready-built decoders, updated by each release |
| `tests/`, `example/`, `docs/` | Tests, the S. pombe example, documentation |

## License

AltAnn builds on [UniAnn by Aleksey Zimin](https://github.com/alekseyzimin/UniAnn)
and is GPLv3; see [AUTHORS.md](AUTHORS.md) and [THIRD_PARTY.md](THIRD_PARTY.md).
