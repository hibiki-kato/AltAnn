# AltAnn

AltAnn finds the best gene structure across one oriented sequence. Request
local K-best alternatives by adding `--k N` or `--k adaptive`.

## Run from a checkout

From an existing clone on `main`, run

```sh
git pull --ff-only
bin/altann -f sequence.fna -c coding.tsv -s sites.tsv
```

Python 3.9+ is required. The launcher automatically selects the included
Linux or macOS decoder for x86-64 or ARM64. It works offline after checkout.
The Intel Mac build runs serially. You can also extract a
[release archive](https://github.com/hibiki-kato/AltAnn/releases/latest)
and run the same command from its top-level directory.

This writes `sequence.fna.altann.gff` (GFF3). Use `-o FILE` to choose a path.
Each call takes one FASTA record. For a reverse-complemented sequence with
matching oriented probabilities, add `--reverse` to restore genome coordinates.

AltAnn builds on **[UniAnn by Aleksey Zimin](https://github.com/alekseyzimin/UniAnn)**
and inherits its **GPLv3** license; see [AUTHORS.md](AUTHORS.md) and
[THIRD_PARTY.md](THIRD_PARTY.md).

## Build from source (optional)

Use `--core build/altann-core` to select your own build. The checkout prefers
the bundled executable even if you have an older build directory.

Requirements: a C++17 compiler with OpenMP, CMake, and Python 3.9 or later
(Linux or macOS; on macOS run `brew install cmake libomp` first).

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
bin/altann --help
```

`cmake --install build --prefix "$HOME/.local"` installs `altann` and
`altann-core`. The Makefile is a shortcut for GCC on Linux (`make -j4`).

## Quick start

The [S. pombe example](example/README.md) decodes both strands of chromosome
III from bundled PSAURON and site probabilities in about 15 seconds:

```sh
python3 example/prepare_stranded_inputs.py
bin/altann --k adaptive --input example/work/NC_003421.2 -a --threads 4 --output chr3.gff3
```

## Inputs

AltAnn reads one FASTA record and scores for it in one of three forms.

**CNN-Mamba probabilities** (one orientation). Conversion is automatic.
The three examples below use the same inputs.

```sh
bin/altann -f sequence.fna -c coding.tsv -s sites.tsv -o global.gff3
bin/altann -f sequence.fna -c coding.tsv -s sites.tsv --k 10 -o fixed.gff3
bin/altann -f sequence.fna -c coding.tsv -s sites.tsv --k adaptive -o adaptive.gff3
```

**PSAURON and site probabilities** (both strands). With `-a`, AltAnn reverse
complements the sequence and prepares scores for both strands itself:

```sh
bin/altann -f chromosome.fna -p psauron_score.csv -s sites.tsv -a --output both.gff3
```

**Processed scores** (one orientation): `out.ps.txt` (emissions) and
`out.gt.txt`, `out.ag.txt`, `out.atg.txt`, `out.stop.txt` (site scores), found
by `--input DIR` or given one by one. For a reverse-complemented input, add
`--reverse` so the output is mapped back to the original strand.

[docs/format.md](docs/format.md) describes every file, segment headers
(`chromosome__start-end-total`) and the coordinate mapping.

## Decoding options

| Option | Default | Meaning |
| --- | --- | --- |
| `--k N` | global only | Fixed number of local paths per reference gene. |
| `--k adaptive` | off | With (B,S,R,CAP) = (5,20,0.1,40), a gene with n CDS exons gets K = min(CAP, ⌈B + S(e^{R(n−1)} − 1)⌉): 5 for one exon, 10 for three, 35 for ten. |
| `--flank N` | 1000 | Bases searched on each side of a reference gene. |
| `--flank-annotation GFF` | | Set the flank from a species annotation (for example EviAnn): intron p90 + terminal CDS exon p90. Replaces `--flank`. |
| `--junctions BED` | | With `--flank-annotation`: RNA junctions (EviAnn `genome.fna.junc.bed`) that leave a reference gene widen that side to their far end plus the terminal exon p90, if their reads reach 0.1 × the median of the gene's own introns; at most max(intron p99, flank). |
| `--raw` | | Keep every gene of every path, without the overlap, length and duplicate filters. |
| `--threads N` | all CPUs | Loci decoded in parallel; output does not depend on it. |

The flank rule needs no reference annotation and no per-species tuning. On
Dmel, human and A. thaliana it found the most exact RefSeq extensions of the
rules tried (2026-11-27). For human EviAnn it gives a 15.6 kb flank, 416 bp pad
and 91 kb cap.

## How it works

The model has seven states: intergenic `N`, exon `E0–E2` and intron `I0–I2`
by codon frame. A gene starts at ATG, may have introns (GT…AG, at least 40 bp),
and ends at an in-frame stop codon; no in-frame stop may occur inside the coding
sequence, including codons split by an intron. Each base adds its state's
emission score; starts, splice sites and stops add their site scores.

Both searches are exact. The global search finds the single best path. Each
local search finds the best K paths in a window that starts and ends in `N`
around one global gene. [docs/algorithm.md](docs/algorithm.md) explains the
algorithm: a Viterbi search over segments. On human chr21+ the whole run
(global path and K=10 at 140 loci) takes 20 s and 0.44 GB.

A local path may contain several genes; only genes sharing a CDS base with the
reference are reported, and paths giving the same transcripts are collapsed.
The exporter drops one- and two-exon models with a CDS of 150 bases or fewer.
Models with three or more exons have no length cutoff. It removes repeated intron chains
within a locus. Ranks keep their decoder values, so a locus can show gaps and
fewer than K models.

## Output

`out.gff3` holds transcript, exon and CDS records in genome coordinates. Scores
are attributes:

| Attribute | Meaning |
| --- | --- |
| `kbest_rank` | 0 for the global-best gene, 1..K for alternatives |
| `kbest_score` | Score of the whole local path |
| `kbest_reference_score` | Global-best path scored on the same window |
| `kbest_delta` | `kbest_score − kbest_reference_score`; 0 when the window holds only the global-best path |
| `kbest_origin` | `altann_best` or `local_kbest` |
| `kbest_locus`, `kbest_gene_in_path` | Locus and gene identifiers |
| `kbest_splice_jaccard` | Shared donor and acceptor sites with the reference, \|∩\|/\|∪\| |

Scores are log scores of whole paths, not probabilities; compare them within a
locus. Only runs with `--k` write two extra files. `out.gff3.tsv` lists every candidate before export filtering (in input
coordinates, with the search window and its `search_k`), and `out.gff3.json`
records inputs, options, counts and times.

## Score supplied models

`altann score` scores existing CDS models (for example EviAnn isoforms) instead
of searching:

```sh
bin/altann score --input /path/to/scores --models eviann.gff3 --output eviann.scores.tsv
```

Each model replaces the global-best genes it overlaps, and both paths are
scored on the same window; `delta` equals `kbest_delta` for a decoded
alternative. Models outside the model's rules (for example a non-canonical
donor) are reported as `forbidden` with the first failing transition.

## Source layout

| Path | Content |
| --- | --- |
| `src/model.cpp` | The model, one transition at a time (`evaluate_transition`) |
| `src/search.cpp` | Exact global and local K-best search |
| `src/local.cpp` | Windows, ranking and output per locus |
| `src/score.cpp` | Scoring supplied models |
| `altann/` | Python frontend: input preparation, flank rule, GFF3 export |
| `tests/` | `test_search.cpp` checks the search against full-history Viterbi on random sequences; the Python tests run the CLI |
