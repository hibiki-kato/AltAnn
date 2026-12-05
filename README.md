# AltAnn

Alternative gene annotations through local K-best Viterbi decoding.

AltAnn reads emission and transition scores and produces scored alternative gene models
in GFF3. A C++17 core handles dynamic programming and parallel local searches;
a Python standard-library frontend prepares probabilities or reads processed scores and exports
annotations in original genome coordinates. Each invocation decodes one FASTA
record, with strand-tagged processed inputs supported by `-a` / `--all-prob`. No UniAnn
executable is required.

AltAnn builds on **[UniAnn by Aleksey Zimin](https://github.com/alekseyzimin/UniAnn)**
and inherits its **GPLv3** license. Original author credits are retained;
see [AUTHORS.md](AUTHORS.md) and [source provenance](THIRD_PARTY.md).

Try the [S. pombe example](example/README.md) to decode chromosome III using
supplied score files in one both-strand run.

## Install a release

Release packages target Linux/macOS on amd64/arm64. Download the matching
archive from [Releases](https://github.com/hibiki-kato/AltAnn/releases), extract
it, and run its `bin/altann` launcher. The native decoder and its OpenMP runtime
are included: **users do not need a compiler or a separate OpenMP installation**.

```sh
tar -xzf altann-linux-amd64.tar.gz
altann-linux-amd64/bin/altann decode --input /path/to/scores \
  --k 10 --threads auto --output alternatives.gff3
```

Python 3.9 or later is needed for the frontend, with no additional Python
packages. Perl and PSAURON are not required. Release archives are directory
packages containing a native executable and a Python frontend. Linux release builds use Ubuntu 22.04 (glibc 2.35);
macOS packages are built on macOS 15. Older systems have not been validated.

## Build from source (developers)

Targets: **Linux and macOS, each on amd64 (x86_64) and arm64 (aarch64)**.
Requirements: a C++17 compiler with OpenMP, CMake, and Python 3.9 or later.

```sh
git clone https://github.com/hibiki-kato/AltAnn.git
cd AltAnn
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
bin/altann --help
```

On macOS, install the build tools and OpenMP runtime first:

```sh
xcode-select --install
brew install cmake libomp python
```

Both Apple Silicon and Intel Homebrew prefixes are detected. For a custom
OpenMP installation, configure with `-DCMAKE_PREFIX_PATH=/path/to/libomp`.
Linux users need their distribution's C++ compiler and OpenMP development
package. The optional Makefile is a shortcut for GCC on Linux (`make -j4`).

Optional installation into a user-owned prefix:

```sh
cmake --install build --prefix "$HOME/.local"
```

The source build avoids `-march=native` so it does not deliberately restrict
the executable to the build machine's CPU. CI builds and tests all four target
OS/architecture combinations. Main-branch builds produce downloadable package
artifacts. After the tested version is merged into main, CI automatically tags
and publishes a new version as a GitHub Release. Existing versions are not
overwritten; see [maintenance](docs/maintenance.md).

## Opt-in adaptive K

The source implementation can choose K separately for each local locus from
the global reference CDS exon count E. Supply `--adaptive-k-policy policy.json`:

```json
{
  "schema": "dna-adaptive-k-v1",
  "family": "shifted_exponential",
  "base": 5,
  "scale": 20,
  "rate": 0.1,
  "cap": 40
}
```

This example uses `min(cap, ceil(base + scale * expm1(rate * (E - 1))))`.
A linear policy uses `"family": "linear"`, `"base"`, `"slope"`, and `"cap"`.
These are configurable examples, not species-independent defaults. The policy
is applied inside the native local search; it needs no reference annotation.

```sh
bin/altann decode --input /path/to/scores \
  --metadata-states --adaptive-k-policy policy.json --threads auto \
  --core /path/to/new/build/altann-core --output alternatives.gff3
```

The policy supplies the hard K cap. If `--k` is also given, it must equal that
cap. Per-candidate TSV rows include `search_k`, and the JSON sidecar records the
policy and its source path. Without a policy, fixed K still defaults to 10 and
the ordinary output format is unchanged. Rebuild the source core before using
this option with an older installed binary.

## Prepare inputs

`altann prepare` writes `sequence.fna`, `out.ps.txt` and, with `--scores`, the
four site tables for one oriented sequence, straight from calibrated cnn-mamba
probabilities. It uses the supplied probabilities directly. See the [score format](docs/format.md).

```sh
bin/altann prepare --fasta plus/sequence.fna --coding-frame plus/coding.tsv \
  --scores plus/sites.tsv --output plus-inputs
bin/altann decode --input plus-inputs --output alternatives.gff3
```

The coding table needs one `+`-labelled row per base with contiguous 1-based
positions and the FASTA identifier in its first column; the header is optional.
`prepare.json` records the inputs, multiplier and site factor.
`tests/data/cnn-input/` holds the upstream `f126cc8` oracle outputs.

## Legacy PSAURON inputs on both strands

Supply the original FASTA, a six-frame PSAURON CSV generated with PSAURON
`-a`, and a site probability table containing both `+` and `-` rows:

```sh
bin/altann decode -f chromosome.fna -p psauron_score.csv -s sites.tsv -a \
  --k 10 --threads auto --output alternatives.gff3
```

`-a` (`--all-prob`) reverse complements the FASTA and prepares emission and
transition scores internally using UniAnn's preprocessing rules. It computes
an independent global reference path for each, and writes one sorted GFF3.
The diagnostic TSV contains both strands and the JSON records both jobs and their
original input paths. For an already oriented negative-strand input, use
`--reverse` in a separate run.

The site table uses `chrom pos strand type motif prob` columns, with an optional
seventh rescaled probability column. Positions are one based in the original
FASTA and mark the first motif base when read along the indicated strand.
Sequence identifiers must match the FASTA. `-m` (`--mult`) controls probability
rescaling as in UniAnn; the default is exp(1). Strands without a donor with a
positive rescaled score are skipped. See the
[detailed input contract](docs/format.md#both-strand-scores).

## Decode processed scores

```sh
bin/altann decode --input /path/to/scores \
  --k 10 --flank 1000 --threads auto --output alternatives.gff3
```

The input contains one FASTA record, `out.ps.txt` and the four site-score
tables (`out.gt.txt`, `out.ag.txt`, `out.atg.txt`, `out.stop.txt`). All files must
describe the same sequence and orientation. Specify individual files with
`--fasta`, `--emissions`, `--gt`, `--ag`, `--atg` and `--stop`.
The score directory may also contain archived annotations. AltAnn computes
its own rank-0 reference from the score tables.

## Existing oriented inputs

**Before using `--reverse`, you must supply a reverse-complemented FASTA.**
Reverse complement means reversing the sequence and replacing each base with
its complement (A to T, T to A, C to G, G to C). Reversing the base order alone is insufficient.
This flag only maps the output; the both-strand mode above prepares both
orientations from the original sequence.

In this existing mode, one invocation processes one orientation. To annotate
the opposite strand,
first reverse complement the FASTA outside AltAnn and produce scores
for that sequence. Supply those files in a separate invocation with `--reverse`:

```sh
bin/altann decode --input /path/to/reverse-scores \
  --reverse \
  --threads 8 --output reverse.alternatives.gff3
```

The reverse FASTA and score files must all use the reverse input's coordinates. AltAnn trusts that these inputs have been prepared
consistently. `--reverse` changes the output mapping only: annotations are
reported on the original sequence with strand `-`. It does not transform
input sequence or scores. Without the flag, output uses strand `+`.
Orientation is never inferred from filenames.

For a complete sequence of length `L`, an input interval `[start, end]` becomes
`[L - end + 1, L - start + 1]` in the output GFF. These coordinates are one based
and inclusive. CDS phase is preserved. Use `--seqid` if the reverse FASTA has a
different identifier from the original chromosome.

Headers of the form `chromosome__start-end-total` carry zero-based half-open
segment coordinates. Other headers use the complete sequence by default;
`--seqid`, `--offset`, and `--sequence-length` specify an explicit mapping.
Reverse coordinates are reflected within the supplied segment, then shifted
by its offset. For segmented input, midpoint ownership and internal-edge
exclusion use `--segment-overlap 4000000` and `--segment-margin 20000`. Set these
to the segmentation settings used when preparing the inputs.

Run additional sequences separately. The both-strand mode combines both
orientations of the same sequence in one output.

## Model and selection

The model has seven coarse states:
`N, E0, E1, E2, I0, I1, I2`. The emission table has five scores per position:
`N, E0, E1, E2, I`; the intron score is shared by all three intron frames.
An optional final nucleotide column is accepted. Positions in score tables
are zero-based; sparse transition files contain `position score` pairs. These
position-dependent scores work with UniAnn's transition rules; they are not a
fixed 7-by-7 transition matrix.

The fixed transition thresholds are `MIN_INTRON = 40`, `MIN_EXON = 3`,
`MIN_INTER = 30` and `MIN_SINGLE = 100`. These govern which paths the
decoder may take. The minimum exported CDS length is applied separately.

The chromosome-wide reference path uses exact K=1. Its states include the
length, exon origin and spliced-codon history that can affect subsequent
transitions. `--coarse-baseline` selects the seven-state reference decoder
for comparisons. Local search retains K paths per coarse state by default.
Set `--metadata-states` to retain K paths per metadata-augmented state and
compute the exact local top K. The default K is 10.

The default search includes each reference gene plus at most 1,000 intergenic
bases on each side, clipped by neighboring coding states and sequence ends.
This also excludes incomplete terminal genes from a neighboring locus's flank. Both local
end states are N. Boundary history comes from the global N prefix. A start
codon may not extend before the local window. Complete genes are exported;
partial terminal predictions are not completed by this local search.

An alternative is retained only if its CDS shares at least one genomic base
with the CDS of its own global-best reference transcript, on the same sequence
and strand. Overlapping start-to-stop spans alone are insufficient: independent
ORFs entirely inside a reference intron or in the intergenic flanks are excluded.
A local path can contain several genes; only overlapping alternatives are ranked and exported,
while their scores remain scores of the complete local path. Diagnostic
`genes_in_path` and `gene_in_path` describe that original path.

The diagnostic TSV column `splice_site_jaccard` compares each candidate with
its global-best reference: donor and acceptor positions are compared as
separate sets, |shared| / |union|. Start and stop codons are ignored; two
intronless models score 1, and an intronless model against a spliced one
scores 0. It is reported only; no candidate is filtered on it. The final
GFF3 carries it as `kbest_splice_jaccard`, rounded to six significant
digits (1 for references).

### Export selection

1. The decoder discards local genes with no shared CDS base with their
   reference and collapses paths that give the same set of retained
   transcript structures. It keeps the highest-scoring path.
2. The GFF exporter drops any reference or candidate CDS with **150 coding
   bases or fewer (50 codons)**. It sums the inclusive lengths of all CDS
   features, regardless of exon count. For segmented input, it also applies
   the segment ownership rule before deduplicating.
3. Within each locus the exporter visits rank 0 first, then candidates in
   ascending rank. Spliced models with the same ordered intron chain keep
   the earliest eligible rank, even if their start or stop differs. Single-exon
   models are duplicates only when their exon overlaps an already retained
   single-exon model of the same locus. A filtered transcript cannot suppress
   a later transcript.

Ranks remain the decoder's ranks, so filtering can leave gaps and a locus
can emit fewer than K models. The diagnostic TSV precedes GFF export filtering.

`--raw` is for inspecting decoded paths. It bypasses the CDS overlap,
minimum-length and duplicate filters. Every complete gene of every decoded
path is eligible, including disjoint genes and repeated transcripts.
The original path index supplies its rank. Segment ownership still applies.

## Output

`alternatives.gff3` contains transcript/exon/CDS records. GFF column 6 is `.`;
scores are attributes, matching the Dmel whole-genome export convention:

| Attribute | Meaning |
| --- | --- |
| `kbest_score` | Score of the complete local path |
| `kbest_reference_score` | Baseline path replayed over the same local interval |
| `kbest_delta` | Stored candidate score minus stored reference score |
| `kbest_rank` | 0 for reference, 1..K for candidates |
| `kbest_origin` | `altann_best` or `local_kbest` |
| `kbest_reference` | `altann_best` |
| `kbest_locus` | Unique source segment/strand/locus identifier |
| `kbest_gene_in_path` | Gene identifier within a ranked path |
| `kbest_splice_jaccard` | Donor/acceptor Jaccard against the global-best reference |

Scores use 17 significant digits. Deltas are computed with decimal arithmetic
from the serialized scores. These are path scores, not probabilities or
independently scored isoforms. Compare them within a locus. Several genes in
one path share its score. Positive deltas can occur with the coarse reference decoder.

Two sidecars accompany the GFF:

- `.gff3.tsv`: native candidate diagnostics, with segment and strand columns.
  Coordinates in this report are in the oriented input sequence. It includes
  candidates removed by export selection; rank-0 references are in the GFF.
- `.gff3.json`: input paths, parameters, counts, and elapsed times.

The main GFF is atomically replaced after successful decoding and conversion.
Input files are never modified.

## Score supplied models

`altann score` assigns a model score to existing CDS models, for example
EviAnn isoforms, instead of searching for alternatives:

```sh
bin/altann score --input /path/to/scores \
  --models eviann.gff3 --threads auto --output eviann.scores.tsv
```

It accepts the same processed inputs, `--reverse` and segment options as `decode`. Transcript CDS chains are read from GFF3
(`Parent=`) or GTF (`transcript_id`); only models on this sequence and
orientation are scored, and the JSON sidecar counts the others. Each model
replaces the global-best path over its span, extended to every global coding
run it touches, and both paths are replayed over the decoder's N-bounded
window. `delta` is therefore the model score minus the global-best score on the
same interval: 0 for a global-best gene, and identical to `kbest_delta` for a
single-gene K-best candidate. Models the seven-state rules cannot represent are
reported as `forbidden`, with the first failing transition (`start`, `donor`,
`acceptor`, `stop` or `internal_stop`) and its genomic position; malformed
models are `unscorable`. Non-canonical donors and stops spanning a splice
junction are common reasons, so `forbidden` means "outside the model", not
"false".

## Performance and development

`--threads auto` uses the CPUs available to the process. Use `--threads N`
to limit the number of concurrent local score windows and tracebacks.

The seven-state local decoder uses up to `28 × K` traceback bytes per
window base. Exact decoding stores four bytes per retained path and four
bytes per base for the row length. The default 1 GiB traceback budget is
shared across concurrent local searches. The exact global pass also uses
this budget and spills excess blocks to a temporary file. Use
`--spill-dir` to set the scratch location. The budget covers traceback
blocks. Input scores, the sequence and read buffers also use RAM.

On human chr21+ (46.71 Mb), the exact global pass took 103 s and peaked at
1.29 GiB RSS with a 1 GiB traceback budget. With a zero budget it took 107 s
and peaked at 0.26 GiB RSS. The traceback used 3.79 GiB and 4.79 GiB of temporary
disk, respectively. Each condition was measured once on local NVMe.

The global pass walks the emission file forward with rolling scores and a compact
traceback. The local pass reads only each locus's window from that file,
parallelizes independent loci with OpenMP and writes results in fixed order.
The Python frontend sorts the exported annotations. A sequence's candidate
annotations are held in memory during conversion.

```sh
ctest --test-dir build --output-on-failure
# Optional numerical compatibility comparison against the source snapshot:
ALTANN_REFERENCE_BINARY=/path/to/snapshot/uniann ctest --test-dir build --output-on-failure
```

To build a release package locally, configure with `-DALTANN_RELEASE_BUILD=ON`,
install into a staging prefix, then run:

```sh
python3 scripts/package_release.py --prefix /path/to/staging \
  --output dist/altann-linux-amd64.tar.gz
```

The packaging step copies the OpenMP runtime and its notices, and adjusts
library paths on macOS. Keep the extracted package directory intact.

The decoding model is in `src/model.cpp`. The exact global and local searches
are in `src/exact.cpp`, the seven-state global decoder is in `src/global.cpp`,
and local windowing and ranking are in `src/local.cpp`. GFF export selection and
coordinate mapping are in `altann/convert.py`. See the [input formats](docs/format.md).
