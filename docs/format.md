# AltAnn input formats

Every run decodes one FASTA record. The identifier is the first token after `>`.
DNA symbols are case insensitive, and IUPAC ambiguity symbols are accepted.

## Processed scores (one orientation)

These are the files the decoder reads; the other input forms are converted to
them. Positions are zero based in the oriented input sequence.

`out.ps.txt` has one row per base:

```text
position  N  E0  E1  E2  I  [nucleotide]
0         0  -2  -2  -2  0  A
```

(The first line names the columns; files have no header.) All five scores must
be finite. `E0–E2` are exon scores by absolute codon frame: a codon starting at
position `c` is in frame `c mod 3`. The intron score is shared by the three
intron states. A score of −1000000 or less marks a stop codon in that frame; at
the G of an AG, such a mark is replaced by the next base's score, so a TAG can
overlap an acceptor. Rows may come in any order, but the file must be seekable:
local searches read their windows from it on demand. Sorted rows keep those
reads short.

`out.gt.txt`, `out.ag.txt`, `out.atg.txt` and `out.stop.txt` hold
`position score` pairs for the first base of each motif (G of GT, A of AG, A of
ATG, first stop base). A missing position forbids that transition. Empty files,
blank lines and `#` comments are allowed; duplicate positions, extra columns and
nonfinite scores are rejected.

`--input DIR` finds these files by name (and the FASTA as `*.fa`, `*.fasta` or
`*.fna`); `--fasta`, `--emissions`, `--gt`, `--ag`, `--atg` and `--stop` give
them one by one. A directory with `out.ps.txt` is always read as processed
scores, even if probability files are also present.

## CNN-Mamba probabilities (`altann prepare`)

`--coding-frame` is a per-base table with an optional header:

```text
chrom  position_1based  strand  frame0_probability  frame1_probability  frame2_probability  noncoding_probability  [predicted_state]
```

Rows must name the FASTA record, carry strand `+` (the oriented sequence) and
have contiguous positions from 1, one per base. Column `j` (codon offset `j`) at
zero-based base `n` scores absolute frame `(n − j) mod 3`. With noncoding
probability `q`, AltAnn writes `log(e·q + 1e-10)` for N and I and
`log(e·p_j·(1 − q) + 1e-10)` for the exon frames, rounded to two decimals; the
frame of a stop codon is set to −1000000 and I to −2 at its third base. These
are the formulas of UniAnn's converter at `f126cc8`, the last version without a
temperature; calibration belongs to the model.

`--scores` is the site table described below; only `+` rows are used. Each
site probability becomes `log(prob·mult + 1e-10)·factor`, with `mult` from `-m`
(default e) and `factor = round(1000 / largest positive donor log score)`.

## PSAURON and site probabilities (`-p`, `-s`)

PSAURON must be run with `-a` so the CSV holds six frame arrays. AltAnn reads
the row of the FASTA record after the four-line preamble: columns 10–12 are
forward frames 0–2, columns 13–15 the reverse-complement frames, each a
semicolon-separated list of probabilities. The emission conversion follows
UniAnn's `preprocess_psauron_scores.pl`, including its stop handling and
two-decimal rounding.

The site table has whitespace-separated columns and an optional header:

```text
chrom  pos  strand  type     motif  prob  [rescaled_prob]
chr1   7    +       donor    GT     4.4e-05
chr1   900  -       donor    GT     3.0e-05
```

`pos` is one based in the original FASTA and marks the first motif base read
along the strand, so a minus-strand motif uses its rightmost genomic base.
Types are `donor`, `acceptor`, `start` and `stop`. The optional seventh column
replaces the sixth. Rows of other sequences are ignored.

With `-a`, AltAnn reverse complements the sequence, prepares both strands and
decodes them independently; a strand without a positive donor score is
skipped. Without `-a`, only the forward strand is prepared.

`-a` also accepts processed tables with a strand column (`position strand N E0
E1 E2 I [nucleotide]` and `position strand score`), with positions in the
original sequence and minus frames already in reverse-complement terms.

## RNA junctions (`--junctions`)

A BED-like table as EviAnn writes it (`genome.fna.junc.bed`):

```text
chrom  start  end  name  reads  strand
chr1   1079   1143 JUNC  32     +
```

`start`/`end` are the zero-based half-open intron `[GT, AG + 2)` in original
coordinates. Rows for this sequence and strand inside the decoded segment are
used. `--flank-annotation` (GFF3 or GTF, optionally gzipped) supplies the
intron and terminal CDS exon lengths of the species.

## Orientation and coordinates

A FASTA identifier `chromosome__start-end-total` is a zero-based half-open
segment of the original chromosome; its length must equal `end − start`. Other
identifiers are whole sequences unless `--seqid`, `--offset` and
`--sequence-length` give the mapping. For segmented input, transcripts are
assigned to the segment owning their midpoint and kept only away from internal
edges (`--segment-overlap 4000000`, `--segment-margin 20000`; set them to the
values used for segmentation).

`--reverse` declares that the FASTA and all scores were reverse complemented
upstream (bases reversed and complemented). It only maps output: an interval
`[start, end]` of a length-`L` input becomes `[L − end + 1, L − start + 1]` on
strand `-`, keeping CDS phase. Output GFF3 is one based and inclusive; the
diagnostic TSV keeps input coordinates.
