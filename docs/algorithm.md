# How AltAnn decodes

This page assumes ordinary Viterbi: one score per state and position, each
cell taking the best predecessor. It explains why that is not enough for the
gene model, and the small change that makes the search exact.

## The model

A path gives each base one of seven states: intergenic `N`, exon `E0 E1 E2`
and intron `I0 I1 I2`. An exon state's number is the frame of its codons (a
codon starting at base `c` is in frame `c mod 3`); an intron keeps the frame of
the exon before it. A path's score is the sum of

- one emission per base, from `out.ps.txt`, for the base's state, and
- one site score per state change: start codon (`N → E`), donor (`E → I`),
  acceptor (`I → E`) or stop codon (`E → N`).

Staying in a state adds nothing but the emission. Every other change needs its
motif and must satisfy these rules:

| Change | Motif | Rule |
| --- | --- | --- |
| `N → E` | ATG in that frame | at least 25 bases between the last stop codon and the ATG (fewer when the ATG ends within the first 30 bases of the sequence); not before the search window |
| `E → I` | GT | the exon has at least 3 bases |
| `I → E` | AG | the intron has at least 40 bases; the frame advances by the intron length |
| `E → N` | stop codon in frame | a gene without introns whose CDS is under 105 bases pays −1000 instead of the stop score |
| (inside) | | no in-frame stop codon in the CDS, including a codon split by an intron |

## Why seven-state Viterbi is not exact

Viterbi keeps one path per state and assumes that the best way into a state
is also the best way onward. Here that fails: whether a path in `I0` may take
an acceptor depends on how long its intron already is, and whether an exon may
continue depends on the bases of a codon left unfinished before the intron. A
path that is best in `I0` now can be forbidden to leave later, while a
discarded one could have left. UniAnn's decoder kept one path per state and
so could miss the best path; AltAnn's exact search must keep apart every two
paths that the rules may treat differently in future.

## Segments and age

Split a path into segments: maximal runs of one state. Inside a segment the
score only grows by that state's emissions, and **all rules concern segment
ends**. What a rule needs to know about a segment is

- its kind: intergenic, first exon (entered at a start codon), later exon
  (entered at an acceptor), or intron;
- its age: how many positions ago it began;
- for an intron, the codon the donor interrupted (none, one base, or two
  bases; only `T`, `TA` and `TG` can still become a stop).

Every rule asks whether the age has reached a threshold. Once a segment is
older than the largest threshold of its kind, its age no longer matters:
**two old segments of the same kind face exactly the same future**, so only
the better one can be part of a best path, just as in Viterbi.

## The algorithm

For each segment kind the search keeps

- the **young** segments, one entry per start position, each with its best K
  paths; and
- one list of the best K paths among all **old** segments.

At each position `p` it does four things:

1. **Age:** young entries that reached the threshold of their kind move into
   the old list (keeping its best K).
2. **Stop codons:** an in-frame stop ends the exon segments whose coding
   bases include it.
3. **Leave:** at each motif, the paths whose segment may end there (by kind,
   age and codon) open a new segment of the next kind, keeping the best K of
   all arrivals.
4. **Stay:** every open path adds the emission of its state at `p`.

At the window's end, the best K paths in an intergenic segment are the answer.
With K = 1 over the whole sequence this is the global search; with the
adaptive K inside a window around each global gene it is the local search.

In DP positions, a change happens at the last base of its motif: `N → E` at
the G of ATG, `E → I` at the T of GT, `I → E` at the G of AG, `E → N` at the
last base of the stop codon. The thresholds in `src/search.cpp` are therefore
in those units: intergenic 28 (2 near the start), first exon 2, later exon 5,
intron 38, and 101 for a stop without the single-exon penalty. A stop codon
at `p−4…p−2` ends exon segments of its frame that are at least 5 positions
old; it is checked when its last base would be read as coding.

### Why it is exact

The search is Viterbi over the states (kind, age while young, frame, pending
codon). These states hold everything the rules read, and paths in the same
state have the same future, so keeping the best K per state keeps the best K
paths overall. `tests/test_search.cpp` checks this directly. It runs the
plainest exact decoder, Viterbi whose states carry the full path history and
take every step through `evaluate_transition`, on 600 random windows, and
requires the same K paths with bit-identical scores. The previous exact
decoder (states keyed by capped lengths and codon history) gave byte-identical
output on S. pombe chr III (both strands, K = 1, 10, 40 and adaptive), Dmel
chrX+ (K = 10) and human chr21+ (K = 10).

### Traceback

A path is stored as a chain of records, one per segment: where it began, its
state, and the previous segment's record. Positions inside a segment need no
record. Records no longer reachable from any open path are dropped as the
search goes, so memory follows the number of open paths, not the sequence
length.

## Cost

Work per base is proportional to the number of open paths, and staying in a
segment only adds an emission. On human chr21+ (46.7 Mb) one run, with the
global path and K = 10 at 140 loci, takes 20 s and 0.44 GB, mostly reading the
1.8 GB emission file. The previous exact decoder took 105 s, 1.5 GB of memory
and 3.9 GB of temporary disk. S. pombe local searches are 13 times faster than
before.
