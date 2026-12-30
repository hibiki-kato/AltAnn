# Source provenance

AltAnn inherits UniAnn's GNU GPL version 3 license. [LICENSE](LICENSE) is an
unchanged copy of the upstream license, not a newly selected license.

The seven-state scoring model and transcript conversion are adapted from
**[UniAnn by Aleksey Zimin](https://github.com/alekseyzimin/UniAnn)**, through
[Hibiki Kato's UniAnn fork](https://github.com/hibiki-kato/UniAnn), starting
from the source of the Dmel `Dmel_k20_flank1000_chain` experiment (commit
`d0722611ab47f0f59d1391fb015b0248194ca836`) with its bounded-flank,
boundary-history and start-codon boundary patches. `src/model.cpp` keeps its
transition rules and finite penalties, with a later fix that also forbids stop
codons split by an intron. The exact segment search in `src/search.cpp` is
AltAnn's own; UniAnn keeps one path per state and is not exact.

GFF export is adapted from the same Dmel experiment's conversion script. The
probability preprocessing in `altann/preprocess.py` is adapted from UniAnn's
`scripts/preprocess_psauron_scores.pl` and `scripts/uniann.sh` at commit
`91477a69e1a949fed082c4662b348d9a7a91ca2b`, preserving the emission
transformation, stop-codon handling, rounding and site probability scaling.
The CNN input converter reproduces UniAnn's coding-frame converter at `f126cc8`, the
last version without a temperature; `tests/data/cnn-input/` holds that
converter's outputs. No Perl runtime or UniAnn executable is needed.

## Credits

- **Aleksey Zimin and UniAnn contributors:** original UniAnn gene prediction
  implementation, scoring rules, and preprocessing code.
- **Hibiki Kato:** local K-best extensions and Dmel evaluation work, and the
  AltAnn standalone extraction, interfaces, packaging, and maintenance.

This attribution does not transfer ownership of upstream work. Existing
upstream notices are preserved. See the original repository history for the
full contributor record. The GPL document's Free Software Foundation copyright
notice applies to the license text and is not a software authorship credit.

AltAnn requires no UniAnn executable, neural-network runtime, PSAURON executable,
gffread, or gffcompare when decoding saved inputs. The S. pombe genome and
precomputed scores in `example/data/` are documented in
[the example tutorial](example/README.md). Generated annotation results are
excluded from version control.
