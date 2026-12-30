# S. pombe example

Decode both strands of chromosome III of *Schizosaccharomyces pombe*
(`NC_003421.2`, 2.45 Mb) from bundled PSAURON frame probabilities and site
probabilities. `provenance.json` records how the probabilities were made.

Run from the repository root with Python 3.9+. The compressed example inputs
occupy about 8 MiB. Extracting them adds about 60 MiB under `example/work/`.

## 1. Unpack the inputs

```sh
python3 example/prepare_stranded_inputs.py
```

This writes `sequence.fna`, `psauron_score.csv` (six frame arrays, PSAURON `-a`)
and `sites.tsv` (both strands) into `example/work/NC_003421.2/`.

## 2. Decode both strands

```sh
bin/altann --k adaptive --input example/work/NC_003421.2 -a --threads 4 \
  --output example/results/chr3.gff3
```

`-a` prepares the reverse complement and both strands' scores, decodes each
strand, and writes one sorted GFF3 in chromosome coordinates. K is adaptive:
5 paths for a one-exon gene up to 40 for many exons (here 7.5 on average). Use
`--k 10` for a fixed K. The run takes about 15 seconds.

## 3. Read the results

`chr3.gff3` holds 2,298 transcripts: 795 global-best genes (`kbest_rank=0`)
and 1,503 alternatives, 1,132 on the plus strand and 1,166 on the minus
strand. Each transcript carries its path score, the global-best score on the
same window and their difference (`kbest_score`, `kbest_reference_score`,
`kbest_delta`); see [Output](../docs/usage.md#output). `chr3.gff3.tsv` lists every
candidate before export filtering and `chr3.gff3.json` records the settings.
