# SCB/MCB motif enrichment in the yeast G1/S regulon

This began as undergraduate research in the Royer Lab at RPI and was later rebuilt.

## Biological question

The G1/S transition in *Saccharomyces cerevisiae* ("Start") is activated by two
transcription factor complexes: SBF (Swi4 + Swi6), which binds SCB elements, and
MBF (Mbp1 + Swi6), which binds MCB elements, in the promoters of the G1/S
transcriptional regulon. SCB/MCB enrichment in this regulon relative to the rest
of the genome is established biology (Iyer et al. 2001, *Nature*; Simon et al.
2001, *Cell*). **This pipeline is a positive control: it is validated by
recovering that known signal, not by discovering a new one.** If it failed to
recover the known enrichment, that would indicate a bug in this code, not a
biological result — this is stated explicitly because a null result here would
mean "go find the bug," not "no enrichment exists."

## Data sources

| Data | Source | Version / accession | Retrieved |
|---|---|---|---|
| Genome sequence + gene coordinates | Ensembl Fungi | `Saccharomyces_cerevisiae.R64-1-1`, release 57 (SGD R64-1-1 assembly, GCA_000146045.2, genebuild 2011-09) | build time of `src/fetch_sequences.py` |
| G1/S regulon gene list | EBI QuickGO annotation search, GO:0000082 ("G1/S transition of mitotic cell cycle"), *S. cerevisiae* S288C (taxon 559292) | live API query, cached locally | build time of `src/fetch_sequences.py` |

Ensembl Fungi was used instead of SGD's own archive because SGD's archive server
was not reliably reachable from the build environment during development; both
mirror the same underlying SGD R64-1-1 reference assembly and genebuild, so this
is a substitution of access point, not of underlying data.

All downloads are cached under `data/raw/` (gitignored) so re-running the
pipeline does not re-fetch anything already present.

### Gene sets

- **Test set (regulon):** genes annotated to GO:0000082, filtered to remove GO
  Complex Portal entries that do not correspond to a single gene locus (e.g.
  `sbf_yeast`, `sit4-sap155_yeast`). **78 genes**, including the core SBF/MBF
  circuit (SWI4, SWI6, MBP1, CLN1/2/3, CLB1–6, WHI5, SIC1, STB1, NRM1, MSA1/2,
  and related cell-cycle machinery).
- **Background set:** all other nuclear-genome protein-coding gene promoters
  that were not GO:0000082-annotated. **5,766 genes.**
- Mitochondrial genes are excluded from both sets (not transcribed by Pol II /
  not regulated by SBF-MBF). SGD-flagged "Dubious open reading frame" entries
  (654 in this genebuild) are excluded from both sets and from the promoter
  boundary calculation below — see Limitations.

This GO-term-based regulon definition was used in place of the classic
Spellman et al. 1998 periodicity-based cluster or the Iyer et al. 2001
ChIP-based target list, because neither historical dataset was reachable
through a live, re-fetchable public endpoint at build time (see Limitations).

### Promoter definition

800 bp upstream of the start codon, truncated at the nearest neighboring gene
so the window never includes another gene's coding sequence. Because the yeast
genome is compact, this ceiling is rarely reached: **4,588 of 5,844 promoters
(78.5%) are shorter than 800 bp** (background mean 485 bp, regulon mean 542 bp).
This is why results are reported as density (occurrences/kb) and not raw counts.

## Methods

### Motif scanning (`src/scan_motifs.py`)

- Sites: SCB = `CACGAAA`, `CGCGAAA`; MCB = `ACGCGA`, `ACGCGT`.
- Both strands: each site's reverse complement is searched for directly in the
  given sequence (equivalent to scanning both strands without needing to
  reverse-complement the whole promoter). Sites and their reverse complements
  are deduplicated before counting, since MCB's `ACGCGT` is palindromic —
  without deduplication, every palindromic occurrence would be counted twice.
  This exact bug was caught by `tests/test_scan.py` during development and
  fixed before any of the numbers below were produced.
- Overlapping matches are counted (regex lookahead), not skipped, as
  `str.count()` would do.
- Sequences are whitespace-stripped and uppercased before scanning.
- Reported per gene as raw count and density (occurrences/kb).

### Statistics (`src/enrichment.py`)

Two complementary tests, both motifs, Benjamini-Hochberg corrected across the
resulting 4 comparisons:

1. **Fisher's exact test** on gene-level presence/absence (regulon vs. full
   background population), reported as an odds ratio with 95% CI. Standard,
   convention-matching, interpretable — but discards magnitude (1 hit counts
   the same as 5) and is sensitive to promoter length.
2. **Dinucleotide-shuffle permutation test** on motif density. Each regulon
   promoter is shuffled 1,000 times preserving its exact dinucleotide
   composition (an Eulerian-path resampling of the sequence's dinucleotide
   transition graph, verified in `tests/test_scan.py`-adjacent code to
   preserve length, mono/dinucleotide counts, and endpoints exactly), building
   a null distribution of expected density under "this composition, no real
   motif enrichment." Naive mononucleotide shuffling was not used because
   yeast promoters have real dinucleotide bias, which would inflate
   significance. Reported as an effect size ((observed − null mean) / null SD)
   with a 95% CI from the null distribution.

## Results

| Motif | Test | Statistic | 95% CI | p (BH-adjusted) | Significant (α=0.05) |
|---|---|---|---|---|---|
| SCB | Fisher's exact (presence/absence) | OR = 1.21 | 0.65–2.25 | 0.501 | No |
| MCB | Fisher's exact (presence/absence) | OR = 1.82 | 1.07–3.10 | 0.044 | Yes |
| SCB | Permutation (density) | z = 2.47 (obs. 0.462/kb vs. null 0.253/kb) | null CI 0.103–0.429 | 0.018 | Yes |
| MCB | Permutation (density) | z = 4.05 (obs. 0.702/kb vs. null 0.320/kb) | null CI 0.159–0.515 | 0.004 | Yes |

Figure: `results/enrichment_figure.png` — mean motif density (regulon vs.
background) with bootstrap 95% CIs. Full per-gene counts: `results/motif_counts.csv`.
Full statistical output: `results/enrichment_summary.csv`.

**MCB enrichment in the regulon is recovered on both tests.** SCB enrichment is
recovered by the density/permutation test but not by the presence/absence
Fisher test. A likely explanation: the SCB consensus is already present in
13.1% of all background promoters by chance (vs. 14.1% for MCB), so a binary
presence/absence test has limited power to detect a density difference; MCB's
cleaner separation on both tests is consistent with MBF/MCB generally being
reported as the less noisy signal of the two in genome-wide motif surveys.

## Repository structure

```
src/fetch_sequences.py   fetch genome + GFF3 + GO regulon list, build promoters.csv
src/scan_motifs.py       scan promoters for SCB/MCB, both strands, overlapping
src/enrichment.py        Fisher's exact + dinucleotide-shuffle permutation test, figure
tests/test_scan.py       unit tests, including the reverse-complement and palindrome cases
data/                    gitignored; populated by fetch_sequences.py
results/                 motif_counts.csv, enrichment_summary.csv, enrichment_figure.png
```

## Running it

```
pip install -r requirements.txt
python src/fetch_sequences.py
python src/scan_motifs.py
python src/enrichment.py
pytest tests/
```

## Limitations

- **Regulon definition.** GO:0000082 (78 genes) was used because the classic
  Spellman et al. 1998 periodicity cluster and the Iyer et al. 2001 ChIP-based
  target list were not available through a reachable, re-fetchable public
  endpoint at build time (the original Stanford cell-cycle data site and the
  MIT Fraenkel-lab mirror of the MacIsaac 2006 refined regulatory map were both
  unreachable/decommissioned). GO:0000082 captures the core SBF/MBF regulatory
  circuit but is smaller than, and not identical to, the classic ~200-gene
  periodicity-defined regulon, and includes some genes that regulate the
  transition (e.g. the transcription factors themselves) rather than being
  direct downstream promoter targets of SBF/MBF.
- **Promoter length is not fixed.** 78.5% of promoters are shorter than the
  800 bp ceiling due to yeast's compact genome. Density (per kb) normalizes for
  this, but does not remove the underlying variability, and very short
  promoters produce noisier density estimates.
- **Motif presence is not binding evidence.** A CACGAAA/CGCGAAA/ACGCGA/ACGCGT
  match indicates the consensus sequence is present, not that SBF or MBF
  occupies that site in vivo. Real occupancy depends on chromatin state,
  cofactors, and sequence context this scan does not model.
- **Small regulon sample (n=78).** The wide bootstrap confidence intervals on
  the regulon bars in the figure reflect this. The permutation test's null
  controls for per-sequence composition bias, not for this sample-size
  uncertainty.
- **SCB enrichment is test-dependent.** It is recovered by the density/
  permutation test but not by the presence/absence Fisher test (see Results) —
  the "known enrichment" is unambiguously recovered for MCB, not for SCB,
  under this exact test battery.
- **Dubious ORFs and mitochondrial genes are excluded** from both gene sets,
  which changes the analyzed universe relative to "every annotated ORF."
  Dubious ORFs are SGD-flagged as unlikely to be functional and frequently
  overlap a real neighboring gene; including them collapsed several regulon
  genes' promoters (including WHI5) to zero length.
- **Ensembl Fungi, not SGD directly, was the retrieval endpoint** (see Data
  sources) due to reachability during development, not a change in reference
  data.
