# Which isoforms carry the short-to-long offset, and does the predicted protein change?

Written and committed on 2026-12-24, before any of the quantities below was computed. The settings are in
`heldout/biology.json`, the code in `heldout/biology.py` and the tests on made-up data in `tests/sgnex/test_biology.py`.

## Questions

1. Which transcript features gain usage in long reads and lose it in short reads, and does the direction hold in every study and with
   every long-read protocol?
2. When short and long reads of a sample name different main isoforms, does the annotated protein differ too? Does calibration with other
   samples remove this difference?

The comparison is between two read types. No question asks which read type is closer to the RNA in the cell.

## What was known before this commit

- All results on errors, offsets and calibration in SG-NEx, LongBench and GTEx, including how often the main isoform differs: 25% to 30% of
  genes per GTEx tissue before calibration and 2% to 3% after it, and 32% before and 18% after against direct RNA in the cell lines.
- `results/heldout/main_isoform.tsv`: in SG-NEx, the short-read main isoform is the shorter one in 71% to 90% of the differing genes
  with Salmon, close to what a random other isoform gives (81% to 90%). The direction of the length feature was therefore expected there.
- Three rows of `results/heldout/gtex_main_isoform.tsv.gz`, seen while the table was checked.
- A table of transcript biotypes of the annotation was made on the same day at 03:03 UTC. No record of a comparison with usage was
  found in the logs, notes or repository, so an early look at biotypes cannot be ruled out.
- No coding sequence was compared before.

## Data

The usage estimates, gene filters, calibration samples and weights are those of `heldout/calibration.py` and `heldout/gtex.py`. Nothing is
estimated again.

| Study | Samples | Long-read types | Cells |
| --- | --- | --- | --- |
| SG-NEx | the four held-out lines | direct cDNA, direct RNA (4 lines each), PacBio (3 lines) | 11 |
| LongBench | eight lines | nanopore cDNA, direct RNA, PacBio | 24 |
| GTEx | 55 samples of nine tissues | nanopore cDNA | 9, one per tissue |

A gene enters a cell when it passes the filters in the sample and at least one calibration sample covers it. All estimates of a cell use
the same genes. For GTEx, values are means over the samples of a tissue. Annotations are those of the usage tables: Ensembl 91, GENCODE v44
and GENCODE v26.

## Definitions

*Main isoform*: the isoform with the highest usage in the gene.

*Coding isoform*: annotated as protein coding with a coding sequence. Isoforms marked for nonsense-mediated decay, retained introns and all
other types count as non-coding. A row that merges transcripts with identical exons takes the first coding transcript with a
complete coding sequence, then the first coding transcript, then the first transcript.

*Classes of a pair of main isoforms*, from the genomic intervals of the coding sequence:

| Class | Condition |
| --- | --- |
| same isoform | one isoform |
| same protein | two isoforms, both coding, identical coding sequence |
| other protein | both coding, both complete, different coding sequence |
| undetermined | both coding, different, at least one coding sequence marked as incomplete at its start or end |
| coding by short reads only | the short-read main isoform is coding, the long-read one is not |
| coding by long reads only | the reverse |
| neither coding | both non-coding |

*Predicted product differs*: other protein, coding by short reads only, or coding by long reads only. Undetermined pairs stay in the
denominator and are not counted as different, so the share is a lower bound. The class "other protein" is also reported alone.
Question 2 uses genes of type protein coding.

*Features of an isoform*, for question 1. The shift of a feature is long minus short usage, summed over the isoforms with the feature and
averaged over the genes that have isoforms with and without it:

| Feature | Isoforms |
| --- | --- |
| length | log2 ratio of the usage-weighted mean spliced length, long over short, all genes |
| coding | coding isoforms, in protein-coding genes |
| retained_intron | type retained intron |
| nmd | marked for nonsense-mediated decay |
| lacks_5prime | the introns are the last introns of a longer isoform of the gene and the 5' end lies inside an exon of it. A 5'-truncated read of the longer isoform looks the same |
| lacks_3prime | the mirror image at the 3' end |

## Criteria

Intervals are 95% bootstrap intervals over genes with 5,000 draws, by the functions of `heldout/gtex.py`.

| Code | Statement | A cell passes if | Cells |
| --- | --- | --- | --- |
| B1 | Short and long reads name main isoforms with different predicted products in more than a tenth of protein-coding genes | the interval of the share is above 0.10 | 44 |
| B2 | This is more than two long-read libraries of the sample differ | the interval of the share for short reads minus the share for the sample's own second long-read library is above 0 | cell lines against direct RNA and PacBio, with the own nanopore cDNA library as the second library: 23; GTEx samples with a repeat library |
| B3 | Calibration lowers the share | the interval of the share for short reads minus the share for calibrated usage is above 0 | 44 |
| B4 | A feature gains or loses usage in the same direction everywhere, one criterion per feature | the interval of the shift excludes 0 on the side that most cells show | 44 |

**The predicted protein becomes the main biological statement of the paper only if B1, B2 and B3 all pass in full.** The paper names a
feature as a carrier of the offset only if B4 passes in full for it. A feature that passes for one read type only is described as specific to that
read type. Every outcome is reported, and failing cells are named or counted.

## Reported with no criterion

- The share for copied usage, all classes, and the share among genes in which both main isoforms hold at least half of the usage.
- Lines with three long-read types: the share of genes in which all three name one main isoform and short reads name another, and
  the share in which the predicted product differs too.
- For genes with two different main isoforms: whether they differ in the first introns, the last introns, internal introns, or only at the
  transcript ends, the squared disagreement each group holds, and which main isoform is longer.
- Gene features: rank correlation of the squared length of the mean offset per gene (nanopore cDNA or direct cDNA minus short reads) with the number of isoforms, the length of the longest isoform and
  the share of isoforms that lack a 5' or 3' part, and the share of the summed offset in the top tenth of genes.
- A list of genes across studies. A gene is on it when, in each of the three studies, it is scored in at least half of the samples or lines,
  the predicted product differs in at least 80% of these cells, and the most frequent pair of main isoforms is the same in all three
  (rows of merged transcripts match when they share a transcript name). Cells are line and long-read type in SG-NEx and LongBench and the
  55 samples in GTEx.
  The number of genes whose product differs in 80% of cells of all three studies is compared with the number expected if the studies were
  independent, from 1,000 permutations of the genes within each study. Named examples in the text are the genes of the list with the highest
  mean short-read expression in the 55 GTEx samples.
- The 3,546 GTEx samples without long reads: the share of protein-coding genes whose predicted product changes with calibration. Nothing
  scores these samples, so this counts changes and does not show that they are right.

## Rules of conduct

1. One run. No definition, filter, feature or criterion changes after the first value is seen.
2. A code error that stops the run may be fixed. The fix is described in `results/heldout/README.md`. A fix that changes numbers is
   stated with both results.
3. Results are reported whatever they show.

## Known limits, stated in advance

- Nanopore cDNA and direct RNA reads often stop before the 5' end, which moves long-read usage toward isoforms that lack a 5' part. A
  shift that PacBio does not share points to this. Short reads carry their own errors, for example at isoforms that differ in few
  bases. On spike-in genes of known amounts, short reads were the closer type for seven SIRV genes and the more distant one for 19 Sequin genes.
- Annotated coding sequences are predictions. No protein was measured.
- In GTEx, calibration and reference share the protocol, nanopore cDNA. In the cell lines, direct RNA and PacBio references did not enter the
  calibration.
- The three annotations differ, so the same gene can have other isoforms in another study.
