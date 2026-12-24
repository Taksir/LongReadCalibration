# Spike-in check of the learned panel and the capped estimator

Written and committed on 2026-12-24, before any of the scores below was computed. This check is separate from the
four-line test in `PROTOCOL.md`. It changes no rule there, and it is reported next to it.

## Why this check exists

Both primary truths of the four-line test are long-read data. A design that trusts long reads more could win because
it agrees with its own kind of data. The Sequin spike-ins are the only molecules in these runs whose isoform mix is
known without sequencing, so they can separate the two cases.

PCR data cannot do this job. The RT-qPCR validation in the miniQuant paper measures one isoform per gene, as a fold
change between two cell types. It gives no isoform usage of a gene.

## What was already seen

For the same spike-ins, `results/explore/cross.txt` lists the mean error of short reads alone (0.070), of pooled long
reads (0.045) and of the joint estimate with every long read of the test replicate (0.046 to 0.066, by weight of the
short reads). No error at a small number of long reads and no panel had been scored on spike-ins in this work.

## Data and scoring

- HCT116 replicates 3, 4, 5 and MCF7 replicates 3, 4: all data sets of the paper with a known mix (Sequin mix A, v1).
  A549, HepG2, H9 and HEYA8 are not used, because no sample sheet in the repository names their mix.
- Two-isoform Sequin genes that pass the gene filters of the paper: 15 to 23 per data set.
- Error is the squared error of the usage vector against the known mix. It is averaged within a gene over data sets.
  Intervals are 95% bootstrap intervals over distinct genes (5,000 draws).
- Estimators, weight cap (10) and read draws are those of `config.json` and `run.py`, with 200 draws per gene.

## Statements and pass rules

| Code | Statement | Passes if |
| --- | --- | --- |
| S1 | The short-read error seen against long reads is real: genes with a larger short-to-long distance have a larger error against the known mix | interval of the Spearman correlation above 0 |
| S2 | A few long reads with the capped estimator improve on short reads alone | interval of the gain above 0 at 2 and at 8 long reads per gene |
| S3 | The capped estimator beats the full joint estimate and long reads alone | interval above 0 for both at 2 and at 8 long reads per gene |
| S4 | A panel chosen from learned bias beats the K-value panel | interval above 0 for 8 genes and 80 long reads |

For S4 the bias of a spike-in gene is its short-to-long distance in the other line (MCF7 replicate 3 for HCT116,
HCT116 replicate 4 for MCF7). The known mix is not used. The panel maximises the value of `voilr.bias` over all
sets of 8 genes. The comparison without a panel (80 reads over all spike-in genes) is reported with no pass rule.

## How the result is read

- S1 to S4 all pass: the long-read truths of the four-line test are supported by an independent truth.
- S2 or S4 fails: the paper may claim agreement with long reads only. It may not claim better accuracy, whatever the
  four-line test shows.
- The check is small. It has about 25 genes with two isoforms each, both lines carry the same mix, and synthetic RNA is
  easier to quantify than human genes. A failure is weak evidence against the method, and a pass is weak evidence for it.
