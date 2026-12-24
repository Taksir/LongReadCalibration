# K-values from miniQuant's own code, GENCODE v50

Run on 2026-12-10. This is third-party code; its licence is given below.

- Code: `Supplementary_code/miniQuant` inside `41587_2025_2633_MOESM4_ESM.zip` (md5 213aaf0d56349df01f68d7338ad92e7d),
  which is inside the miniQuant supplement from Europe PMC (PMC12346831, manifest row `miniquant_supplement_zip`).
  The outer zip is built on request and its md5 changes between downloads; the inner code zip is stable.
  Licence of the code: PolyForm Noncommercial 1.0.0. The code is not copied into this repository.
- Input: `gencode.v50.annotation.gtf.gz` (manifest row `gencode_v50_gtf`, md5 verified).
- Command per batch: `python3 isoform_quantification/main.py cal_K_value -gtf batch_XXXX.gtf -t 1 -o OUT`
  (defaults: short-read length 150). Python 3.13, numpy 2.5.3, scipy 1.18.1, intervaltree and dill from PyPI.
  The code's pinned versions (Python 3.9, numpy 1.17) were not used.
- Batches: one run on the whole GTF went out of memory (15 GB), so the GTF was cut into 79 files of 1000 whole
  genes each (`tools/miniquant_k/batch_gtf.py`) and run with `tools/miniquant_k/run_batches.sh`. All 79 batches
  finished. K is computed gene by gene, so batches do not change the values. This was not tested against a
  single whole-file run, because that run does not fit in memory.
- Output: `gencode_v50_kvalues_gene.tsv.gz` (78,733 genes, 35,215 with two or more isoforms) and
  `gencode_v50_kvalues_isoform.tsv.gz` (644,292 isoforms). Columns are those of the code's `kvalues_gene.out`
  and `kvalues_isoform.out`, unchanged. Which column is the paper's K-value: see `results/rankings/summary.md`,
  section "Which K".

## Ensembl 91 (annotation of the SG-NEx data)

Same code, same command and same batch method on `Homo_sapiens.GRCh38.91.gtf` from the SG-NEx bucket (manifest row
`sgnex_ensembl91_gtf`, md5 0fe9b2670938a740154f5260e7d3bf89 verified). 59 batches of 1000 genes, all finished.
Output: `ensembl91_kvalues_gene.tsv.gz` (58,302 genes) and `ensembl91_kvalues_isoform.tsv.gz`.

## GENCODE v44 (annotation of the LongBench counts)

Same code, same command and same batch method on `gencode.v44.annotation.gtf.gz` (manifest row `gencode_v44_gtf`, md5
ee330cfe6d0654ba9b9cf434d5c1bfb1 verified), run on 2026-12-24. The code zip came from the PubMed Central open-access
bucket this time (manifest row `miniquant_code_zip`); its md5 is the one given above. 63 batches of 1000 genes, all
finished. Output: `gencode_v44_kvalues_gene.tsv.gz` (62,700 genes, 24,020 with two or more isoforms) and
`gencode_v44_kvalues_isoform.tsv.gz` (252,835 isoforms). The code gives no K-value for 6,695 genes.
