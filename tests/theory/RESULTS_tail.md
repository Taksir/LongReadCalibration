## Notes and limits

- The gene sets are single-gene. Cross-gene statements (S3.6, S3.8, S4) use the scalar family or pairs of the real genes; there is no
  capture-panel simulation here. That belongs to the simulation.
- `K` in the S3 tests is the K of our region-like class matrix (S1.5 says K depends on the region definition). The cross-check of K with
  miniQuant's own code is for the rankings.
- S2.4, S2.5a and S2.6 use exact grid posteriors, so they cover T = 2 and T = 3 genes only.
- S2.3 by Monte Carlo is weak at n_S = 1e4: the Jensen gap is about 5e-4 of the risk, and the Monte Carlo noise is of the same order.
  The exact enumeration (n = 1 and 2) is the strong test.
- S4.5a checks the reduction on 300 small Subset Sum instances. It does not check NP-hardness, and it does not check the Subset Sum reference.
- S4.6 was run with delta = 0.25 and exact per-capacity knapsacks, plus the ratio rule. A knapsack FPTAS was not run.
- The toy genes of S3.7b are ours (2 isoforms, 5% full-length reads, lambda0 = 1, n_S = 1000). Their K values differ from the statement's 21.84 and 9.02,
  because the exon lengths were not in `statements.md`. The existence claim is confirmed, the numbers are not reproduced.
- `c4_scaling.py` prints the Kendall tau values for the K ranking against the Delta(0) ranking when log depth has sd 0 to 3. They are not in the table.
