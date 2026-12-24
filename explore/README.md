# Exploratory scripts (2026-12-24)

These scripts looked for the reason why the value search loses on the SG-NEx reads, and for a remedy. All of them use
HCT116 replicate 4, MCF7 replicate 3 and K562 replicate 4, which the paper had already used. Many designs were tried,
so no number here is a confirmed result. The test on unused lines is in `heldout/`.

The scripts are kept as they were run, with the local paths of that run (`/tmp/x`, `/tmp/work`). Output is in
`results/explore/`.

| Script | Question |
| --- | --- |
| `salm2.py` | Does the short-read error fall with depth, and do Salmon and RSEM show the same error? |
| `pb.py` | Does PacBio usage agree with the ONT truth or with the short reads? |
| `curves2.py` | Error against long reads per gene for long-only, capped and full joint estimates |
| `pol2.py` | Panels under the capped estimator without learned bias |
| `pol3.py` | Panels chosen from the bias learned in the other two lines |
| `pol4.py` | The same panels under other estimators, and panels when the reference usage is the prior |
| `atlas.py` | Usage of the other two lines as the prior |
| `cross.py` | Agreement of usage and of short-read error between lines, and error on the Sequin spike-ins with known mix |

`results/explore/training_check/` holds the output of `heldout/run.py` on the three training lines, each with its own
column left out of the reference. It checks the code against `pol3.py`.
