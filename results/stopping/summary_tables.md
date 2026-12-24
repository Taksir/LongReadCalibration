## Table S1. Cost levels and oracle stops

Source: `results/stopping/calibration.tsv`, `sim/stopping_lambda.json`.

| panel genes | target (reads per panel gene) | lambda*c (squared error per read) | oracle N* on the oracle panel | mean N* over replicates (min, max) | pilot reads | share of replicates with N* below the pilot |
|---|---|---|---|---|---|---|
| 50 | 5 | 7.99e-03 | 250 | 50 (16, 134) | 500 | 1.0 |
| 50 | 20 | 2.25e-03 | 1000 | 405 (192, 613) | 500 | 0.83 |
| 50 | 60 | 5.17e-04 | 3000 | 1735 (1326, 2377) | 500 | 0.0 |
| 50 | 200 | 7.01e-05 | 10000 | 6679 (4666, 8758) | 500 | 0.0 |
| 50 | 600 | 9.12e-06 | 30000 | 21089 (14313, 27238) | 500 | 0.0 |
| 200 | 5 | 3.80e-03 | 1000 | 555 (384, 736) | 2000 | 1.0 |
| 200 | 20 | 1.05e-03 | 4000 | 2988 (2541, 3352) | 2000 | 0.0 |
| 200 | 60 | 2.34e-04 | 12000 | 9851 (8933, 10755) | 2000 | 0.0 |
| 200 | 200 | 3.10e-05 | 40000 | 34369 (31149, 37012) | 2000 | 0.0 |
| 200 | 600 | 3.99e-06 | 120000 | 104961 (94968, 112434) | 2000 | 0.0 |
| 500 | 5 | 1.78e-03 | 2500 | 2348 (2223, 2459) | 5000 | 1.0 |
| 500 | 20 | 5.98e-04 | 10000 | 9028 (8877, 9174) | 5000 | 0.0 |
| 500 | 60 | 1.55e-04 | 30000 | 26731 (26227, 27211) | 5000 | 0.0 |
| 500 | 200 | 2.32e-05 | 100000 | 88528 (86094, 90376) | 5000 | 0.0 |
| 500 | 600 | 3.18e-06 | 300000 | 265035 (256885, 270872) | 5000 | 0.0 |

## Table S2-50. Regret of the rules, panel of 50 genes, 30 replicates, mean (95% interval)

Source: `results/stopping/regret_by_rule.tsv`.

| target | rule | mean stop N | median N / N* | Fisher regret, relative | Fisher regret, 90th percentile | realised loss against oracle stop | share stopped at pilot |
|---|---|---|---|---|---|---|---|
| 5 | batch rule (Fisher plug-in) | 500 | 12.32 | 46.51% (41.52, 51.51) | 63.87% | -18.1% (-23.0, -13.2) | 1.00 |
| 5 | derivative rule (Fisher plug-in) | 500 | 12.32 | 46.51% (41.52, 51.51) | 63.87% | -18.1% (-23.0, -13.2) | 1.00 |
| 5 | derivative rule, exact one-read value where max sd/theta > 0.2 | 500 | 12.32 | 46.51% (41.52, 51.51) | 63.87% | -18.1% (-23.0, -13.2) | 1.00 |
| 5 | planned once from the pilot | 500 | 12.32 | 46.51% (41.52, 51.51) | 63.87% | -18.1% (-23.0, -13.2) | 1.00 |
| 5 | best fixed depth (chosen on the other replicates) | 500 | 12.32 | 46.51% (41.52, 51.51) | 63.87% | -18.1% (-23.0, -13.2) | 1.00 |
| 5 | best fixed depth (chosen on all replicates, optimistic) | 500 | 12.32 | 46.51% (41.52, 51.51) | 63.87% | -18.1% (-23.0, -13.2) | 1.00 |
| 5 | stop at the pilot | 500 | 12.32 | 46.51% (41.52, 51.51) | 63.87% | -18.1% (-23.0, -13.2) | 1.00 |
| 5 | run to the largest depth | 67763 | 1669.58 | 11824.48% (11145.82, 12503.15) | 14094.69% | 4313.9% (4091.2, 4536.7) | 0.00 |
| 5 | oracle stop on the batch grid | 500 | 12.32 | 46.51% (41.52, 51.51) |  | -18.1% |  |
| 20 | batch rule (Fisher plug-in) | 560 | 1.37 | 2.15% (1.06, 3.24) | 6.25% | -8.1% (-12.2, -4.1) | 0.60 |
| 20 | derivative rule (Fisher plug-in) | 601 | 1.47 | 2.81% (1.61, 4.01) | 6.67% | -8.7% (-12.9, -4.5) | 0.40 |
| 20 | derivative rule, exact one-read value where max sd/theta > 0.2 | 500 | 1.27 | 1.05% (0.52, 1.59) | 2.52% | -6.3% (-9.9, -2.7) | 1.00 |
| 20 | planned once from the pilot | 548 | 1.37 | 1.81% (0.96, 2.66) | 4.80% | -8.3% (-12.2, -4.3) | 0.40 |
| 20 | best fixed depth (chosen on the other replicates) | 1221 | 3.10 | 21.34% (18.40, 24.29) | 32.42% | -13.2% (-20.8, -5.6) | 0.00 |
| 20 | best fixed depth (chosen on all replicates, optimistic) | 1221 | 3.10 | 21.34% (18.40, 24.29) | 32.42% | -13.2% (-20.8, -5.6) | 0.00 |
| 20 | stop at the pilot | 500 | 1.27 | 1.05% (0.52, 1.59) | 2.52% | -6.3% (-9.9, -2.7) | 1.00 |
| 20 | run to the largest depth | 67763 | 172.26 | 3979.60% (3757.98, 4201.21) | 4699.41% | 2005.2% (1748.5, 2262.0) | 0.00 |
| 20 | oracle stop on the batch grid | 508 | 1.27 | 1.04% (0.50, 1.58) |  | -6.3% |  |
| 60 | batch rule (Fisher plug-in) | 1976 | 1.14 | 1.13% (0.59, 1.68) | 3.64% | -0.5% (-5.8, 4.8) | 0.00 |
| 60 | derivative rule (Fisher plug-in) | 2243 | 1.28 | 2.27% (1.48, 3.07) | 5.30% | -5.3% (-10.3, -0.3) | 0.00 |
| 60 | derivative rule, exact one-read value where max sd/theta > 0.2 | 1352 | 0.76 | 2.57% (1.52, 3.61) | 5.95% | 19.1% (8.7, 29.4) | 0.03 |
| 60 | planned once from the pilot | 1812 | 1.05 | 0.84% (0.46, 1.23) | 2.46% | 2.7% (-4.6, 10.1) | 0.00 |
| 60 | best fixed depth (chosen on the other replicates) | 2841 | 1.65 | 8.31% (6.07, 10.55) | 16.46% | -6.4% (-12.1, -0.7) | 0.00 |
| 60 | best fixed depth (chosen on all replicates, optimistic) | 2980 | 1.70 | 9.50% (7.48, 11.51) | 16.46% | -9.7% (-15.5, -3.9) | 0.00 |
| 60 | stop at the pilot | 500 | 0.28 | 23.95% (21.49, 26.41) | 31.39% | 81.3% (59.9, 102.6) | 1.00 |
| 60 | run to the largest depth | 67763 | 38.56 | 1395.43% (1309.83, 1481.03) | 1708.60% | 919.8% (829.9, 1009.7) | 0.00 |
| 60 | oracle stop on the batch grid | 1715 | 0.99 | 0.08% (0.06, 0.11) |  | 0.9% |  |
| 200 | batch rule (Fisher plug-in) | 7211 | 1.06 | 0.66% (0.25, 1.07) | 1.74% | -1.9% (-6.2, 2.5) | 0.00 |
| 200 | derivative rule (Fisher plug-in) | 7700 | 1.17 | 1.36% (0.79, 1.93) | 3.21% | -2.5% (-7.2, 2.1) | 0.00 |
| 200 | derivative rule, exact one-read value where max sd/theta > 0.2 | 6760 | 1.01 | 1.00% (0.56, 1.45) | 2.02% | -2.5% (-7.0, 1.9) | 0.00 |
| 200 | planned once from the pilot | 6543 | 0.98 | 1.02% (0.61, 1.44) | 2.65% | -0.7% (-6.2, 4.9) | 0.00 |
| 200 | best fixed depth (chosen on the other replicates) | 7276 | 1.06 | 1.28% (0.50, 2.07) | 4.24% | -2.9% (-7.7, 1.9) | 0.00 |
| 200 | best fixed depth (chosen on all replicates, optimistic) | 7276 | 1.06 | 1.28% (0.50, 2.07) | 4.24% | -2.9% (-7.7, 1.9) | 0.00 |
| 200 | stop at the pilot | 500 | 0.07 | 164.77% (156.32, 173.22) | 187.87% | 398.1% (340.9, 455.2) | 1.00 |
| 200 | run to the largest depth | 67763 | 9.85 | 374.74% (345.84, 403.64) | 498.43% | 299.2% (258.0, 340.4) | 0.00 |
| 200 | oracle stop on the batch grid | 6699 | 0.99 | 0.13% (0.08, 0.18) |  | 0.0% |  |
| 600 | batch rule (Fisher plug-in) | 21671 | 1.01 | 0.51% (0.16, 0.86) | 1.14% | -1.3% (-4.4, 1.7) | 0.00 |
| 600 | derivative rule (Fisher plug-in) | 25258 | 1.19 | 1.77% (1.19, 2.35) | 3.58% | -1.1% (-5.0, 2.8) | 0.00 |
| 600 | derivative rule, exact one-read value where max sd/theta > 0.2 | 22797 | 1.05 | 0.89% (0.39, 1.38) | 2.48% | -1.8% (-5.0, 1.5) | 0.00 |
| 600 | planned once from the pilot | 20338 | 0.95 | 1.25% (0.74, 1.77) | 3.48% | 2.5% (-1.5, 6.5) | 0.00 |
| 600 | best fixed depth (chosen on the other replicates) | 27756 | 1.28 | 5.01% (2.92, 7.11) | 14.25% | 0.5% (-5.4, 6.3) | 0.00 |
| 600 | best fixed depth (chosen on all replicates, optimistic) | 27756 | 1.28 | 5.01% (2.92, 7.11) | 14.25% | 0.5% (-5.4, 6.3) | 0.00 |
| 600 | stop at the pilot | 500 | 0.02 | 580.53% (556.09, 604.98) | 649.74% | 1227.7% (1043.5, 1411.9) | 1.00 |
| 600 | run to the largest depth | 67763 | 3.12 | 75.39% (66.05, 84.74) | 116.98% | 53.4% (36.4, 70.4) | 0.00 |
| 600 | oracle stop on the batch grid | 21035 | 1.01 | 0.18% (0.11, 0.25) |  | 0.9% |  |

## Table S2-200. Regret of the rules, panel of 200 genes, 30 replicates, mean (95% interval)

Source: `results/stopping/regret_by_rule.tsv`.

| target | rule | mean stop N | median N / N* | Fisher regret, relative | Fisher regret, 90th percentile | realised loss against oracle stop | share stopped at pilot |
|---|---|---|---|---|---|---|---|
| 5 | batch rule (Fisher plug-in) | 2000 | 3.68 | 15.42% (14.41, 16.44) | 18.56% | -18.2% (-20.5, -15.9) | 1.00 |
| 5 | derivative rule (Fisher plug-in) | 2000 | 3.68 | 15.42% (14.41, 16.44) | 18.56% | -18.2% (-20.5, -15.9) | 1.00 |
| 5 | derivative rule, exact one-read value where max sd/theta > 0.2 | 2000 | 3.68 | 15.42% (14.41, 16.44) | 18.56% | -18.2% (-20.5, -15.9) | 1.00 |
| 5 | planned once from the pilot | 2000 | 3.68 | 15.42% (14.41, 16.44) | 18.56% | -18.2% (-20.5, -15.9) | 1.00 |
| 5 | best fixed depth (chosen on the other replicates) | 2000 | 3.68 | 15.42% (14.41, 16.44) | 18.56% | -18.2% (-20.5, -15.9) | 1.00 |
| 5 | best fixed depth (chosen on all replicates, optimistic) | 2000 | 3.68 | 15.42% (14.41, 16.44) | 18.56% | -18.2% (-20.5, -15.9) | 1.00 |
| 5 | stop at the pilot | 2000 | 3.68 | 15.42% (14.41, 16.44) | 18.56% | -18.2% (-20.5, -15.9) | 1.00 |
| 5 | run to the largest depth | 271051 | 499.15 | 7574.06% (7426.42, 7721.70) | 8054.70% | 3879.9% (3743.1, 4016.8) | 0.00 |
| 5 | oracle stop on the batch grid | 2000 | 3.68 | 15.42% (14.41, 16.44) |  | -18.2% |  |
| 20 | batch rule (Fisher plug-in) | 3177 | 1.05 | 0.17% (0.06, 0.29) | 0.43% | -1.3% (-2.2, -0.4) | 0.00 |
| 20 | derivative rule (Fisher plug-in) | 3646 | 1.24 | 0.94% (0.63, 1.25) | 2.02% | -3.6% (-5.5, -1.7) | 0.00 |
| 20 | derivative rule, exact one-read value where max sd/theta > 0.2 | 2333 | 0.79 | 1.10% (0.78, 1.41) | 2.44% | 9.0% (5.8, 12.2) | 0.33 |
| 20 | planned once from the pilot | 3257 | 1.09 | 0.21% (0.12, 0.30) | 0.56% | -2.1% (-3.4, -0.8) | 0.00 |
| 20 | best fixed depth (chosen on the other replicates) | 5697 | 1.97 | 9.56% (8.13, 10.99) | 13.65% | -5.3% (-8.5, -2.2) | 0.00 |
| 20 | best fixed depth (chosen on all replicates, optimistic) | 6104 | 2.03 | 11.68% (10.99, 12.38) | 13.91% | -7.2% (-10.7, -3.7) | 0.00 |
| 20 | stop at the pilot | 2000 | 0.66 | 2.33% (2.04, 2.62) | 3.34% | 14.8% (10.7, 19.0) | 1.00 |
| 20 | run to the largest depth | 271051 | 90.01 | 2812.39% (2765.86, 2858.93) | 2941.87% | 1990.3% (1898.0, 2082.6) | 0.00 |
| 20 | oracle stop on the batch grid | 3042 | 1.02 | 0.06% (0.03, 0.08) |  | -0.6% |  |
| 60 | batch rule (Fisher plug-in) | 10252 | 1.00 | 0.34% (0.15, 0.54) | 0.96% | 0.2% (-1.4, 1.9) | 0.00 |
| 60 | derivative rule (Fisher plug-in) | 11683 | 1.19 | 1.01% (0.80, 1.22) | 1.73% | -0.6% (-2.3, 1.1) | 0.00 |
| 60 | derivative rule, exact one-read value where max sd/theta > 0.2 | 9410 | 0.95 | 0.18% (0.05, 0.31) | 0.24% | 1.2% (-0.6, 2.9) | 0.00 |
| 60 | planned once from the pilot | 10216 | 1.03 | 0.12% (0.06, 0.19) | 0.40% | 0.3% (-1.2, 1.7) | 0.00 |
| 60 | best fixed depth (chosen on the other replicates) | 11921 | 1.20 | 1.21% (1.01, 1.42) | 1.75% | -0.1% (-2.1, 1.9) | 0.00 |
| 60 | best fixed depth (chosen on all replicates, optimistic) | 11921 | 1.20 | 1.21% (1.01, 1.42) | 1.75% | -0.1% (-2.1, 1.9) | 0.00 |
| 60 | stop at the pilot | 2000 | 0.20 | 49.57% (48.15, 51.00) | 54.31% | 120.7% (107.3, 134.0) | 1.00 |
| 60 | run to the largest depth | 271051 | 27.37 | 1037.71% (1020.17, 1055.25) | 1090.00% | 896.7% (850.1, 943.4) | 0.00 |
| 60 | oracle stop on the batch grid | 9616 | 0.97 | 0.08% (0.05, 0.11) |  | 0.3% |  |
| 200 | batch rule (Fisher plug-in) | 36137 | 1.04 | 0.18% (0.11, 0.25) | 0.45% | 0.4% (-0.5, 1.2) | 0.00 |
| 200 | derivative rule (Fisher plug-in) | 39412 | 1.11 | 1.06% (0.62, 1.50) | 2.88% | 0.5% (-0.8, 1.8) | 0.00 |
| 200 | derivative rule, exact one-read value where max sd/theta > 0.2 | 36380 | 1.05 | 0.21% (0.12, 0.29) | 0.48% | 0.1% (-0.6, 0.9) | 0.00 |
| 200 | planned once from the pilot | 35448 | 1.03 | 0.14% (0.07, 0.20) | 0.37% | 0.1% (-0.6, 0.8) | 0.00 |
| 200 | best fixed depth (chosen on the other replicates) | 36380 | 1.05 | 0.21% (0.12, 0.29) | 0.48% | 0.1% (-0.6, 0.9) | 0.00 |
| 200 | best fixed depth (chosen on all replicates, optimistic) | 36380 | 1.05 | 0.21% (0.12, 0.29) | 0.48% | 0.1% (-0.6, 0.9) | 0.00 |
| 200 | stop at the pilot | 2000 | 0.06 | 248.35% (243.89, 252.81) | 263.15% | 447.2% (417.6, 476.8) | 1.00 |
| 200 | run to the largest depth | 271051 | 7.81 | 275.15% (269.47, 280.83) | 294.35% | 244.9% (234.0, 255.8) | 0.00 |
| 200 | oracle stop on the batch grid | 35895 | 1.04 | 0.17% (0.11, 0.23) |  | 0.1% |  |
| 600 | batch rule (Fisher plug-in) | 110282 | 1.05 | 0.20% (0.12, 0.28) | 0.52% | -0.2% (-1.4, 0.9) | 0.00 |
| 600 | derivative rule (Fisher plug-in) | 118424 | 1.11 | 0.94% (0.52, 1.37) | 2.86% | -0.1% (-2.3, 2.1) | 0.00 |
| 600 | derivative rule, exact one-read value where max sd/theta > 0.2 | 112872 | 1.05 | 0.42% (0.15, 0.69) | 0.66% | -0.7% (-2.1, 0.6) | 0.00 |
| 600 | planned once from the pilot | 108903 | 1.03 | 0.17% (0.09, 0.25) | 0.49% | 0.2% (-0.7, 1.1) | 0.00 |
| 600 | best fixed depth (chosen on the other replicates) | 111022 | 1.05 | 0.23% (0.13, 0.33) | 0.57% | -0.3% (-1.4, 0.8) | 0.00 |
| 600 | best fixed depth (chosen on all replicates, optimistic) | 111022 | 1.05 | 0.23% (0.13, 0.33) | 0.57% | -0.3% (-1.4, 0.8) | 0.00 |
| 600 | stop at the pilot | 2000 | 0.02 | 820.89% (808.05, 833.72) | 863.37% | 1332.3% (1242.2, 1422.4) | 1.00 |
| 600 | run to the largest depth | 271051 | 2.56 | 46.38% (44.69, 48.07) | 51.84% | 38.2% (33.0, 43.4) | 0.00 |
| 600 | oracle stop on the batch grid | 109542 | 1.04 | 0.20% (0.12, 0.27) |  | -0.4% |  |

## Table S2-500. Regret of the rules, panel of 500 genes, 30 replicates, mean (95% interval)

Source: `results/stopping/regret_by_rule.tsv`.

| target | rule | mean stop N | median N / N* | Fisher regret, relative | Fisher regret, 90th percentile | realised loss against oracle stop | share stopped at pilot |
|---|---|---|---|---|---|---|---|
| 5 | batch rule (Fisher plug-in) | 5000 | 2.13 | 5.08% (4.98, 5.18) | 5.44% | -10.9% (-12.4, -9.4) | 1.00 |
| 5 | derivative rule (Fisher plug-in) | 5000 | 2.13 | 5.08% (4.98, 5.18) | 5.44% | -10.9% (-12.4, -9.4) | 1.00 |
| 5 | derivative rule, exact one-read value where max sd/theta > 0.2 | 5000 | 2.13 | 5.08% (4.98, 5.18) | 5.44% | -10.9% (-12.4, -9.4) | 1.00 |
| 5 | planned once from the pilot | 5000 | 2.13 | 5.08% (4.98, 5.18) | 5.44% | -10.9% (-12.4, -9.4) | 1.00 |
| 5 | best fixed depth (chosen on the other replicates) | 6250 | 2.66 | 9.76% (9.64, 9.89) | 10.23% | -12.2% (-13.7, -10.6) | 0.00 |
| 5 | best fixed depth (chosen on all replicates, optimistic) | 6250 | 2.66 | 9.76% (9.64, 9.89) | 10.23% | -12.2% (-13.7, -10.6) | 0.00 |
| 5 | stop at the pilot | 5000 | 2.13 | 5.08% (4.98, 5.18) | 5.44% | -10.9% (-12.4, -9.4) | 1.00 |
| 5 | run to the largest depth | 677626 | 288.64 | 5303.05% (5288.48, 5317.63) | 5353.63% | 3219.8% (3128.3, 3311.4) | 0.00 |
| 5 | oracle stop on the batch grid | 5000 | 2.13 | 5.08% (4.98, 5.18) |  | -10.9% |  |
| 20 | batch rule (Fisher plug-in) | 9505 | 1.08 | 0.13% (0.11, 0.16) | 0.27% | -0.9% (-2.7, 0.9) | 0.00 |
| 20 | derivative rule (Fisher plug-in) | 10254 | 1.08 | 0.43% (0.19, 0.67) | 1.65% | -2.9% (-4.2, -1.7) | 0.00 |
| 20 | derivative rule, exact one-read value where max sd/theta > 0.2 | 7343 | 0.86 | 0.81% (0.54, 1.08) | 1.94% | 6.2% (4.2, 8.2) | 0.00 |
| 20 | planned once from the pilot | 9034 | 0.99 | 0.03% (0.01, 0.04) | 0.05% | -0.1% (-0.6, 0.4) | 0.00 |
| 20 | best fixed depth (chosen on the other replicates) | 15259 | 1.69 | 5.79% (5.73, 5.86) | 6.05% | -5.2% (-8.0, -2.4) | 0.00 |
| 20 | best fixed depth (chosen on all replicates, optimistic) | 15259 | 1.69 | 5.79% (5.73, 5.86) | 6.05% | -5.2% (-8.0, -2.4) | 0.00 |
| 20 | stop at the pilot | 5000 | 0.55 | 4.52% (4.45, 4.59) | 4.72% | 19.9% (16.9, 22.9) | 1.00 |
| 20 | run to the largest depth | 677626 | 75.01 | 2310.45% (2302.38, 2318.51) | 2333.21% | 1734.6% (1676.0, 1793.3) | 0.00 |
| 20 | oracle stop on the batch grid | 9766 | 1.08 | 0.11% (0.10, 0.12) |  | -2.3% |  |
| 60 | batch rule (Fisher plug-in) | 27815 | 1.11 | 0.36% (0.34, 0.39) | 0.44% | 0.1% (-1.3, 1.5) | 0.00 |
| 60 | derivative rule (Fisher plug-in) | 29802 | 1.12 | 0.35% (0.33, 0.38) | 0.41% | -0.8% (-2.0, 0.3) | 0.00 |
| 60 | derivative rule, exact one-read value where max sd/theta > 0.2 | 24239 | 0.89 | 0.36% (0.34, 0.38) | 0.43% | 2.0% (0.7, 3.4) | 0.00 |
| 60 | planned once from the pilot | 26055 | 0.97 | 0.04% (0.03, 0.05) | 0.08% | 0.7% (-0.4, 1.8) | 0.00 |
| 60 | best fixed depth (chosen on the other replicates) | 31044 | 1.12 | 0.88% (0.43, 1.33) | 3.37% | -0.0% (-1.4, 1.4) | 0.00 |
| 60 | best fixed depth (chosen on all replicates, optimistic) | 29802 | 1.12 | 0.35% (0.33, 0.38) | 0.41% | -0.8% (-2.0, 0.3) | 0.00 |
| 60 | stop at the pilot | 5000 | 0.19 | 50.02% (49.76, 50.29) | 50.79% | 105.9% (97.3, 114.4) | 1.00 |
| 60 | run to the largest depth | 677626 | 25.38 | 931.30% (927.06, 935.54) | 944.63% | 792.6% (772.7, 812.4) | 0.00 |
| 60 | oracle stop on the batch grid | 26822 | 1.00 | 0.32% (0.31, 0.33) |  | 0.1% |  |
| 200 | batch rule (Fisher plug-in) | 90949 | 1.03 | 0.03% (0.02, 0.04) | 0.07% | 0.4% (-0.2, 1.0) | 0.00 |
| 200 | derivative rule (Fisher plug-in) | 99286 | 1.04 | 0.95% (0.49, 1.40) | 2.55% | 1.0% (-0.0, 2.0) | 0.00 |
| 200 | derivative rule, exact one-read value where max sd/theta > 0.2 | 90949 | 1.03 | 0.03% (0.02, 0.04) | 0.07% | 0.4% (-0.2, 1.0) | 0.00 |
| 200 | planned once from the pilot | 86718 | 0.97 | 0.04% (0.03, 0.06) | 0.10% | -0.0% (-0.6, 0.5) | 0.00 |
| 200 | best fixed depth (chosen on the other replicates) | 90949 | 1.03 | 0.03% (0.02, 0.04) | 0.07% | 0.4% (-0.2, 1.0) | 0.00 |
| 200 | best fixed depth (chosen on all replicates, optimistic) | 90949 | 1.03 | 0.03% (0.02, 0.04) | 0.07% | 0.4% (-0.2, 1.0) | 0.00 |
| 200 | stop at the pilot | 5000 | 0.06 | 229.37% (228.56, 230.17) | 231.87% | 372.8% (349.4, 396.2) | 1.00 |
| 200 | run to the largest depth | 677626 | 7.64 | 260.62% (258.99, 262.25) | 266.13% | 226.1% (219.8, 232.3) | 0.00 |
| 200 | oracle stop on the batch grid | 90949 | 1.03 | 0.03% (0.02, 0.04) |  | 0.4% |  |
| 600 | batch rule (Fisher plug-in) | 277556 | 1.04 | 0.11% (0.08, 0.13) | 0.18% | -0.1% (-0.6, 0.4) | 0.00 |
| 600 | derivative rule (Fisher plug-in) | 282182 | 1.05 | 0.31% (0.02, 0.60) | 0.22% | -0.2% (-0.7, 0.4) | 0.00 |
| 600 | derivative rule, exact one-read value where max sd/theta > 0.2 | 277556 | 1.04 | 0.11% (0.08, 0.13) | 0.18% | -0.1% (-0.6, 0.4) | 0.00 |
| 600 | planned once from the pilot | 262441 | 0.99 | 0.03% (0.02, 0.04) | 0.06% | -0.0% (-0.5, 0.4) | 0.00 |
| 600 | best fixed depth (chosen on the other replicates) | 277556 | 1.04 | 0.11% (0.08, 0.13) | 0.18% | -0.1% (-0.6, 0.4) | 0.00 |
| 600 | best fixed depth (chosen on all replicates, optimistic) | 277556 | 1.04 | 0.11% (0.08, 0.13) | 0.18% | -0.1% (-0.6, 0.4) | 0.00 |
| 600 | stop at the pilot | 5000 | 0.02 | 739.84% (737.54, 742.14) | 747.20% | 1010.2% (955.0, 1065.4) | 1.00 |
| 600 | run to the largest depth | 677626 | 2.55 | 44.78% (44.26, 45.29) | 46.56% | 33.2% (30.4, 36.1) | 0.00 |
| 600 | oracle stop on the batch grid | 277556 | 1.04 | 0.11% (0.08, 0.13) |  | -0.1% |  |

## Table S3. Regret bounds against realised Fisher regret

Source: `results/stopping/bound_check.tsv`. Regret is the Fisher regret (absolute, squared-error units) at the true curves.

| panel genes | target | rule | bound | replicates covered | share where regret <= bound | mean regret | mean bound | median regret / bound | median eta | max eta |
|---|---|---|---|---|---|---|---|---|---|---|
| 50 | 5 | plan_from_pilot | S5.5 second order | 30 | 1.0 | 1.15e-01 | 4.35e-01 | 0.21 | 0.34 | 2.43 |
| 50 | 5 | batch_fisher | S5.4(c) first order, grid oracle | 30 | 1.0 | 0.00e+00 | 2.33e+02 | 0 |  |  |
| 50 | 20 | plan_from_pilot | S5.5 second order | 30 | 1.0 | 5.16e-02 | 1.21e-01 | 0.42 | 0.21 | 0.97 |
| 50 | 20 | batch_fisher | S5.4(c) first order, grid oracle | 30 | 1.0 | 3.76e-02 | 1.57e+02 | 0 |  |  |
| 50 | 60 | plan_from_pilot | S5.5 second order | 30 | 1.0 | 1.89e-02 | 4.21e-02 | 0.47 | 0.16 | 0.60 |
| 50 | 60 | batch_fisher | S5.4(c) first order, grid oracle | 30 | 1.0 | 2.33e-02 | 1.14e+01 | 0.0025 |  |  |
| 50 | 200 | plan_from_pilot | S5.5 second order | 30 | 1.0 | 1.05e-02 | 2.48e-02 | 0.48 | 0.19 | 0.63 |
| 50 | 200 | batch_fisher | S5.4(c) first order, grid oracle | 30 | 1.0 | 5.11e-03 | 2.39e-01 | 0 |  |  |
| 50 | 600 | plan_from_pilot | S5.5 second order | 30 | 1.0 | 5.06e-03 | 1.23e-02 | 0.48 | 0.24 | 0.79 |
| 50 | 600 | batch_fisher | S5.4(c) first order, grid oracle | 30 | 1.0 | 1.25e-03 | 4.52e-02 | 0 |  |  |
| 200 | 5 | plan_from_pilot | S5.5 second order | 30 | 1.0 | 9.54e-02 | 2.51e-01 | 0.38 | 0.22 | 0.41 |
| 200 | 5 | batch_fisher | S5.4(c) first order, grid oracle | 30 | 1.0 | 0.00e+00 | 2.80e+02 | 0 |  |  |
| 200 | 20 | plan_from_pilot | S5.5 second order | 30 | 1.0 | 2.03e-02 | 4.49e-02 | 0.45 | 0.09 | 0.28 |
| 200 | 20 | batch_fisher | S5.4(c) first order, grid oracle | 30 | 1.0 | 1.14e-02 | 1.06e+02 | 0 |  |  |
| 200 | 60 | plan_from_pilot | S5.5 second order | 30 | 1.0 | 6.94e-03 | 1.45e-02 | 0.48 | 0.06 | 0.24 |
| 200 | 60 | batch_fisher | S5.4(c) first order, grid oracle | 30 | 1.0 | 1.47e-02 | 1.61e+01 | 0 |  |  |
| 200 | 200 | plan_from_pilot | S5.5 second order | 30 | 1.0 | 3.08e-03 | 6.27e-03 | 0.49 | 0.07 | 0.23 |
| 200 | 200 | batch_fisher | S5.4(c) first order, grid oracle | 30 | 1.0 | 1.62e-04 | 3.59e+00 | 0 |  |  |
| 200 | 600 | plan_from_pilot | S5.5 second order | 30 | 1.0 | 1.46e-03 | 2.94e-03 | 0.5 | 0.08 | 0.29 |
| 200 | 600 | batch_fisher | S5.4(c) first order, grid oracle | 30 | 1.0 | 1.56e-05 | 1.44e+00 | 0 |  |  |
| 500 | 5 | plan_from_pilot | S5.5 second order | 30 | 1.0 | 3.64e-02 | 9.10e-02 | 0.4 | 0.08 | 0.24 |
| 500 | 5 | batch_fisher | S5.4(c) first order, grid oracle | 30 | 1.0 | 0.00e+00 | 4.59e+02 | 0 |  |  |
| 500 | 20 | plan_from_pilot | S5.5 second order | 30 | 1.0 | 4.33e-03 | 9.68e-03 | 0.45 | 0.03 | 0.11 |
| 500 | 20 | batch_fisher | S5.4(c) first order, grid oracle | 30 | 1.0 | 4.19e-03 | 2.09e+02 | 0 |  |  |
| 500 | 60 | plan_from_pilot | S5.5 second order | 30 | 1.0 | 4.26e-03 | 9.17e-03 | 0.47 | 0.05 | 0.09 |
| 500 | 60 | batch_fisher | S5.4(c) first order, grid oracle | 30 | 1.0 | 4.80e-03 | 4.11e+01 | 6.8e-05 |  |  |
| 500 | 200 | plan_from_pilot | S5.5 second order | 30 | 1.0 | 1.88e-03 | 3.93e-03 | 0.48 | 0.05 | 0.12 |
| 500 | 200 | batch_fisher | S5.4(c) first order, grid oracle | 30 | 1.0 | 0.00e+00 | 2.07e+01 | 0 |  |  |
| 500 | 600 | plan_from_pilot | S5.5 second order | 30 | 1.0 | 5.58e-04 | 1.15e-03 | 0.49 | 0.04 | 0.12 |
| 500 | 600 | batch_fisher | S5.4(c) first order, grid oracle | 30 | 1.0 | 0.00e+00 | 7.60e+00 | 0 |  |  |

## Table S4. Best fixed depth chosen in sample

Source: `results/stopping/fixed_depth.tsv`.

| panel genes | target | mean N* | best fixed N (realised loss) | best fixed N (Fisher loss) | Fisher regret of the first | Fisher regret of the second |
|---|---|---|---|---|---|---|
| 50 | 5 | 50 | 500 | 500 | 46.51% | 46.51% |
| 50 | 20 | 405 | 1221 | 500 | 21.34% | 1.05% |
| 50 | 60 | 1735 | 2980 | 1907 | 9.50% | 0.84% |
| 50 | 200 | 6679 | 7276 | 7276 | 1.28% | 1.28% |
| 50 | 600 | 21089 | 27756 | 22204 | 5.01% | 1.33% |
| 200 | 5 | 555 | 2000 | 2000 | 15.42% | 15.42% |
| 200 | 20 | 2988 | 6104 | 3125 | 11.68% | 0.10% |
| 200 | 60 | 9851 | 11921 | 9537 | 1.21% | 0.08% |
| 200 | 200 | 34369 | 36380 | 36380 | 0.21% | 0.21% |
| 200 | 600 | 104961 | 111022 | 111022 | 0.23% | 0.23% |
| 500 | 5 | 2348 | 6250 | 5000 | 9.76% | 5.08% |
| 500 | 20 | 9028 | 15259 | 9766 | 5.79% | 0.11% |
| 500 | 60 | 26731 | 29802 | 29802 | 0.35% | 0.35% |
| 500 | 200 | 88528 | 90949 | 90949 | 0.03% | 0.03% |
| 500 | 600 | 265035 | 277556 | 277556 | 0.11% | 0.11% |
