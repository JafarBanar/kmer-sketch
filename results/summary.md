# Results summary

14 genomes, 91 pairs, k = 21. Runtime 80 s on a laptop.

## Sketch accuracy against exact Jaccard

| sketch | bytes per genome | mean abs error | max abs error |
|---|---|---|---|
| ours, 100 hashes | 800 | 0.0193 | 0.1597 |
| ours, 1,000 hashes | 8,000 | 0.0037 | 0.0222 |
| ours, 10,000 hashes | 80,000 | 0.0009 | 0.0092 |
| sourmash, 1,000 hashes | 8,000 | 0.0041 | 0.0210 |
| exact (all k-mers) | 37,685,936 | 0 | 0 |

## Mash identity against skani ANI

skani reported an ANI for 24 of 91 pairs (it declines pairs that are too far apart).

| ANI range (skani) | pairs | mean (Mash identity − ANI), percentage points |
|---|---|---|
| 0.95 to 1.00 | 16 | -0.10 |
| 0.00 to 0.85 | 8 | +1.36 |

## Choice of k

| k | pair | exact Jaccard | Mash identity |
|---|---|---|---|
| 11 | E. coli K-12 vs E. coli O157:H7 | 0.8343 | 99.1% |
| 11 | E. coli K-12 vs Salmonella Typhimurium | 0.6760 | 98.0% |
| 15 | E. coli K-12 vs E. coli O157:H7 | 0.5184 | 97.5% |
| 15 | E. coli K-12 vs Salmonella Typhimurium | 0.0448 | 83.6% |
| 21 | E. coli K-12 vs E. coli O157:H7 | 0.4580 | 97.8% |
| 21 | E. coli K-12 vs Salmonella Typhimurium | 0.0167 | 83.7% |
| 31 | E. coli K-12 vs E. coli O157:H7 | 0.3882 | 98.1% |
| 31 | E. coli K-12 vs Salmonella Typhimurium | 0.0084 | 86.8% |
