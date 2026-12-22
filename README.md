# kmer-sketch

Comparing bacterial genomes by their k-mers, from scratch in NumPy, checked against two published tools.

A learning project. It rebuilds the idea behind Mash (MinHash sketches of canonical k-mers, turned into an
evolutionary distance), measures how accurate the sketch is, compares the k-mer distance with an
alignment-based identity, and builds a tree from the distances to check it recovers known taxonomy.

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
./download_genomes.sh                 # 14 genomes, about 70 MB, from NCBI RefSeq
.venv/bin/python run_project.py       # about 90 seconds on a laptop
```

## Data

14 complete reference genomes from NCBI RefSeq, chosen to span close to far: four *Escherichia coli*
strains, two *Shigella*, two *Salmonella*, then *Citrobacter*, *Enterobacter*, *Klebsiella* and *Yersinia*
(same order, Enterobacterales), *Vibrio* (same class) and *Pseudomonas* (outgroup). 68 Mbp in total. List in
`genomes.tsv`.

## Method

| Step | What | Where |
|---|---|---|
| Canonical k-mers | every substring of length k, 2 bits per base in a 64-bit integer, strand-independent | `kmersketch.canonical_kmers` |
| Exact Jaccard | shared k-mers divided by all k-mers | `jaccard_exact` |
| MinHash sketch | keep the s smallest hashes per genome, estimate Jaccard from those | `bottom_sketch`, `jaccard_sketch` |
| Mash distance | `D = −(1/k) ln(2J / (1+J))`, identity ≈ `1 − D` | `mash_distance` |
| Ground truth | skani ANI (alignment based) via pyskani | `run_project.py` |
| Validation | sourmash MinHash, same k and sketch size | `run_project.py` |
| Tree | UPGMA on the Mash distance matrix | `run_project.py` |

## Results

**1. The sketch works, and matches a published implementation.** Error against exact Jaccard, over 91 pairs:

| sketch | size per genome | mean abs error | max abs error |
|---|---|---|---|
| 100 hashes | 0.8 KB | 0.0193 | 0.160 |
| 1,000 hashes | 8 KB | 0.0037 | 0.022 |
| 10,000 hashes | 80 KB | 0.0009 | 0.009 |
| sourmash, 1,000 hashes | 8 KB | 0.0041 | 0.021 |
| exact, all k-mers | 37.7 MB | 0 | 0 |

A 1,000-hash sketch is about 4,700 times smaller than the full k-mer set and lands within 0.004 on average.
Error falls roughly as one over the square root of the sketch size. Our implementation and sourmash have the
same accuracy at the same size.

**2. k-mer identity agrees with alignment ANI when genomes are close, and drifts when they are not.**

| skani ANI | pairs | mean (our identity − skani ANI) |
|---|---|---|
| 96 to 99% | 16 | −0.10 percentage points |
| 83 to 84% | 8 | +1.36 percentage points |

skani reported ANI for 24 of 91 pairs and declined the rest as too far apart. Mash distance still returns a
number for those pairs, down to about 62% identity for *Pseudomonas*, but in that range it is not a
meaningful ANI. See `figures/mash_vs_skani.png`.

**3. k matters.** *E. coli* K-12 against *Salmonella*:

| k | exact Jaccard | identity |
|---|---|---|
| 11 | 0.676 | 98.0% (wrong) |
| 15 | 0.045 | 83.6% |
| 21 | 0.017 | 83.7% |
| 31 | 0.008 | 86.8% |

At k = 11 there are only about 4.2 million possible k-mers for a 5 Mbp genome, so shared k-mers are mostly
chance. At k = 31 too few k-mers survive between distant genomes and the estimate drifts. k = 15 to 21 is
stable.

**4. The tree recovers known taxonomy.** `figures/tree.png`. The two *Shigella* fall **inside** *E. coli*,
closer to K-12 and BL21 than O157:H7 and CFT073 are. That is the established result that *Shigella* is,
genetically, a set of *E. coli* lineages, not a separate genus. The *Salmonella* pair clusters tightly,
*Klebsiella* and *Enterobacter* group together, and *Yersinia*, *Vibrio* and *Pseudomonas* join in order of
known distance.

## Limits

- 14 genomes is a demonstration, not a benchmark.
- UPGMA assumes a constant rate of change; neighbor joining would be the standard next step.
- Mash distance mixes point mutations with differences in gene content. *E. coli* O157:H7 carries about a
  megabase of genes K-12 lacks, which lowers Jaccard even where shared genes are nearly identical.
- Below roughly 80 to 85% identity, k-mer distances should not be read as ANI.

## Files

```
kmersketch.py         the seven core functions
run_project.py        all experiments, tables to results/, figures to figures/
genomes.tsv           accessions and labels
download_genomes.sh   fetch the genomes from NCBI
results/pairs.csv     every pair, every measure
results/summary.md    the tables above, generated
figures/              heatmap, ANI comparison, sketch error, tree
```

## Licence

MIT, see [LICENSE](LICENSE). The genomes are not part of this repository; the script downloads them from NCBI RefSeq.
