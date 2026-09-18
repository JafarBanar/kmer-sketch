"""Run every experiment and write tables to results/ and figures to figures/.

    .venv/bin/python run_project.py

Experiments
  1. Distance matrix. Exact Jaccard and Mash distance for every pair of 14 genomes, k = 21.
  2. Ground truth. Compare our Mash identity with skani ANI (an alignment-based tool).
  3. Validation. Compare our sketch with sourmash, a published MinHash implementation.
  4. Sketch size. How the error of the estimate falls as the sketch grows.
  5. Choice of k. Jaccard for a close and a distant pair at k = 11, 15, 21, 31.
  6. Tree. Cluster the genomes from our distances and check the result against known taxonomy.
"""

from __future__ import annotations

import csv
import itertools
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyskani
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import squareform
from sourmash import MinHash

from kmersketch import (
    bottom_sketch,
    canonical_kmers,
    jaccard_exact,
    jaccard_sketch,
    mash_distance,
    read_fasta,
)

K = 21
SKETCH_SIZES = (100, 1_000, 10_000)
HERE = Path(__file__).parent
RESULTS = HERE / "results"
FIGURES = HERE / "figures"
RESULTS.mkdir(exist_ok=True)
FIGURES.mkdir(exist_ok=True)


def load_genomes() -> list[dict]:
    rows = list(csv.DictReader(open(HERE / "genomes.tsv"), delimiter="\t"))
    for row in rows:
        path = HERE / "genomes" / f"{row['accession']}.fasta"
        row["codes"] = read_fasta(path)
        row["text"] = "".join(l.strip() for l in path.read_text().splitlines() if not l.startswith(">"))
    return rows


def main() -> None:
    t0 = time.time()
    genomes = load_genomes()
    names = [g["label"] for g in genomes]
    n = len(genomes)
    print(f"{n} genomes, {sum(g['codes'].size for g in genomes) / 1e6:.1f} Mbp in total")

    # ---- 1. exact Jaccard and Mash distance, k = 21
    kmers = [canonical_kmers(g["codes"], K) for g in genomes]
    exact = np.eye(n)
    for i, j in itertools.combinations(range(n), 2):
        exact[i, j] = exact[j, i] = jaccard_exact(kmers[i], kmers[j])
    mash = np.vectorize(lambda x: mash_distance(x, K))(exact)
    np.fill_diagonal(mash, 0.0)
    print(f"[1] distance matrix done ({time.time() - t0:.0f} s)")

    # ---- 2. skani ANI as ground truth
    db = pyskani.Database()
    for g in genomes:
        db.sketch(g["label"], g["text"].encode())
    ani = np.full((n, n), np.nan)
    np.fill_diagonal(ani, 1.0)
    index = {name: i for i, name in enumerate(names)}
    for i, g in enumerate(genomes):
        for hit in db.query(g["label"], g["text"].encode()):
            j = index[hit.reference_name]
            if i != j:
                ani[i, j] = hit.identity
    ani = np.fmax(ani, ani.T)  # skani is nearly symmetric; keep the value if either direction reports it
    print(f"[2] skani done ({time.time() - t0:.0f} s)")

    # ---- 3. sourmash, a published MinHash implementation, same k and sketch size
    sm = []
    for g in genomes:
        mh = MinHash(n=1_000, ksize=K)
        mh.add_sequence(g["text"], force=True)
        sm.append(mh)
    sourmash_j = np.eye(n)
    for i, j in itertools.combinations(range(n), 2):
        sourmash_j[i, j] = sourmash_j[j, i] = sm[i].jaccard(sm[j])
    print(f"[3] sourmash done ({time.time() - t0:.0f} s)")

    # ---- 4. our sketch at three sizes
    ours = {}
    for size in SKETCH_SIZES:
        sketches = [bottom_sketch(x, size) for x in kmers]
        m = np.eye(n)
        for i, j in itertools.combinations(range(n), 2):
            m[i, j] = m[j, i] = jaccard_sketch(sketches[i], sketches[j], size)
        ours[size] = m
    print(f"[4] sketches done ({time.time() - t0:.0f} s)")

    # ---- 5. choice of k, for one close pair and one distant pair
    k_rows = []
    pairs = [("E. coli K-12", "E. coli O157:H7"), ("E. coli K-12", "Salmonella Typhimurium")]
    for k in (11, 15, 21, 31):
        for a, b in pairs:
            ka = canonical_kmers(genomes[index[a]]["codes"], k)
            kb = canonical_kmers(genomes[index[b]]["codes"], k)
            j = jaccard_exact(ka, kb)
            k_rows.append((k, f"{a} vs {b}", j, 1 - mash_distance(j, k)))
    print(f"[5] k sweep done ({time.time() - t0:.0f} s)")

    # ---------------------------------------------------------------- tables
    iu = np.triu_indices(n, 1)
    with open(RESULTS / "pairs.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["genome_a", "genome_b", "jaccard_exact", "jaccard_sketch_1000",
                    "jaccard_sourmash_1000", "mash_distance", "mash_identity", "skani_ani"])
        for i, j in zip(*iu):
            w.writerow([names[i], names[j], f"{exact[i, j]:.5f}", f"{ours[1000][i, j]:.5f}",
                        f"{sourmash_j[i, j]:.5f}", f"{mash[i, j]:.5f}", f"{1 - mash[i, j]:.5f}",
                        "" if np.isnan(ani[i, j]) else f"{ani[i, j]:.5f}"])

    ex = exact[iu]
    sketch_err = {s: np.abs(ours[s][iu] - ex) for s in SKETCH_SIZES}
    sm_err = np.abs(sourmash_j[iu] - ex)
    both = ~np.isnan(ani[iu])
    ident = 1 - mash[iu]
    diff = (ident - ani[iu])[both] * 100

    summary = [
        "# Results summary",
        "",
        f"{n} genomes, {len(ex)} pairs, k = {K}. Runtime {time.time() - t0:.0f} s on a laptop.",
        "",
        "## Sketch accuracy against exact Jaccard",
        "",
        "| sketch | bytes per genome | mean abs error | max abs error |",
        "|---|---|---|---|",
    ]
    for s in SKETCH_SIZES:
        summary.append(f"| ours, {s:,} hashes | {8 * s:,} | {sketch_err[s].mean():.4f} | {sketch_err[s].max():.4f} |")
    summary.append(f"| sourmash, 1,000 hashes | {8 * 1000:,} | {sm_err.mean():.4f} | {sm_err.max():.4f} |")
    summary.append(f"| exact (all k-mers) | {int(np.mean([x.size for x in kmers])) * 8:,} | 0 | 0 |")
    summary += [
        "",
        "## Mash identity against skani ANI",
        "",
        f"skani reported an ANI for {both.sum()} of {len(ex)} pairs (it declines pairs that are too far apart).",
        "",
        "| ANI range (skani) | pairs | mean (Mash identity − ANI), percentage points |",
        "|---|---|---|",
    ]
    for lo, hi in ((0.95, 1.01), (0.85, 0.95), (0.0, 0.85)):
        sel = both & (ani[iu] >= lo) & (ani[iu] < hi)
        if sel.any():
            d = (ident - ani[iu])[sel] * 100
            summary.append(f"| {lo:.2f} to {min(hi, 1):.2f} | {sel.sum()} | {d.mean():+.2f} |")
    summary += [
        "",
        "## Choice of k",
        "",
        "| k | pair | exact Jaccard | Mash identity |",
        "|---|---|---|---|",
    ]
    for k, pair, j, idn in k_rows:
        summary.append(f"| {k} | {pair} | {j:.4f} | {idn * 100:.1f}% |")
    (RESULTS / "summary.md").write_text("\n".join(summary) + "\n")
    print("\n".join(summary))

    # ---------------------------------------------------------------- figures
    order = list(range(n))
    fig, ax = plt.subplots(figsize=(8.5, 7))
    im = ax.imshow((1 - mash) * 100, cmap="viridis", vmin=75, vmax=100)
    ax.set_xticks(order, names, rotation=60, ha="right", fontsize=8)
    ax.set_yticks(order, names, fontsize=8)
    for i, j in itertools.product(range(n), range(n)):
        v = (1 - mash[i, j]) * 100
        ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=6, color="white" if v < 92 else "black")
    fig.colorbar(im, ax=ax, label="Mash identity (%)")
    ax.set_title(f"Mash identity between 14 genomes, k = {K}")
    fig.tight_layout()
    fig.savefig(FIGURES / "identity_heatmap.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 5.5))
    ax.plot([75, 100], [75, 100], color="grey", lw=1, ls="--", label="perfect agreement")
    ax.scatter(ani[iu][both] * 100, ident[both] * 100, s=22, color="#0E8C8C")
    ax.set_xlabel("skani ANI (%)  — alignment based")
    ax.set_ylabel("Our Mash identity (%)  — k-mer based")
    ax.set_title("k-mer distance against alignment ANI")
    ax.legend(loc="upper left")
    ax.set_xlim(75, 100)
    ax.set_ylim(75, 100)
    fig.tight_layout()
    fig.savefig(FIGURES / "mash_vs_skani.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 4.2))
    ax.plot(SKETCH_SIZES, [sketch_err[s].mean() for s in SKETCH_SIZES], "o-", color="#6A4CB3", label="ours")
    ax.plot([1000], [sm_err.mean()], "s", color="#B0651A", label="sourmash")
    ax.set_xscale("log")
    ax.set_xlabel("sketch size (hashes per genome)")
    ax.set_ylabel("mean |sketch J − exact J|")
    ax.set_title("Smaller sketch, larger error")
    ax.legend()
    fig.tight_layout()
    fig.savefig(FIGURES / "sketch_error.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 5))
    tree = linkage(squareform(mash, checks=False), method="average")
    dendrogram(tree, labels=names, orientation="right", ax=ax, color_threshold=0.05)
    ax.set_xlabel("Mash distance")
    ax.set_title("Genomes clustered from k-mer distance (UPGMA)")
    fig.tight_layout()
    fig.savefig(FIGURES / "tree.png", dpi=160)
    plt.close(fig)
    print(f"figures written ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
