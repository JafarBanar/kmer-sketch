"""Core k-mer functions: read a genome, list its canonical k-mers, sketch them, compare two genomes.

Everything else in the project is built from these seven functions.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np

# A lookup table from a byte (0-255) to a base code. A=0, C=1, G=2, T=3, anything else=4.
CODE = np.full(256, 4, dtype=np.uint8)
for base, value in zip(b"ACGT", range(4)):
    CODE[base] = value
    CODE[base + 32] = value          # lowercase a, c, g, t


def read_fasta(path: Path) -> np.ndarray:
    """Read a FASTA file and return the genome as an array of base codes."""
    lines = Path(path).read_text().splitlines()
    sequence = "".join(line.strip() for line in lines if not line.startswith(">"))
    return CODE[np.frombuffer(sequence.encode(), dtype=np.uint8)]


def canonical_kmers(codes: np.ndarray, k: int) -> np.ndarray:
    """Return every distinct canonical k-mer of the genome, each packed into one 64-bit integer."""
    n = codes.size - k + 1
    c = codes.astype(np.uint64)
    forward = np.zeros(n, dtype=np.uint64)
    reverse = np.zeros(n, dtype=np.uint64)
    for j in range(k):
        window = c[j : j + n]
        forward = (forward << np.uint64(2)) | window
        reverse |= (np.uint64(3) - window) << np.uint64(2 * j)
    bad = np.concatenate([[0], np.cumsum(codes == 4)])
    valid = (bad[k:] - bad[:-k]) == 0
    return np.unique(np.minimum(forward, reverse)[valid])


def mix64(x: np.ndarray) -> np.ndarray:
    """Hash 64-bit integers so that 'smallest hash' behaves like a random choice."""
    with np.errstate(over="ignore"):
        x = x + np.uint64(0x9E3779B97F4A7C15)
        x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        return x ^ (x >> np.uint64(31))


def bottom_sketch(kmers: np.ndarray, size: int) -> np.ndarray:
    """The sketch: the `size` smallest hash values of all k-mers, sorted."""
    hashes = mix64(kmers)
    size = min(size, hashes.size)
    return np.sort(np.partition(hashes, size - 1)[:size])


def jaccard_exact(a: np.ndarray, b: np.ndarray) -> float:
    """Shared k-mers divided by all k-mers, computed on the full sets."""
    shared = np.intersect1d(a, b, assume_unique=True).size
    return shared / (a.size + b.size - shared)


def jaccard_sketch(sa: np.ndarray, sb: np.ndarray, size: int) -> float:
    """Estimate Jaccard from two sketches, the way Mash does."""
    smallest_of_union = np.union1d(sa, sb)[:size]
    in_both = np.intersect1d(sa, sb, assume_unique=True)
    return np.isin(smallest_of_union, in_both, assume_unique=True).sum() / smallest_of_union.size


def mash_distance(j: float, k: int) -> float:
    """Turn a Jaccard index into an estimated per-base mutation rate."""
    if j <= 0:
        return 1.0
    return min(1.0, -math.log(2 * j / (1 + j)) / k)
