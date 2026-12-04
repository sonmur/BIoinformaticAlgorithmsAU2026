"""Random initialization and Gibbs sampling of DNA motifs."""

import math
import random
from collections import Counter

BASES = "ACGT"


def random_motifs(dna: list[str], k: int, rng: random.Random) -> list[str]:
    """Select one random k-mer from every DNA string."""
    if k <= 0 or any(len(text) < k for text in dna):
        raise ValueError("Every DNA string must have at least k bases, with k > 0.")

    motifs = []
    for text in dna:
        start = rng.randrange(len(text) - k + 1)
        motifs.append(text[start : start + k])
    return motifs


def profile_randomly_generated_kmer(
    text: str, k: int, profile: dict[str, list[float]], rng: random.Random
) -> str:
    """Sample a k-mer position proportionally to its profile probability."""
    if not 0 < k <= len(text):
        raise ValueError("k must be between 1 and the length of text.")

    windows = [text[start : start + k] for start in range(len(text) - k + 1)]
    log_profile = {
        base: [math.log(p) if p else -math.inf for p in profile[base]]
        for base in set(text)
    }
    log_weights = [
        sum(log_profile[base][column] for column, base in enumerate(window))
        for window in windows
    ]
    largest = max(log_weights)
    if largest == -math.inf:
        raise ValueError("At least one k-mer must have positive probability.")

    # Rescale by the largest weight to avoid underflow for long k-mers.
    weights = [math.exp(weight - largest) for weight in log_weights]
    return rng.choices(windows, weights=weights, k=1)[0]


def _profile_with_pseudocounts(
    motifs: list[str], k: int
) -> dict[str, list[float]]:
    counts = {base: [1] * k for base in BASES}
    for motif in motifs:
        for column, base in enumerate(motif):
            counts[base][column] += 1
    total = len(motifs) + len(BASES)
    return {base: [count / total for count in row] for base, row in counts.items()}


def _score(motifs: list[str]) -> int:
    """Count mismatches between the motifs and their column-wise consensus."""
    return sum(
        len(column) - max(Counter(column).values())
        for column in zip(*motifs)
    )


def gibbs_sampler(
    dna: list[str], k: int, n_iterations: int, rng: random.Random
) -> list[str]:
    """Run one Gibbs sampling trajectory and return its best motifs."""
    if not dna or n_iterations < 0:
        raise ValueError("Provide DNA strings and a nonnegative iteration count.")

    motifs = random_motifs(dna, k, rng)
    best_motifs = motifs.copy()
    best_score = _score(best_motifs)
    for _ in range(n_iterations):
        i = rng.randrange(len(dna))
        profile = _profile_with_pseudocounts(motifs[:i] + motifs[i + 1 :], k)
        motifs[i] = profile_randomly_generated_kmer(dna[i], k, profile, rng)
        current_score = _score(motifs)
        if current_score < best_score:
            best_motifs = motifs.copy()
            best_score = current_score
    return best_motifs


def repeated_gibbs_sampler(
    dna: list[str], k: int, n_iterations: int, n_restarts: int, seed: int
) -> tuple[list[str], list[int]]:
    """Run Gibbs sampling repeatedly and return best motifs and all scores."""
    if n_restarts <= 0:
        raise ValueError("n_restarts must be positive.")

    rng = random.Random(seed)
    scores = []
    best_motifs = []
    best_score = math.inf
    for _ in range(n_restarts):
        motifs = gibbs_sampler(dna, k, n_iterations, rng)
        score = _score(motifs)
        scores.append(score)
        if score < best_score:
            best_motifs = motifs
            best_score = score
    return best_motifs, scores


if __name__ == "__main__":
    dna = [
        "CGCCCCTCTCGGGGGTGTTCAGTAAACGGCCA",
        "GGGCGAGGTATGTGTAAGTGCCAAGGTGCCAG",
        "TAGTACCGAGACCGAAAGAAGTATACAGGCGT",
        "TAGATCAAGTTTCAGGTGCACGTCGGTGAACC",
        "AATCCACCAGCTCCACGTGCAATGTTGGCCTA",
    ]
    motifs, scores = repeated_gibbs_sampler(
        dna, k=8, n_iterations=200, n_restarts=30, seed=42
    )
    print("Motifs:", " ".join(motifs))
    print("Best score:", min(scores))
    print("Scores:", ", ".join(map(str, scores)))
